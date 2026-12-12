//! Normalization-vector computation, mirroring
//! `juicebox.tools.utils.norm.NormalizationVectorUpdater` +
//! `NormVectorUpdater` + `NormalizationCalculations` + `ZeroScale`/`FinalScale`.
//!
//! `juicer_tools pre` *without* `-n` re-reads the `.hic` it has just written and
//! appends a normalization section at
//! `normVectorFilePosition = masterIndexPosition + 4 + footerLength`:
//!
//! ```text
//! i32 nExpectedValueCalculations
//! ( type\0 unit\0 i32 gridSize i32 nValues f64[nValues]
//!   i32 nScaleFactors (i32 chrIdx f64 factor)* )*
//! i32 nEntries
//! ( type\0 i32 chrIdx unit\0 i32 resolution i64 position i32 sizeInBytes )*
//! ( i32 length f64[length] )*            <- concatenated norm vectors
//! ```
//!
//! The `position` field of an index entry is an **absolute** file offset:
//! `offset_after_EVs + sizeof(index_block) + offset_within_vector_blob`.
//!
//! Everything here is last-bit sensitive.  In particular the order in which
//! contact records are enumerated (Java 8 `HashMap` bucket order over the block
//! index — see [`crate::hicread::java_hashmap_order`]) and the `float`/`double`
//! discipline of the Java code are reproduced literally.

use std::fs::OpenOptions;
use std::io::{Seek, SeekFrom, Write};
use std::path::Path;

use anyhow::{bail, Context, Result};

use crate::chrom::ChromosomeHandler;
use crate::ev::ExpectedValueCalculation;
use crate::hicread::{ContactRecord, HicFile};
use crate::io::BufferedByteWriter;

// ---------------------------------------------------------------------------
// Normalization types
// ---------------------------------------------------------------------------

/// `juicebox.windowui.NormalizationType` values used for `.hic` building.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NormType {
    Vc,
    VcSqrt,
    Kr,
    Scale,
}

impl NormType {
    /// `NormalizationType.toString()` — the string stored in the file.
    pub fn label(self) -> &'static str {
        match self {
            NormType::Vc => "VC",
            NormType::VcSqrt => "VC_SQRT",
            NormType::Kr => "KR",
            NormType::Scale => "SCALE",
        }
    }
}

/// `NormalizationHandler.getDefaultSetForHiCFileBuilding()`.
pub const DEFAULT_NORM_TYPES: [NormType; 4] = [
    NormType::Vc,
    NormType::VcSqrt,
    NormType::Kr,
    NormType::Scale,
];

// ---------------------------------------------------------------------------
// Public entry points
// ---------------------------------------------------------------------------

/// Port of `NormalizationVectorUpdater.updateHicFile` with the defaults `pre`
/// uses (`[VC, VC_SQRT, KR, SCALE]`, `resolutionsToBuildTo` all zero, no
/// genome-wide pass).
///
/// Appends the normalization section to the `.hic` at `hic_path`, which must be
/// a file just produced by `Juicer-rs pre -n` (or equivalently, a file whose
/// normalization section is empty).
pub fn add_normalization_vectors(hic_path: &Path) -> Result<()> {
    update_hic_file(hic_path, &DEFAULT_NORM_TYPES, false)
}

/// General form.
///
/// * `normalizations` — which types to build (order is irrelevant; the writer
///   always appends VC, VC_SQRT, KR, SCALE per chromosome, as the Java driver
///   does).
/// * `no_frag` — `-F`; skip FRAG resolutions.
pub fn update_hic_file(
    hic_path: &Path,
    normalizations: &[NormType],
    no_frag: bool,
) -> Result<()> {
    let hic = HicFile::open(hic_path)?;
    let chromosomes = hic.chromosomes().to_vec();
    if hic.frag_resolutions().iter().any(|_| true) && !no_frag {
        bail!(
            "normalization of FRAG resolutions is not implemented \
             (this .hic has fragment resolutions); pass -F / --no_fragment-normalization"
        );
    }

    let build_vc = normalizations.contains(&NormType::Vc);
    let build_vc_sqrt = normalizations.contains(&NormType::VcSqrt);
    let build_kr = normalizations.contains(&NormType::Kr);
    let build_scale = normalizations.contains(&NormType::Scale);

    let handler = ChromosomeHandler::new(
        chromosomes
            .iter()
            .enumerate()
            .map(|(i, c)| crate::chrom::Chromosome::new(i as i32, c.name.clone(), c.length))
            .collect(),
        hic.genome_id(),
    );

    // `resolutions = ds.getBpZooms() + ds.getFragZooms()`
    let mut zooms: Vec<(&'static str, i32)> = hic
        .bp_resolutions()
        .iter()
        .map(|&b| ("BP", b))
        .collect();
    if !no_frag {
        zooms.extend(hic.frag_resolutions().iter().map(|&b| ("FRAG", b)));
    }

    let mut vector_blob = BufferedByteWriter::default();
    let mut index: Vec<NormIndexEntry> = Vec::new();
    let mut expected_values: Vec<ExpectedValueCalculation> = Vec::new();

    for (unit, bin_size) in zooms {
        if no_frag && unit == "FRAG" {
            continue;
        }

        let is_frag = unit == "FRAG";
        let mut ev_vc =
            ExpectedValueCalculation::new_norm(&handler, bin_size, is_frag, NormType::Vc.label());
        let mut ev_vc_sqrt = ExpectedValueCalculation::new_norm(
            &handler,
            bin_size,
            is_frag,
            NormType::VcSqrt.label(),
        );
        let mut ev_kr =
            ExpectedValueCalculation::new_norm(&handler, bin_size, is_frag, NormType::Kr.label());
        let mut ev_scale = ExpectedValueCalculation::new_norm(
            &handler,
            bin_size,
            is_frag,
            NormType::Scale.label(),
        );

        for chr_idx in 1..chromosomes.len() as i32 {
            // `HiCFileTools.getMatrixZoomData(ds, chr, chr, zoom)`; null -> skip.
            let Some((blocks, tot_size)) =
                hic.contact_records_for(chr_idx, chr_idx, unit, bin_size)?
            else {
                continue;
            };
            let records: Vec<ContactRecord> = blocks.into_iter().flatten().collect();
            let nc = NormCalc::new(records, tot_size.max(0) as usize);

            if build_vc || build_vc_sqrt {
                // buildVCOrVCSQRT
                let mut vc = nc.compute_vc();
                if build_vc_sqrt {
                    let mut vc_sqrt: Vec<f64> = vc.iter().map(|v| v.sqrt()).collect();
                    if build_vc {
                        update_expected_value_and_index(
                            &mut ev_vc,
                            &nc,
                            &mut vc,
                            NormType::Vc,
                            chr_idx,
                            unit,
                            bin_size,
                            &mut vector_blob,
                            &mut index,
                        );
                    }
                    update_expected_value_and_index(
                        &mut ev_vc_sqrt,
                        &nc,
                        &mut vc_sqrt,
                        NormType::VcSqrt,
                        chr_idx,
                        unit,
                        bin_size,
                        &mut vector_blob,
                        &mut index,
                    );
                } else if build_vc {
                    update_expected_value_and_index(
                        &mut ev_vc,
                        &nc,
                        &mut vc,
                        NormType::Vc,
                        chr_idx,
                        unit,
                        bin_size,
                        &mut vector_blob,
                        &mut index,
                    );
                }
            }

            if build_kr {
                let mut kr = nc.compute_kr();
                update_expected_value_and_index(
                    &mut ev_kr,
                    &nc,
                    &mut kr,
                    NormType::Kr,
                    chr_idx,
                    unit,
                    bin_size,
                    &mut vector_blob,
                    &mut index,
                );
            }

            if build_scale {
                if let Some(mut mmba) = nc.compute_mmba() {
                    update_expected_value_and_index(
                        &mut ev_scale,
                        &nc,
                        &mut mmba,
                        NormType::Scale,
                        chr_idx,
                        unit,
                        bin_size,
                        &mut vector_blob,
                        &mut index,
                    );
                }
            }
        }

        // `if (evVC.hasData()) expectedValueCalculations.add(evVC);` — in this order.
        if ev_vc.has_data() {
            expected_values.push(ev_vc);
        }
        if ev_vc_sqrt.has_data() {
            expected_values.push(ev_vc_sqrt);
        }
        if ev_kr.has_data() {
            expected_values.push(ev_kr);
        }
        if ev_scale.has_data() {
            expected_values.push(ev_scale);
        }
    }

    write_norms_to_file(
        hic_path,
        hic.norm_vector_file_position(),
        &mut expected_values,
        &mut index,
        &vector_blob,
    )?;
    Ok(())
}

/// `updateExpectedValueCalculationForChr`: scale the vector by
/// `getSumFactor`, store it (index + blob), then feed it to the EV.
#[allow(clippy::too_many_arguments)]
fn update_expected_value_and_index(
    ev: &mut ExpectedValueCalculation,
    nc: &NormCalc,
    vec: &mut [f64],
    ty: NormType,
    chr_idx: i32,
    unit: &'static str,
    bin_size: i32,
    vector_blob: &mut BufferedByteWriter,
    index: &mut Vec<NormIndexEntry>,
) {
    let factor = nc.get_sum_factor(vec);
    for v in vec.iter_mut() {
        *v *= factor;
    }

    // `updateNormVectorIndexWithVector`
    let position = vector_blob.bytes_written() as u64;
    put_array_values_into_buffer(vector_blob, vec);
    let size_in_bytes = vector_blob.bytes_written() as u64 - position;
    index.push(NormIndexEntry {
        type_label: ty.label(),
        chr_idx,
        unit,
        resolution: bin_size,
        position,
        size_in_bytes: size_in_bytes as i32,
    });

    // `ev.addDistancesFromIterator(chrIdx, zd.getContactRecordList(), vec)`
    for cr in &nc.records {
        let x = cr.bin_x as usize;
        let y = cr.bin_y as usize;
        let value = cr.counts as f64 / (vec[x] * vec[y]);
        ev.add_distance_f64(chr_idx, cr.bin_x, cr.bin_y, value);
    }
}

// ---------------------------------------------------------------------------
// Serialization
// ---------------------------------------------------------------------------

/// One row of the normalization-vector index.
pub struct NormIndexEntry {
    pub type_label: &'static str,
    pub chr_idx: i32,
    pub unit: &'static str,
    pub resolution: i32,
    /// Relative to the vector blob; made absolute just before writing.
    pub position: u64,
    pub size_in_bytes: i32,
}

/// `java.lang.Double.doubleToLongBits`: canonicalise NaN so that every NaN bit
/// pattern serialises identically.
#[inline]
fn canonical_nan(d: f64) -> f64 {
    if d.is_nan() {
        f64::from_bits(0x7ff8_0000_0000_0000)
    } else {
        d
    }
}

/// `NormVectorUpdater.putArrayValuesIntoBuffer`.
fn put_array_values_into_buffer(buffer: &mut BufferedByteWriter, array: &[f64]) {
    buffer.put_int(array.len() as i32);
    for &val in array {
        buffer.put_double(canonical_nan(val));
    }
}

/// `BufferedByteWriter.putNullTerminatedString` (`String.getBytes()` is UTF-8
/// here; all labels are ASCII).
fn put_null_terminated_string(buffer: &mut BufferedByteWriter, s: &str) {
    buffer.put_slice(s.as_bytes());
    buffer.put_u8(0);
}

/// `NormVectorUpdater.writeExpectedValues`.  Note that the Java writes call
/// `ev.computeDensity()` *here*, i.e. only for the EVs that are actually
/// emitted, and only once.
fn write_expected_values(buffer: &mut BufferedByteWriter, evs: &mut [ExpectedValueCalculation]) {
    buffer.put_int(evs.len() as i32);
    for ev in evs.iter_mut() {
        ev.compute_density();
        put_null_terminated_string(buffer, ev.norm_label.unwrap_or("NONE"));
        put_null_terminated_string(buffer, if ev.is_frag { "FRAG" } else { "BP" });
        buffer.put_int(ev.grid_size);
        put_array_values_into_buffer(buffer, &ev.density_avg);
        buffer.put_int(ev.chr_scale_factors.len() as i32);
        for (chr, factor) in ev.chr_scale_factors.iter() {
            buffer.put_int(*chr);
            buffer.put_double(canonical_nan(*factor));
        }
    }
}

/// `NormVectorUpdater.writeNormIndex`.
fn write_norm_index(buffer: &mut BufferedByteWriter, index: &[NormIndexEntry]) {
    buffer.put_int(index.len() as i32);
    for e in index {
        put_null_terminated_string(buffer, e.type_label);
        buffer.put_int(e.chr_idx);
        put_null_terminated_string(buffer, e.unit);
        buffer.put_int(e.resolution);
        buffer.put_long(e.position as i64);
        buffer.put_int(e.size_in_bytes);
    }
}

/// `NormVectorUpdater.writeNormsToBuffer` — the two-pass index sizing.
fn write_norms_to_file(
    hic_path: &Path,
    norm_vector_file_position: u64,
    evs: &mut [ExpectedValueCalculation],
    index: &mut [NormIndexEntry],
    vector_blob: &BufferedByteWriter,
) -> Result<()> {
    let mut ev_buffer = BufferedByteWriter::default();
    write_expected_values(&mut ev_buffer, evs);

    // Get the size of the index in bytes, to compute an offset for the entries.
    let mut measure = BufferedByteWriter::default();
    write_norm_index(&mut measure, index);
    let norm_vector_start_position =
        norm_vector_file_position + ev_buffer.bytes_written() as u64 + measure.bytes_written() as u64;

    for entry in index.iter_mut() {
        entry.position += norm_vector_start_position;
    }

    let mut index_buffer = BufferedByteWriter::default();
    write_norm_index(&mut index_buffer, index);

    let mut f = OpenOptions::new()
        .read(true)
        .write(true)
        .open(hic_path)
        .with_context(|| format!("opening {} for append", hic_path.display()))?;
    // The pre-normalization file ends exactly at `normVectorFilePosition`.
    f.set_len(norm_vector_file_position)
        .context("truncating file at the normalization offset")?;
    f.seek(SeekFrom::Start(norm_vector_file_position))?;
    f.write_all(ev_buffer.get_bytes())?;
    f.write_all(index_buffer.get_bytes())?;
    f.write_all(vector_blob.get_bytes())?;
    f.flush()?;
    Ok(())
}

// ---------------------------------------------------------------------------
// NormVectorUpdater: accumulation
// ---------------------------------------------------------------------------

/// `NormalizationCalculations` for one `(chromosome, resolution)` square matrix.
pub struct NormCalc {
    pub records: Vec<ContactRecord>,
    pub tot_size: usize,
}

impl NormCalc {
    pub fn new(records: Vec<ContactRecord>, tot_size: usize) -> Self {
        Self { records, tot_size }
    }

    /// `computeVC` — sum of rows (off-diagonal counts counted twice).
    pub fn compute_vc(&self) -> Vec<f64> {
        let mut rowsums = vec![0.0f64; self.tot_size];
        for cr in &self.records {
            let x = cr.bin_x as usize;
            let y = cr.bin_y as usize;
            let value = cr.counts as f64;
            rowsums[x] += value;
            if x != y {
                rowsums[y] += value;
            }
        }
        rowsums
    }

    /// `getNormMatrixSumFactor` → `{norm_sum, matrix_sum}`.
    pub fn get_norm_matrix_sum_factor(&self, norm: &[f64]) -> (f64, f64) {
        let mut matrix_sum = 0.0f64;
        let mut norm_sum = 0.0f64;
        for cr in &self.records {
            let x = cr.bin_x as usize;
            let y = cr.bin_y as usize;
            let value = cr.counts as f64;
            if !norm[x].is_nan() && !norm[y].is_nan() && norm[x] > 0.0 && norm[y] > 0.0 {
                // want total sum of matrix, not just upper triangle
                if x == y {
                    norm_sum += value / (norm[x] * norm[y]);
                    matrix_sum += value;
                } else {
                    norm_sum += 2.0 * value / (norm[x] * norm[y]);
                    matrix_sum += 2.0 * value;
                }
            }
        }
        (norm_sum, matrix_sum)
    }

    /// `getSumFactor`: `sqrt(norm_sum / matrix_sum)`.
    pub fn get_sum_factor(&self, norm: &[f64]) -> f64 {
        let (norm_sum, matrix_sum) = self.get_norm_matrix_sum_factor(norm);
        (norm_sum / matrix_sum).sqrt()
    }

    /// `getOffset(percent)`.
    pub fn get_offset(&self, percent: f64) -> Vec<i32> {
        let row_sums = self.compute_vc();
        let mut thresh = 0.0f64;
        if percent > 0.0 {
            let mut pos: Vec<f64> = row_sums.iter().copied().filter(|&s| s != 0.0).collect();
            pos.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            thresh = percentile_legacy(&pos, percent);
        }
        let mut offset = vec![0i32; row_sums.len()];
        let mut index = 0i32;
        for i in 0..row_sums.len() {
            if row_sums[i] <= thresh {
                offset[i] = -1;
            } else {
                offset[i] = index;
                index += 1;
            }
        }
        offset
    }

    /// `sparseMultiplyFromContactRecords` (the KR one: has the `x != y` guard,
    /// does not halve the diagonal).
    pub fn sparse_multiply_from_contact_records(&self, offset: &[i32], vector: &[f64]) -> Vec<f64> {
        let mut result = vec![0.0f64; vector.len()];
        for cr in &self.records {
            let value = cr.counts as f64;
            let row = offset[cr.bin_x as usize];
            let col = offset[cr.bin_y as usize];
            if row != -1 && col != -1 {
                let (row, col) = (row as usize, col as usize);
                result[row] += vector[col] * value;
                if row != col {
                    result[col] += vector[row] * value;
                }
            }
        }
        result
    }

    /// `computeKRNormVector`.  `None` corresponds to Java's `null`.
    pub fn compute_kr_norm_vector(
        &self,
        offset: &[i32],
        x0_in: &[f64],
        tol: f64,
        delta: f64,
    ) -> Option<Vec<f64>> {
        let n = x0_in.len();
        let e = vec![1.0f64; n];
        let g = 0.9f64;
        let etamax = 0.1f64;
        let mut eta = etamax;

        let mut x0 = x0_in.to_vec();
        let rt = tol.powi(2);

        let mut v = self.sparse_multiply_from_contact_records(offset, &x0);
        let mut rk = vec![0.0f64; v.len()];
        for i in 0..v.len() {
            v[i] *= x0[i];
            rk[i] = 1.0 - v[i];
        }
        let mut rho_km1 = rk.iter().fold(0.0f64, |acc, x| acc + x * x);
        let mut rout = rho_km1;
        let mut rold = rout;

        let mut not_changing = 0;
        while rout > rt && not_changing < 100 {
            let mut k = 0i32;
            let mut y = e.clone();
            let mut ynew = vec![0.0f64; n];
            let mut z = vec![0.0f64; n];
            let mut p = vec![0.0f64; n];
            let mut w = vec![0.0f64; n];
            let mut rho_km2 = rho_km1;

            let innertol = (eta * eta * rout).max(rt);
            while rho_km1 > innertol {
                k += 1;
                if k == 1 {
                    rho_km1 = 0.0;
                    for i in 0..z.len() {
                        z[i] = rk[i] / v[i];
                        p[i] = z[i];
                        rho_km1 += rk[i] * z[i];
                    }
                } else {
                    let beta = rho_km1 / rho_km2;
                    for i in 0..p.len() {
                        p[i] = z[i] + beta * p[i];
                    }
                }
                let mut tmp = vec![0.0f64; n];
                for i in 0..tmp.len() {
                    tmp[i] = x0[i] * p[i];
                }
                tmp = self.sparse_multiply_from_contact_records(offset, &tmp);
                let mut alpha = 0.0f64;
                for i in 0..tmp.len() {
                    w[i] = x0[i] * tmp[i] + v[i] * p[i];
                    alpha += p[i] * w[i];
                }
                alpha = rho_km1 / alpha;

                let mut minynew = f64::MAX;
                for i in 0..p.len() {
                    ynew[i] = y[i] + alpha * p[i];
                    if ynew[i] < minynew {
                        minynew = ynew[i];
                    }
                }

                if minynew <= delta {
                    if delta == 0.0 {
                        break;
                    }
                    let mut gamma = f64::MAX;
                    for i in 0..ynew.len() {
                        if alpha * p[i] < 0.0 {
                            let cand = (delta - y[i]) / (alpha * p[i]);
                            if cand < gamma {
                                gamma = cand;
                            }
                        }
                    }
                    for i in 0..y.len() {
                        y[i] += gamma * alpha * p[i];
                    }
                    break;
                }

                rho_km2 = rho_km1;
                rho_km1 = 0.0;
                for i in 0..y.len() {
                    y[i] = ynew[i];
                    rk[i] -= alpha * w[i];
                    z[i] = rk[i] / v[i];
                    rho_km1 += rk[i] * z[i];
                }
            }

            for i in 0..x0.len() {
                x0[i] *= y[i];
            }
            v = self.sparse_multiply_from_contact_records(offset, &x0);
            rho_km1 = 0.0;
            for i in 0..v.len() {
                v[i] *= x0[i];
                rk[i] = 1.0 - v[i];
                rho_km1 += rk[i] * rk[i];
            }
            if (rho_km1 - rout).abs() < 0.000001 || rho_km1.is_infinite() {
                not_changing += 1;
            }
            rout = rho_km1;
            let rat = rout / rold;
            rold = rout;
            let r_norm = rout.sqrt();
            let eta_o = eta;
            eta = g * rat;
            if g * eta_o * eta_o > 0.1 {
                eta = eta.max(g * eta_o * eta_o);
            }
            eta = eta.min(etamax).max(0.5 * tol / r_norm);
        }
        if not_changing >= 100 {
            None
        } else {
            Some(x0)
        }
    }

    /// `computeKR`.
    pub fn compute_kr(&self) -> Vec<f64> {
        let mut offset = self.get_offset(0.0);
        let mut kr: Option<Vec<f64>> = None;
        let mut iteration = 1;
        let mut recalculate = true;

        while recalculate && iteration <= 6 {
            let new_size = offset.iter().filter(|&&o| o != -1).count();
            let x0_init = vec![1.0f64; new_size];

            let result = self.compute_kr_norm_vector(&offset, &x0_init, 0.000001, 0.1);

            recalculate = false;
            let mut _rows_tossed = 0;

            if result.is_none() || iteration == 5 {
                recalculate = true;
                offset = if iteration < 5 {
                    self.get_offset(iteration as f64)
                } else {
                    self.get_offset(10.0)
                };
            } else {
                let x0 = result.unwrap();
                let mut k = vec![0.0f64; self.tot_size];
                for (i, &o) in offset.iter().enumerate() {
                    k[i] = if o == -1 {
                        f64::NAN
                    } else {
                        1.0 / x0[o as usize]
                    };
                }
                let my_sum = self.get_sum_factor(&k);

                let mut index = 0i32;
                for i in 0..k.len() {
                    if k[i] * my_sum < 0.01 {
                        offset[i] = -1;
                        _rows_tossed += 1;
                        recalculate = true;
                    } else if offset[i] != -1 {
                        offset[i] = index;
                        index += 1;
                    }
                }
                kr = Some(k);
            }
            iteration += 1;
        }

        let mut out = kr.unwrap_or_else(|| vec![f64::NAN; self.tot_size]);
        if iteration > 6 && recalculate {
            out = vec![f64::NAN; self.tot_size];
        }
        out
    }

    /// `computeMMBA` → `ZeroScale.mmbaScaleToVector`.
    pub fn compute_mmba(&self) -> Option<Vec<f64>> {
        let target = vec![1.0f64; self.tot_size];
        let scaled = final_scale_scale_to_target_vector(&self.records, &target);
        Some(normalize_vector_by_scale_factor(scaled, &self.records))
    }
}

/// `ZeroScale.normalizeVectorByScaleFactor`.
fn normalize_vector_by_scale_factor(
    mut new_norm_vector: Vec<f64>,
    records: &[ContactRecord],
) -> Vec<f64> {
    for v in new_norm_vector.iter_mut() {
        if *v <= 0.0 || v.is_nan() {
            *v = f64::NAN;
        } else {
            *v = 1.0 / *v;
        }
    }

    let mut normalized_sum_total = 0.0f64;
    let mut sum_total = 0.0f64;
    for cr in records {
        let x = cr.bin_x as usize;
        let y = cr.bin_y as usize;
        let counts = cr.counts as f64;
        if !new_norm_vector[x].is_nan() && !new_norm_vector[y].is_nan() {
            let normalized_value = counts / (new_norm_vector[x] * new_norm_vector[y]);
            normalized_sum_total += normalized_value;
            sum_total += counts;
            if x != y {
                normalized_sum_total += normalized_value;
                sum_total += counts;
            }
        }
    }

    let scale_factor = (normalized_sum_total / sum_total).sqrt();
    for v in new_norm_vector.iter_mut() {
        if !v.is_nan() {
            *v = scale_factor * *v;
        }
    }
    new_norm_vector
}

/// `FinalScale.sparseMultiplyGetRowSums` — halves the diagonal count and has
/// **no** `x != y` guard.
fn sparse_multiply_get_row_sums(records: &[ContactRecord], vector: &[f64]) -> Vec<f64> {
    let mut sum_vector = vec![0.0f64; vector.len()];
    for cr in records {
        let x = cr.bin_x as usize;
        let y = cr.bin_y as usize;
        let mut counts = cr.counts;
        if x == y {
            counts = (counts as f32) * 0.5f32;
        }
        let counts = counts as f64;
        sum_vector[x] += counts * vector[y];
        sum_vector[y] += counts * vector[x];
    }
    sum_vector
}

/// `FinalScale.scaleToTargetVector`.
fn final_scale_scale_to_target_vector(
    records: &[ContactRecord],
    target_vector_initial: &[f64],
) -> Vec<f64> {
    const TOL: f32 = 0.0005f32;
    const MIN_ERROR_THRESHOLD: f32 = 0.02f32;
    const OFFSET: f32 = 0.5f32;
    const MAX_ITER: i32 = 100;
    const TOTAL_ITERATIONS: i32 = 3 * MAX_ITER;

    let mut local_pct_low: f32 = 0.0001f32;
    let mut local_pct_z: f32 = 0.0f32;
    let dp: f32 = 0.0001f32 / 2.0f32;
    let dp1: f32 = 0.0f32;

    let k = target_vector_initial.len();
    // Java would throw ArrayIndexOutOfBoundsException here; the `.hic` files we
    // handle never hit this, but do not panic.
    if k == 0 || records.is_empty() {
        return vec![f64::NAN; k];
    }
    let mut z_target_vector = target_vector_initial.to_vec();
    let mut calculated_vector_b = vec![0.0f64; k];
    let mut row = vec![0.0f64; k];
    let mut row_backup = vec![0.0f64; k];
    let mut dr = vec![0.0f64; k];
    let mut dc = vec![0.0f64; k];
    let mut one = vec![0.0f64; k];
    let mut s = vec![0.0f64; k];
    let mut zz = vec![0.0f64; k];
    let mut current = vec![0.0f64; k];
    let mut bad = vec![0i32; k];
    let mut bad1 = vec![0i32; k];
    let mut report_error_for_iteration = vec![0.0f64; (TOTAL_ITERATIONS + 3) as usize];

    // zz: the positive, non-NaN entries of the target vector, sorted.
    let mut l = 0usize;
    for p in 0..k {
        if z_target_vector[p].is_nan() {
            continue;
        }
        if z_target_vector[p] > 0.0 {
            zz[l] = z_target_vector[p];
            l += 1;
        }
    }
    let mut zz = zz[..l].to_vec();
    zz.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

    let mut zlind = ((l as f32) * local_pct_z + OFFSET).max(0.0f32) as usize;
    let mut zhind =
        ((l as f64) * (1.0 - local_pct_z as f64) + OFFSET as f64).min((l as i64 - 1) as f64)
            as usize;
    let mut z_low = zz[zlind];
    let mut z_high = zz[zhind];

    for p in 0..k {
        if z_target_vector[p] > 0.0 && (z_target_vector[p] < z_low || z_target_vector[p] > z_high) {
            z_target_vector[p] = f64::NAN;
        }
    }

    for p in 0..k {
        one[p] = 1.0;
    }
    for p in 0..k {
        if z_target_vector[p] == 0.0 {
            one[p] = 0.0;
        }
    }

    // removeZerosOnDiag == false
    for p in 0..k {
        bad[p] = 0;
    }

    let mut num_non_zero = vec![0i32; k];
    for cr in records {
        let x = cr.bin_x as usize;
        let y = cr.bin_y as usize;
        num_non_zero[x] += 1;
        if x != y {
            num_non_zero[y] += 1;
        }
    }

    let mut n0 = 0usize;
    let mut r0 = vec![0.0f64; k];
    for p in 0..k {
        if num_non_zero[p] > 0 {
            r0[n0] = num_non_zero[p] as f64;
            n0 += 1;
        }
    }
    let mut r0 = r0[..n0].to_vec();
    r0.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

    let mut rlind = ((n0 as f32) * local_pct_low + OFFSET).max(0.0f32) as usize;
    let mut low = r0[rlind];

    for p in 0..k {
        if (num_non_zero[p] as f64) < low && z_target_vector[p] > 0.0
            || z_target_vector[p].is_nan()
        {
            bad[p] = 1;
            z_target_vector[p] = 1.0;
        }
    }

    row = sparse_multiply_get_row_sums(records, &one);
    row_backup.copy_from_slice(&row);

    for p in 0..k {
        dr[p] = 1.0 - bad[p] as f64;
    }
    dc.copy_from_slice(&dr);
    one.copy_from_slice(&dr);

    for p in 0..k {
        if z_target_vector[p] == 0.0 {
            one[p] = 0.0;
        }
    }
    for p in 0..k {
        bad1[p] = (1.0 - one[p]) as i32;
    }

    current.copy_from_slice(&dr);

    let mut ber = 10.0 * (1.0 + TOL as f64);
    let mut err = ber;
    let mut iter = 0i32;
    let mut nerr = 0usize;
    let mut errors = vec![0.0f64; 10000];
    let mut all_iters_i = 0usize;

    while (ber > TOL as f64 || err > 5.0 * TOL as f64)
        && iter < MAX_ITER
        && (all_iters_i as i32) < TOTAL_ITERATIONS
        // Java promotes these `float` counters to `double` before comparing
        // against the `double` literals `0.2` / `0.1`.
        && (local_pct_low as f64) <= 0.2
        && (local_pct_z as f64) <= 0.1
    {
        iter += 1;
        all_iters_i += 1;
        let mut fail = 1i32;

        for p in 0..k {
            if bad1[p] == 1 {
                row[p] = 1.0;
            }
        }
        for p in 0..k {
            s[p] = z_target_vector[p] / row[p];
        }
        for p in 0..k {
            dr[p] *= s[p];
        }

        let mut col = sparse_multiply_get_row_sums(records, &dr);
        for p in 0..k {
            col[p] *= dc[p];
        }
        for p in 0..k {
            if bad1[p] == 1 {
                col[p] = 1.0;
            }
        }
        for p in 0..k {
            s[p] = z_target_vector[p] / col[p];
        }
        for p in 0..k {
            dc[p] *= s[p];
        }

        row = sparse_multiply_get_row_sums(records, &dc);
        for p in 0..k {
            row[p] *= dr[p];
        }

        for p in 0..k {
            calculated_vector_b[p] = (dr[p] * dc[p]).sqrt();
        }

        ber = 0.0;
        for p in 0..k {
            if bad1[p] == 1 {
                continue;
            }
            let temp_err = (calculated_vector_b[p] - current[p]).abs();
            if temp_err > ber {
                ber = temp_err;
            }
        }

        report_error_for_iteration[all_iters_i - 1] = ber;

        if iter % 10 == 0 {
            let col = sparse_multiply_get_row_sums(records, &calculated_vector_b);
            err = 0.0;
            for p in 0..k {
                if bad1[p] == 1 {
                    continue;
                }
                let temp_err =
                    (col[p] * calculated_vector_b[p] - z_target_vector[p]).abs();
                if err < temp_err {
                    err = temp_err;
                }
            }
            errors[nerr] = err;
            nerr += 1;
        }

        current.copy_from_slice(&calculated_vector_b);

        if ber < TOL as f64
            && (nerr < 2 || (nerr >= 2 && errors[nerr - 1] < 0.5 * errors[nerr - 2]))
        {
            continue;
        }

        if iter > 5 {
            for p in 1..=5usize {
                if report_error_for_iteration[all_iters_i - p]
                    * (1.0 + MIN_ERROR_THRESHOLD as f64)
                    < report_error_for_iteration[all_iters_i - p - 1]
                {
                    fail = 0;
                }
            }

            if nerr >= 2 && errors[nerr - 1] > 0.75 * errors[nerr - 2] {
                fail = 1;
            }
            if iter >= MAX_ITER {
                fail = 1;
            }

            if fail == 1 {
                local_pct_low += dp;
                local_pct_z += dp1;
                nerr = 0;
                rlind = ((n0 as f32) * local_pct_low + OFFSET).max(0.0f32) as usize;
                low = r0[rlind];
                zlind = ((l as f32) * local_pct_z + OFFSET).max(0.0f32) as usize;
                zhind = ((l as f64) * (1.0 - local_pct_z as f64) + OFFSET as f64)
                    .min((l as i64 - 1) as f64) as usize;
                z_low = zz[zlind];
                z_high = zz[zhind];
                for p in 0..k {
                    if z_target_vector[p] > 0.0
                        && (z_target_vector[p] < z_low || z_target_vector[p] > z_high)
                    {
                        z_target_vector[p] = f64::NAN;
                    }
                }
                for p in 0..k {
                    if ((num_non_zero[p] as f64) < low && z_target_vector[p] > 0.0)
                        || z_target_vector[p].is_nan()
                    {
                        bad[p] = 1;
                        bad1[p] = 1;
                        one[p] = 0.0;
                        z_target_vector[p] = 1.0;
                    }
                }

                ber = 10.0 * (1.0 + TOL as f64);
                err = 10.0 * (1.0 + TOL as f64);

                if report_error_for_iteration[all_iters_i - 1]
                    > report_error_for_iteration[all_iters_i - 6]
                {
                    for p in 0..k {
                        dr[p] = 1.0 - bad[p] as f64;
                    }
                    dc.copy_from_slice(&dr);
                    one.copy_from_slice(&dr);
                    current.copy_from_slice(&dr);
                    row.copy_from_slice(&row_backup);
                } else {
                    for p in 0..k {
                        dr[p] *= 1.0 - bad[p] as f64;
                    }
                    for p in 0..k {
                        dc[p] *= 1.0 - bad[p] as f64;
                    }
                }
                iter = 0;
            }
        }
    }

    if iter % 10 == 0 {
        let col = sparse_multiply_get_row_sums(records, &calculated_vector_b);
        err = 0.0;
        for p in 0..k {
            if bad1[p] == 1 {
                continue;
            }
            let temp_err = (col[p] * calculated_vector_b[p] - z_target_vector[p]).abs();
            if err < temp_err {
                err = temp_err;
            }
        }
    }

    let idx = all_iters_i + 2;
    report_error_for_iteration[idx - 1] = ber;
    report_error_for_iteration[idx] = err;

    for p in 0..k {
        if bad[p] == 1 {
            calculated_vector_b[p] = f64::NAN;
        }
    }

    calculated_vector_b
}

/// `org.apache.commons.math.stat.StatUtils.percentile` (legacy / type-7
/// `POSITION = p * (n + 1) / 100` interpolation).  `values` must be sorted.
fn percentile_legacy(values: &[f64], p: f64) -> f64 {
    let n = values.len() as f64;
    let pos = p * (n + 1.0) / 100.0;
    if pos < 1.0 {
        return values[0];
    }
    if pos >= n {
        return values[values.len() - 1];
    }
    let fpos = pos.floor();
    let int_pos = fpos as usize;
    let dif = pos - fpos;
    let lower = values[int_pos - 1];
    let upper = values[int_pos];
    lower + dif * (upper - lower)
}

// ---------------------------------------------------------------------------
// Legacy compatibility helper
// ---------------------------------------------------------------------------

/// Compute the normalization vectors for a matrix the way
/// `NormalizationCalculations.getNorm` would (including the `getSumFactor`
/// rescale).  Exposed mainly for tests / debugging; the `pre` driver uses the
/// individual `compute_*` methods.
pub fn get_norm(nc: &NormCalc, ty: NormType) -> Option<Vec<f64>> {
    let mut norm = match ty {
        NormType::Vc | NormType::VcSqrt => nc.compute_vc(),
        NormType::Kr => nc.compute_kr(),
        NormType::Scale => nc.compute_mmba()?,
    };
    let factor = nc.get_sum_factor(&norm);
    for v in norm.iter_mut() {
        *v *= factor;
    }
    Some(norm)
}

// Re-exported for convenience.
pub use crate::hicread::ContactRecord as NormContactRecord;


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn percentile_matches_commons_math_legacy() {
        let mut v: Vec<f64> = vec![1.0, 2.0, 3.0, 4.0];
        v.sort_by(|a, b| a.partial_cmp(b).unwrap());
        // n = 4; p = 50 -> pos = 2.5 -> lower = v[1], upper = v[2], dif = .5
        assert_eq!(percentile_legacy(&v, 50.0), 2.5);
        // p = 10 -> pos = 0.5 < 1 -> min
        assert_eq!(percentile_legacy(&v, 10.0), 1.0);
        // p = 90 -> pos = 4.5 >= 4 -> max
        assert_eq!(percentile_legacy(&v, 90.0), 4.0);
    }

    #[test]
    fn canonical_nan_is_stable() {
        assert_eq!(
            canonical_nan(f64::NAN).to_bits(),
            0x7ff8_0000_0000_0000
        );
        assert_eq!(
            canonical_nan(f64::from_bits(0xfff8_0000_0000_0000)).to_bits(),
            0x7ff8_0000_0000_0000
        );
        assert_eq!(canonical_nan(1.5), 1.5);
    }
}
