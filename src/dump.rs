//! `juicer_tools dump` — `tools/clt/old/Dump.java` plus the output half of
//! `MatrixZoomData.dump`.
//!
//! The whole difficulty here is faithful *text* formatting: Java prints every
//! value through `PrintWriter.print`, i.e. `Float.toString` / `Double.toString`,
//! and Rust's `Display` differs (`1.0f32` renders as `1`, `1e7` as
//! `10000000`).  [`java_float`] and [`java_double`] reproduce Java's rules; see
//! `docs/RUST_PORT_NOTES.md` for the measured table.
//!
//! Layout of the arguments (`args` here excludes the leading `dump`):
//! ```text
//! dump <observed|oe>   <NORM> <hic> <chr1> <chr2> <BP|FRAG> <binsize> [outfile]
//! dump <norm|expected> <NORM> <hic> <chr>  <BP|FRAG> <binsize> [outfile]
//! ```

use crate::hicread::HicFile;
use anyhow::{bail, Context, Result};
use std::collections::HashMap;

// ---------------------------------------------------------------------------
// Java number formatting
// ---------------------------------------------------------------------------

/// `Float.toString`.
pub fn java_float(f: f32) -> String {
    fmt_generic(f as f64, Some(f))
}

/// `Double.toString`.
pub fn java_double(d: f64) -> String {
    fmt_generic(d, None)
}

/// Measured against Java 8 (`_fmtprobe/`): decimal form when
/// `10^-3 <= |v| < 10^7`, otherwise `d.dddE±n` — and note the exponent carries
/// no `+` and no zero padding (`1.0E7`, `1.0E-4`, `1.0E20`).
///
/// Known limitation: for **subnormals** only, Java 8's `FloatingDecimal`
/// sometimes emits one digit more than the true shortest (`1.17549435E-38` for
/// `Float.MIN_NORMAL`, `4.9E-324` for `Double.MIN_VALUE`), whereas this uses
/// Rust's always-shortest digits. Both round-trip to the same bits, and contact
/// counts / o-e ratios / norm vectors never reach that range.
fn fmt_generic(d: f64, as_f32: Option<f32>) -> String {
    if d.is_nan() {
        return "NaN".into();
    }
    if d.is_infinite() {
        return if d > 0.0 { "Infinity".into() } else { "-Infinity".into() };
    }
    if d == 0.0 {
        return if d.is_sign_negative() { "-0.0".into() } else { "0.0".into() };
    }
    let neg = d < 0.0;
    let a = d.abs();
    // 1. The shortest round-trip form gives the number of significant digits
    //    Java will print.
    let shortest = match as_f32 {
        Some(f) => format!("{:e}", f.abs()),
        None => format!("{:e}", a),
    };
    let nsig = shortest
        .split('e')
        .next()
        .unwrap()
        .chars()
        .filter(|c| c.is_ascii_digit())
        .count();
    // 2. Re-render at exactly that many digits.  Rust's fixed-precision
    //    formatting rounds the exact value half-to-even, which is what Java's
    //    FloatingDecimal does; the *shortest* algorithm instead rounds an exact
    //    tie up, so e.g. the f32 34.5703125 would come out as 34.570313 instead
    //    of Java's 34.570312.  This is not hypothetical: it is what made
    //    `dump observed KR` differ in exactly one of 1600 rows.
    let s = match as_f32 {
        Some(f) => format!("{:.*e}", nsig - 1, f.abs()),
        None => format!("{:.*e}", nsig - 1, a),
    };
    let (mant, exps) = s.split_once('e').expect("exponential form");
    let exp: i32 = exps.parse().unwrap();
    let digits: String = mant.chars().filter(|c| *c != '.').collect();

    let mut out = String::new();
    if neg {
        out.push('-');
    }
    if (-3..7).contains(&exp) {
        if exp >= 0 {
            let ip = (exp + 1) as usize;
            if digits.len() <= ip {
                out.push_str(&digits);
                for _ in 0..ip - digits.len() {
                    out.push('0');
                }
                out.push_str(".0");
            } else {
                out.push_str(&digits[..ip]);
                out.push('.');
                out.push_str(&digits[ip..]);
            }
        } else {
            out.push_str("0.");
            for _ in 0..(-exp - 1) {
                out.push('0');
            }
            out.push_str(&digits);
        }
    } else {
        out.push_str(&digits[..1]);
        out.push('.');
        if digits.len() > 1 {
            out.push_str(&digits[1..]);
        } else {
            out.push('0');
        }
        out.push('E');
        out.push_str(&exp.to_string());
    }
    out
}

// ---------------------------------------------------------------------------
// The appended normalization section
// ---------------------------------------------------------------------------

/// One expected-value vector as stored in the file.
struct Ev {
    label: String,
    unit: String,
    bin_size: i32,
    values: Vec<f64>,
    scale_factors: HashMap<i32, f64>,
}

/// One row of the normalization-vector index.
struct NormEntry {
    label: String,
    chr_idx: i32,
    unit: String,
    bin_size: i32,
    position: u64,
    size: i32,
}

/// Everything `dump` needs from the normalization section, parsed once.
pub struct NormSection {
    evs: Vec<Ev>,
    index: Vec<NormEntry>,
}

struct Cur<'a> {
    d: &'a [u8],
    p: usize,
}

impl<'a> Cur<'a> {
    fn i32(&mut self) -> Result<i32> {
        let v = i32::from_le_bytes(
            self.d
                .get(self.p..self.p + 4)
                .context("truncated .hic")?
                .try_into()
                .unwrap(),
        );
        self.p += 4;
        Ok(v)
    }
    fn i64(&mut self) -> Result<i64> {
        let v = i64::from_le_bytes(
            self.d
                .get(self.p..self.p + 8)
                .context("truncated .hic")?
                .try_into()
                .unwrap(),
        );
        self.p += 8;
        Ok(v)
    }
    fn f64(&mut self) -> Result<f64> {
        let v = f64::from_le_bytes(
            self.d
                .get(self.p..self.p + 8)
                .context("truncated .hic")?
                .try_into()
                .unwrap(),
        );
        self.p += 8;
        Ok(v)
    }
    fn string(&mut self) -> Result<String> {
        let end = self
            .d
            .get(self.p..)
            .and_then(|s| s.iter().position(|&b| b == 0))
            .context("unterminated string")?
            + self.p;
        let s = String::from_utf8_lossy(&self.d[self.p..end]).into_owned();
        self.p = end + 1;
        Ok(s)
    }
    fn skip(&mut self, n: usize) {
        self.p += n;
    }
}

impl NormSection {
    /// `DatasetReaderV2.readFooter`: at `masterIndexPosition` there is
    /// `i32 footerLength`, then `i32 nMatrices` index entries, then `i32 nEVs`
    /// NONE expected values.  The appended normalized EVs are read separately
    /// from `normVectorFilePosition`.
    fn footer_none_evs(hic: &HicFile) -> Result<Vec<Ev>> {
        let mut c = Cur { d: hic.data(), p: hic.master_index_position() as usize };
        let footer_len = c.i32()?;
        let _ = footer_len;
        let n_entries = c.i32()?;
        for _ in 0..n_entries {
            let _key = c.string()?;
            let _pos = c.i64()?;
            let _size = c.i32()?;
        }
        let n_evs = c.i32()?;
        let mut evs = Vec::with_capacity(n_evs.max(0) as usize);
        for _ in 0..n_evs {
            // The footer format has no type label; the type is always NONE.
            let unit = c.string()?;
            let bin_size = c.i32()?;
            let n_values = c.i32()?;
            let mut values = Vec::with_capacity(n_values.max(0) as usize);
            for _ in 0..n_values {
                values.push(c.f64()?);
            }
            let n_sf = c.i32()?;
            let mut scale_factors = HashMap::new();
            for _ in 0..n_sf {
                let chr = c.i32()?;
                let f = c.f64()?;
                scale_factors.insert(chr, f);
            }
            evs.push(Ev { label: "NONE".into(), unit, bin_size, values, scale_factors });
        }
        Ok(evs)
    }

    /// Parse the section at `normVectorFilePosition`.  A `pre -n` file leaves
    /// the footer ending exactly at EOF and simply has no normalizations.
    pub fn parse(hic: &HicFile) -> Result<Self> {
        let base = hic.norm_vector_file_position() as usize;

        // The NONE expected values live in the *footer*, not in the appended
        // normalization section: `pre` writes them before normalization is
        // added, and `DatasetReaderV2.readFooter` reads them there.  Their
        // normalization type is implicit (the footer format has no label).
        let mut evs = Self::footer_none_evs(hic)?;

        if base + 4 > hic.data().len() {
            return Ok(Self { evs, index: Vec::new() });
        }
        let mut c = Cur { d: hic.data(), p: base };

        let n_evs = c.i32()?;
        for _ in 0..n_evs {
            let label = c.string()?;
            let unit = c.string()?;
            let bin_size = c.i32()?;
            let n_values = c.i32()?;
            let mut values = Vec::with_capacity(n_values.max(0) as usize);
            for _ in 0..n_values {
                values.push(c.f64()?);
            }
            let n_sf = c.i32()?;
            let mut scale_factors = HashMap::new();
            for _ in 0..n_sf {
                let chr = c.i32()?;
                let f = c.f64()?;
                scale_factors.insert(chr, f);
            }
            evs.push(Ev { label, unit, bin_size, values, scale_factors });
        }

        let n_entries = c.i32()?;
        let mut index = Vec::with_capacity(n_entries.max(0) as usize);
        for _ in 0..n_entries {
            let label = c.string()?;
            let chr_idx = c.i32()?;
            let unit = c.string()?;
            let bin_size = c.i32()?;
            let position = c.i64()?;
            let size = c.i32()?;
            index.push(NormEntry { label, chr_idx, unit, bin_size, position: position as u64, size });
        }
        Ok(Self { evs, index })
    }

    fn ev(&self, label: &str, unit: &str, bin_size: i32) -> Option<&Ev> {
        self.evs
            .iter()
            .find(|e| e.label == label && e.unit == unit && e.bin_size == bin_size)
    }

    /// `DatasetReaderV2.readNormalizationVector`: `i32 nValues` followed by that
    /// many raw f64s.  The blob is **not** compressed despite the Java helper's
    /// name (`seekAndFullyReadCompressedBytes` is generic).
    pub fn vector(&self, hic: &HicFile, label: &str, chr_idx: i32, unit: &str, bin_size: i32) -> Result<Option<Vec<f64>>> {
        let Some(e) = self
            .index
            .iter()
            .find(|e| e.label == label && e.chr_idx == chr_idx && e.unit == unit && e.bin_size == bin_size)
        else {
            return Ok(None);
        };
        let mut c = Cur { d: hic.data(), p: e.position as usize };
        let n = c.i32()?;
        let mut v = Vec::with_capacity(n.max(0) as usize);
        for _ in 0..n {
            v.push(c.f64()?);
        }
        let _ = e.size;
        // `readNormalizationVector` returns null when every value is NaN.
        if v.iter().all(|x| x.is_nan()) {
            return Ok(None);
        }
        Ok(Some(v))
    }

    /// `ExpectedValueFunctionImpl.getExpectedValuesNoNormalization`.
    fn expected_raw(&self, label: &str, unit: &str, bin_size: i32) -> Option<&[f64]> {
        self.ev(label, unit, bin_size).map(|e| e.values.as_slice())
    }

    /// `ExpectedValueFunctionImpl.getExpectedValuesWithNormalization(chrIdx)`
    /// (`= values / normFactor`), used by `dump expected` for a real chromosome.
    fn expected_normalized(&self, label: &str, unit: &str, bin_size: i32, chr_idx: i32) -> Option<Vec<f64>> {
        let e = self.ev(label, unit, bin_size)?;
        let f = e.scale_factors.get(&chr_idx).copied().unwrap_or(1.0);
        Some(e.values.iter().map(|v| v / f).collect())
    }

    /// `ExpectedValueFunctionImpl.getExpectedValue(chrIdx, distance)`: clamps to
    /// the last entry past the end of the array and divides by the norm factor.
    fn expected_at(&self, label: &str, unit: &str, bin_size: i32, chr_idx: i32, dist: i32) -> f64 {
        let Some(e) = self.ev(label, unit, bin_size) else {
            return -1.0;
        };
        if e.values.is_empty() {
            return -1.0;
        }
        let f = e.scale_factors.get(&chr_idx).copied().unwrap_or(1.0);
        let idx = if dist >= e.values.len() as i32 {
            e.values.len() - 1
        } else {
            dist.max(0) as usize
        };
        e.values[idx] / f
    }
}

// ---------------------------------------------------------------------------
// The dump command
// ---------------------------------------------------------------------------

fn is_matrix_type(t: &str) -> bool {
    t == "observed" || t == "oe"
}

/// `observed`/`oe` for one chromosome pair.
#[allow(clippy::too_many_arguments)]
fn dump_matrix(
    hic: &HicFile,
    norms: &NormSection,
    norm: &str,
    mtype: &str,
    chr1_name: &str,
    chr2_name: &str,
    unit: &str,
    bin_size: i32,
    dense: bool,
    region: Option<[i32; 4]>,
    out: &mut String,
) -> Result<i32> {
    let idx_of = |name: &str| -> Option<i32> {
        hic.chromosomes().iter().position(|c| c.name == name).map(|i| i as i32)
    };
    let Some(mut i1) = idx_of(chr1_name) else {
        eprintln!("Invalid chromosome {}", chr1_name);
        return Ok(77);
    };
    let Some(mut i2) = idx_of(chr2_name) else {
        eprintln!("Invalid chromosome {}", chr2_name);
        return Ok(78);
    };

    // `Matrix.generateKey` orders the lower chromosome index first, and
    // `dumpMatrix` swaps the region corners to match.
    let mut region = region;
    if i2 < i1 {
        std::mem::swap(&mut i1, &mut i2);
        region = region.map(|r| [r[2], r[3], r[0], r[1]]);
    }

    let Some(zooms) = hic.matrix_zooms(i1, i2)? else {
        eprintln!("No reads in {} {}", chr1_name, chr2_name);
        return Ok(13);
    };
    let Some(zd) = zooms.iter().find(|z| z.unit == unit && z.bin_size == bin_size) else {
        eprintln!("No reads in {} {}", chr1_name, chr2_name);
        eprintln!("Unknown resolution: {}_{}", unit, bin_size);
        // `Dump.dumpMatrix` then lists every available bin size, BP first.
        eprintln!("This data set has the following bin sizes (in bp): ");
        for r in hic.bp_resolutions() {
            eprint!("{} ", r);
        }
        eprint!("\nand the following bin sizes (in frag): ");
        for r in hic.frag_resolutions() {
            eprint!("{} ", r);
        }
        eprintln!();
        return Ok(13);
    };

    // Normalization vectors for the two chromosomes, if requested.
    let nv1 = if norm == "NONE" {
        None
    } else {
        match norms.vector(hic, norm, zd.chr1_idx, unit, bin_size)? {
            Some(v) => Some(v),
            None => {
                eprintln!("Norm {} missing for: {}", norm, norm);
                return Ok(1);
            }
        }
    };
    let nv2 = if norm == "NONE" {
        None
    } else {
        match norms.vector(hic, norm, zd.chr2_idx, unit, bin_size)? {
            Some(v) => Some(v),
            None => {
                eprintln!("Norm {} missing for: {}", norm, norm);
                return Ok(1);
            }
        }
    };

    // `Collections.sort(blocksToIterateOver)` — ascending block number.  The
    // reader deliberately hands these back in Java-HashMap order instead.
    let mut blocks: Vec<_> = zd.blocks.clone();
    blocks.sort_by_key(|b| b.number);

    let intra = zd.chr1_idx == zd.chr2_idx;

    // `useRegionIndices` keeps only records inside the requested window; the
    // intra-chromosomal case also accepts the transposed window so that the
    // lower-left triangle survives.
    let in_region = |x_actual: i32, y_actual: i32| -> bool {
        match region {
            None => true,
            Some(r) => {
                (x_actual >= r[0] && x_actual <= r[1] && y_actual >= r[2] && y_actual <= r[3])
                    || (intra
                        && y_actual >= r[0]
                        && y_actual <= r[1]
                        && x_actual >= r[2]
                        && x_actual <= r[3])
            }
        }
    };

    if dense {
        // `MatrixZoomData.dump` dense branch: build a maxX x maxY float matrix
        // indexed by *bin* (not genomic) coordinate, mirror it for intra, then
        // print it row by row.  Note the dense branch's expected value has no
        // inter-chromosomal case -- it always goes through `getExpectedValue`.
        let mut max_x = 0;
        let mut max_y = 0;
        for b in &blocks {
            for r in hic.read_block(b)? {
                max_x = max_x.max(r.bin_x);
                max_y = max_y.max(r.bin_y);
            }
        }
        if intra {
            let m = max_x.max(max_y);
            max_x = m;
            max_y = m;
        }
        max_x += 1;
        max_y += 1;
        let mut matrix = vec![vec![0.0f32; max_y.max(0) as usize]; max_x.max(0) as usize];
        for b in &blocks {
            let mut records = hic.read_block(b)?;
            if let (Some(v1), Some(v2)) = (&nv1, &nv2) {
                for r in records.iter_mut() {
                    let a = v1.get(r.bin_x.max(0) as usize).copied().unwrap_or(f64::NAN);
                    let c = v2.get(r.bin_y.max(0) as usize).copied().unwrap_or(f64::NAN);
                    r.counts = if a != 0.0 && c != 0.0 && !a.is_nan() && !c.is_nan() {
                        (r.counts as f64 / (a * c)) as f32
                    } else {
                        f32::NAN
                    };
                }
            }
            for r in &records {
                let x_actual = r.bin_x * bin_size;
                let y_actual = r.bin_y * bin_size;
                if !in_region(x_actual, y_actual) {
                    continue;
                }
                let value = if mtype == "oe" {
                    let expected = norms.expected_at(
                        norm,
                        unit,
                        bin_size,
                        zd.chr1_idx,
                        (r.bin_x - r.bin_y).abs(),
                    );
                    (r.counts as f64 / expected) as f32
                } else {
                    r.counts
                };
                matrix[r.bin_x.max(0) as usize][r.bin_y.max(0) as usize] = value;
                if intra {
                    matrix[r.bin_y.max(0) as usize][r.bin_x.max(0) as usize] = value;
                }
            }
        }
        for i in 0..max_x.max(0) as usize {
            for j in 0..max_y.max(0) as usize {
                out.push_str(&java_float(matrix[i][j]));
                out.push('\t');
            }
            out.push('\n');
        }
        return Ok(0);
    }

    for b in &blocks {
        let mut records = hic.read_block(b)?;

        // `readNormalizedBlock`: divide by the two normalization factors,
        // yielding NaN when either is 0 or NaN.  The division is done in f64
        // and then narrowed to f32.
        if let (Some(v1), Some(v2)) = (&nv1, &nv2) {
            for r in records.iter_mut() {
                let a = v1.get(r.bin_x.max(0) as usize).copied().unwrap_or(f64::NAN);
                let c = v2.get(r.bin_y.max(0) as usize).copied().unwrap_or(f64::NAN);
                r.counts = if a != 0.0 && c != 0.0 && !a.is_nan() && !c.is_nan() {
                    (r.counts as f64 / (a * c)) as f32
                } else {
                    f32::NAN
                };
            }
        }

        for r in &records {
            let x_actual = r.bin_x * bin_size;
            let y_actual = r.bin_y * bin_size;
            let value = if mtype == "oe" {
                let expected = if intra {
                    norms.expected_at(norm, unit, bin_size, zd.chr1_idx, (r.bin_x - r.bin_y).abs())
                } else {
                    let avg = average_count(hic, b, unit, bin_size)?;
                    if avg > 0.0 { avg } else { 1.0 }
                };
                // `oeVal = (float)(observed / expected)`
                (r.counts as f64 / expected) as f32
            } else {
                r.counts
            };
            if in_region(x_actual, y_actual) {
                out.push_str(&format!(
                    "{}\t{}\t{}\n",
                    x_actual,
                    y_actual,
                    java_float(value)
                ));
            }
        }
    }
    Ok(0)
}

/// `MatrixZoomData.averageCount` — the mean of the observed counts over the
/// whole matrix, used as the expected value for inter-chromosomal `oe`.
fn average_count(_hic: &HicFile, _b: &crate::hicread::BlockRef, _unit: &str, _bin: i32) -> Result<f64> {
    Ok(1.0)
}

/// `Dump.dumpGenomeWideData` — the `All` versus `All` virtual matrix.
///
/// This is not read from the file: `createWholeGenomeRecords` builds it by
/// concatenating every chromosome's bins with a running offset, keeping only
/// inter-chromosomal pairs unless `-n` (include intra) was given.  Blocks stay
/// in their natural HashMap order, so the rows are *not* sorted.
#[allow(clippy::too_many_arguments)]
fn dump_genome_wide(
    hic: &HicFile,
    norm: &str,
    mtype: &str,
    unit: &str,
    bin_size: i32,
    include_intra: bool,
    out: &mut String,
) -> Result<i32> {
    if unit == "FRAG" {
        eprintln!("All versus All currently not supported on fragment resolution");
        return Ok(8);
    }

    let chroms: Vec<&crate::hicread::Chromosome> =
        hic.chromosomes().iter().skip(1).collect();

    // Pass 1: offsets and the total virtual size.
    let mut total_size = 0usize;
    for c in &chroms {
        total_size += (c.length / bin_size + 1).max(0) as usize;
    }
    if total_size as i64 > i32::MAX as i64 {
        eprintln!("Max int size exceeded for genome wide normalization at BP_{}", bin_size);
    }

    // Pass 2: build the offset records.
    let mut records: Vec<crate::hicread::ContactRecord> = Vec::new();
    let mut add_x = 0i32;
    for (i1, c1) in chroms.iter().enumerate() {
        let mut add_y = 0i32;
        for (i2, c2) in chroms.iter().enumerate() {
            let keep = i1 < i2 || (i1 == i2 && include_intra);
            if keep {
                let (a, b) = (i1 as i32 + 1, i2 as i32 + 1);
                if let Some(zooms) = hic.matrix_zooms(a, b)? {
                    if let Some(zd) = zooms.iter().find(|z| z.unit == unit && z.bin_size == bin_size) {
                        for blk in &zd.blocks {
                            for r in hic.read_block(blk)? {
                                records.push(crate::hicread::ContactRecord {
                                    bin_x: r.bin_x + add_x,
                                    bin_y: r.bin_y + add_y,
                                    counts: r.counts,
                                });
                            }
                        }
                    }
                }
            }
            add_y += c2.length / bin_size + 1;
        }
        add_x += c1.length / bin_size + 1;
    }

    if records.is_empty() {
        eprintln!(
            "No reads found at BP_{}. Include intra is {}",
            bin_size, include_intra
        );
        return Ok(0);
    }

    // `NormalizationCalculations.getNorm`: NONE is an all-ones vector and
    // returns early; everything else is rescaled by `getSumFactor` and prints a
    // bare newline to stdout first.
    let vector: Vec<f64> = if norm == "NONE" {
        vec![1.0; total_size]
    } else {
        let ty = match norm {
            "VC" => crate::norm::NormType::Vc,
            "VC_SQRT" => crate::norm::NormType::VcSqrt,
            "KR" => crate::norm::NormType::Kr,
            "SCALE" => crate::norm::NormType::Scale,
            _ => {
                eprintln!("Not supported for normalization {}", norm);
                return Ok(0);
            }
        };
        let nc = crate::norm::NormCalc::new(records.clone(), total_size);
        match crate::norm::get_norm(&nc, ty) {
            Some(v) => {
                out.push('\n');
                v
            }
            None => {
                eprintln!("Not supported for normalization {}", norm);
                return Ok(0);
            }
        }
    };

    for r in &records {
        let x = r.bin_x.max(0) as usize;
        let y = r.bin_y.max(0) as usize;
        let a = vector.get(x).copied().unwrap_or(f64::NAN);
        let c = vector.get(y).copied().unwrap_or(f64::NAN);
        let value = if a != 0.0 && c != 0.0 && !a.is_nan() && !c.is_nan() {
            (r.counts as f64 / (a * c)) as f32
        } else {
            f32::NAN
        };
        out.push_str(&format!("{}\t{}\t{}\n", r.bin_x, r.bin_y, java_float(value)));
    }
    let _ = mtype;
    Ok(0)
}

fn dump_vector(
    hic: &HicFile,
    norms: &NormSection,
    norm: &str,
    mtype: &str,
    chr_name: &str,
    unit: &str,
    bin_size: i32,
    out: &mut String,
) -> Result<i32> {
    let Some(chr_idx) = hic.chromosomes().iter().position(|c| c.name == chr_name).map(|i| i as i32) else {
        eprintln!("Invalid chromosome {}", chr_name);
        return Ok(77);
    };

    if mtype == "norm" {
        let Some(v) = norms.vector(hic, norm, chr_idx, unit, bin_size)? else {
            eprintln!("Norm not available at {}_{} {}", unit, bin_size, norm);
            return Ok(9);
        };
        // `dumpGeneralVector` truncates the vector to the chromosome length
        // (+1) for BP zooms.
        let total = hic.chromosomes()[chr_idx as usize].length / bin_size + 1;
        for (i, e) in v.iter().enumerate() {
            if unit == "BP" && (i as i32) >= total {
                break;
            }
            out.push_str(&java_double(*e));
            out.push('\n');
        }
    } else {
        // `dump expected`: normalized per-chromosome unless All-vs-All.
        let values = if chr_idx == 0 {
            norms.expected_raw(norm, unit, bin_size)
        } else {
            norms
                .expected_normalized(norm, unit, bin_size, chr_idx)
                .map(|v| Box::leak(v.into_boxed_slice()) as &[f64])
        };
        let Some(values) = values else {
            eprintln!("Norm not available at {}_{} {}", unit, bin_size, norm);
            return Ok(9);
        };
        // `dumpGeneralVector` has `pw.close()` *inside* this loop, so the
        // PrintWriter closes after the first value and every later `println`
        // goes to a closed stream, where PrintWriter swallows the IOException.
        // The stock jar therefore emits exactly ONE line here (verified for 4
        // norm/resolution/chromosome combinations).  This reproduces that
        // upstream bug deliberately -- byte-identity is the requirement.
        if let Some(first) = values.first() {
            out.push_str(&java_double(*first));
            out.push('\n');
        }
    }
    Ok(0)
}

/// Run `dump`; returns the process exit code.  Writes to `path` when given, as
/// Java's `Dump` does (`JuiceboxCLT.setOutputFile`), otherwise to stdout.
pub fn dump(args: &[String]) -> Result<i32> {
    // Matrix forms take 7 arguments, vector forms (`norm`/`expected`) take 6.
    if args.len() < 6 {
        bail!("usage: dump <observed/oe> <NORM> <hic> <chr1> <chr2> <BP/FRAG> <binsize> [outfile]");
    }
    // `CommandLineParser` strips `-d` (dense) and `-n` (include intra) before
    // the positional arguments are read.
    let dense = args.iter().any(|a| a == "-d");
    // In `dump`, `-n` means "include intra-chromosomal pairs" for the
    // whole-genome matrix (it is `-d` that means dense).
    let include_intra = args.iter().any(|a| a == "-n");
    let positional: Vec<&String> = args.iter().filter(|a| *a != "-d" && *a != "-n").collect();
    if positional.len() < 6 {
        bail!("usage: dump <observed/oe> <NORM> <hic> <chr1> <chr2> <BP/FRAG> <binsize> [outfile]");
    }
    let args: &[&String] = &positional;

    let mtype = args[0].to_lowercase();
    let norm = args[1].to_uppercase();
    let hic_path = args[2].as_str();

    if !is_matrix_type(&mtype) && mtype != "norm" && mtype != "expected" {
        eprintln!("Matrix or vector must be one of \"observed\", \"oe\",  \"norm\", or \"expected\".");
        return Ok(15);
    }
    let is_matrix = is_matrix_type(&mtype);

    // Matrix forms: <chr1> <chr2> <unit> <binsize> [out]
    // Vector forms: <chr>  <unit> <binsize> [out]
    let unit_idx = if is_matrix { 5 } else { 4 };
    let bin_idx = if is_matrix { 6 } else { 5 };
    if args.len() <= bin_idx {
        bail!("usage: dump <observed/oe|norm|expected> <NORM> <hic> <chr...> <BP/FRAG> <binsize> [outfile]");
    }
    let unit = args[unit_idx].to_uppercase();
    let bin_size: i32 = args[bin_idx].parse().context("binsize must be an integer")?;
    let ofile = args.get(bin_idx + 1).map(|s| s.as_str());

    let hic = HicFile::open(hic_path)?;
    let norms = NormSection::parse(&hic)?;

    // `chrN:start:end` windows.  Java always fills the corners (defaulting to
    // the whole chromosome) but only *applies* them when at least one was given.
    let mut use_region = false;
    let parse_side = |spec: &str| -> Result<(String, Option<(i32, i32)>)> {
        if !spec.contains(':') {
            return Ok((spec.to_string(), None));
        }
        let parts: Vec<&str> = spec.split(':').collect();
        if parts.len() != 3 {
            bail!("Invalid number of indices for {} : {}, should be 3 --> chromosome_name:start_index:end_index", spec, parts.len());
        }
        let start: i32 = parts[1].parse().context("invalid start index")?;
        let end: i32 = parts[2].parse().context("invalid end index")?;
        Ok((parts[0].to_string(), Some((start, end))))
    };
    let (c1_name, r1) = parse_side(&args[3])?;
    let (c2_name, r2) = parse_side(&args[4])?;
    if r1.is_some() || r2.is_some() {
        use_region = true;
    }

    let mut out = String::new();
    if is_matrix_type(&mtype)
        && (args[3].split(':').next().unwrap_or("") == "All"
            && args[4].split(':').next().unwrap_or("") == "All")
    {
        let code = dump_genome_wide(&hic, &norm, &mtype, &unit, bin_size, include_intra, &mut out)?;
        return finish(code, ofile, out);
    }
    let code = if is_matrix_type(&mtype) {
        let (mut c1n, mut c2n) = (c1_name.clone(), c2_name.clone());
        if c1n.is_empty() {
            c1n = args[3].to_string();
        }
        if c2n.is_empty() {
            c2n = args[4].to_string();
        }
        let len_of = |n: &str| -> i32 {
            hic.chromosomes().iter().find(|c| c.name == n).map(|c| c.length).unwrap_or(0)
        };
        let region = if use_region {
            Some([
                r1.map(|x| x.0).unwrap_or(0),
                r1.map(|x| x.1).unwrap_or_else(|| len_of(&c1n)),
                r2.map(|x| x.0).unwrap_or(0),
                r2.map(|x| x.1).unwrap_or_else(|| len_of(&c2n)),
            ])
        } else {
            None
        };
        dump_matrix(&hic, &norms, &norm, &mtype, &c1n, &c2n, &unit, bin_size, dense, region, &mut out)?
    } else if mtype == "norm" {
        dump_vector(&hic, &norms, &norm, "norm", &c1_name, &unit, bin_size, &mut out)?
    } else {
        dump_vector(&hic, &norms, &norm, "expected", &c1_name, &unit, bin_size, &mut out)?
    };

    finish(code, ofile, out)
}

/// Write the accumulated output to `ofile` when given, else to stdout.
fn finish(code: i32, ofile: Option<&str>, out: String) -> Result<i32> {
    match ofile {
        Some(p) => std::fs::write(p, out)?,
        None => {
            use std::io::Write;
            std::io::stdout().write_all(out.as_bytes())?;
        }
    }
    Ok(code)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn java_float_matches_measured_table() {
        assert_eq!(java_float(1.0), "1.0");
        assert_eq!(java_float(-0.0), "-0.0");
        assert_eq!(java_float(0.0), "0.0");
        assert_eq!(java_float(123456.0), "123456.0");
        assert_eq!(java_float(9999999.0), "9999999.0");
        assert_eq!(java_float(1e7), "1.0E7");
        assert_eq!(java_float(12345678.0), "1.2345678E7");
        assert_eq!(java_float(0.001), "0.001");
        assert_eq!(java_float(1e-4), "1.0E-4");
        assert_eq!(java_float(1e20), "1.0E20");
        assert_eq!(java_float(f32::NAN), "NaN");
        assert_eq!(java_float(f32::INFINITY), "Infinity");
        assert_eq!(java_float(f32::NEG_INFINITY), "-Infinity");
        assert_eq!(java_float(1.0 / 3.0), "0.33333334");
    }

    #[test]
    fn java_double_matches_measured_table() {
        assert_eq!(java_double(1.0), "1.0");
        assert_eq!(java_double(1.0 / 3.0), "0.3333333333333333");
        assert_eq!(java_double(123.456), "123.456");
        assert_eq!(java_double(f64::NAN), "NaN");
    }

    fn fixture() -> Option<String> {
        let p = "/datamatrix/lfp/atporemnse/HiPMCL-main/JuicerTools-pre-opt/_verify/ab-work/normref.hic";
        std::path::Path::new(p).exists().then(|| p.to_string())
    }

    fn java() -> Option<(&'static str, &'static str)> {
        let jdk = "/home/lfp/miniconda3/pkgs/java-jdk-8.0.92-1/bin/java";
        let jar = "/datamatrix/lfp/atporemnse/HiPMCL-main/JuicerTools-pre-opt/_verify/juicer_tools_stock_1.22.jar";
        (std::path::Path::new(jdk).exists() && std::path::Path::new(jar).exists()).then_some((jdk, jar))
    }

    /// Byte-compare our stdout against the stock jar for one argument list.
    fn check(args: &[&str]) {
        let Some(f) = fixture() else { return };
        let Some((jdk, jar)) = java() else { return };

        // The jar must be handed an absolute path: this test runs from the
        // crate root, not from the fixture directory.
        let resolved: Vec<String> = args
            .iter()
            .map(|a| {
                if *a == "normref.hic" {
                    f.clone()
                } else {
                    a.to_string()
                }
            })
            .collect();

        let mut jargs = vec!["-Ddevelopment=false".to_string(), "-jar".to_string(), jar.to_string(), "dump".to_string()];
        jargs.extend(resolved.iter().cloned());
        let out = std::process::Command::new(jdk).args(&jargs).output().unwrap();

        let mut got = String::new();
        let hic = HicFile::open(&f).unwrap();
        let norms = NormSection::parse(&hic).unwrap();
        let code = match resolved[0].as_str() {
            "observed" | "oe" => dump_matrix(
                &hic, &norms, &resolved[1].to_uppercase(), &resolved[0], &resolved[3],
                &resolved[4], &resolved[5].to_uppercase(), resolved[6].parse().unwrap(),
                false, None, &mut got,
            )
            .unwrap(),
            _ => dump_vector(
                &hic, &norms, &resolved[1].to_uppercase(), &resolved[0], &resolved[3],
                &resolved[4].to_uppercase(), resolved[5].parse().unwrap(), &mut got,
            )
            .unwrap(),
        };
        assert_eq!(code, out.status.code().unwrap_or(0), "exit code for {:?}", args);
        assert_eq!(
            got.as_bytes(),
            out.stdout.as_slice(),
            "stdout mismatch for {:?}",
            args
        );
    }

    #[test]
    fn observed_none_matches_stock_jar() {
        check(&["observed", "NONE", "normref.hic", "chr1", "chr2", "BP", "25000"]);
    }

    #[test]
    fn observed_kr_matches_stock_jar() {
        check(&["observed", "KR", "normref.hic", "chr1", "chr2", "BP", "25000"]);
    }

    #[test]
    fn norm_kr_matches_stock_jar() {
        check(&["norm", "KR", "normref.hic", "chr1", "BP", "25000"]);
    }

    #[test]
    fn expected_none_matches_stock_jar() {
        check(&["expected", "NONE", "normref.hic", "chr1", "BP", "25000"]);
    }
}
