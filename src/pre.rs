//! `juicer_tools pre` — byte-identical `.hic` v8 writer.
//!
//! Layout produced (all little-endian):
//!
//! ```text
//! "HIC\0" | i32 version | i64 footerPosition | genomeId\0
//! i32 nAttributes ; (key\0 value\0)*
//! i32 nChrs ; (name\0 i32 length)*
//! i32 nBpRes ; i32*  |  i32 nFragRes ; i32*
//! ---- Body: one record per chromosome pair, whole-genome "0_0" FIRST ----
//! i32 chr1Idx | i32 chr2Idx | i32 nResolutions
//! per resolution: unit\0 i32 zoom f32 sum f32 cellCount f32 p5 f32 p95
//!                 i32 binSize i32 blockBinCount i32 blockColumnCount i32 nBlocks
//!                 nBlocks * (i32 blockNumber | i64 position | i32 size)   [patched]
//! then the zlib-compressed block payloads for that resolution
//! ---- Footer at footerPosition ----
//! i32 footerLength ; i32 nMatrices ; (key\0 i64 pos i32 size)* ;
//! i32 nEV ; (unit\0 i32 gridSize i32 n f64[n] i32 nScale (i32 chr f64 factor)*)*
//! ---- optionally appended by the normalization pass ----
//! ```

use std::collections::HashSet;
use std::io::Write;
use std::path::{Path, PathBuf};

use crate::chrom::ChromosomeHandler;
use crate::ev::{ExpectedValueCalculation, ExpectedValues};
use crate::io::{BufferedByteWriter, HicFileWriter};
use crate::matrix::{whole_genome_params, IndexEntry, MatrixPP};
use crate::pairs::{AlignmentPair, AsciiPairIterator};

pub const VERSION: i32 = 8;
pub const VERSION_NUM: &str = "1.22.01";
pub const SOFTWARE: &str = "software";
pub const HIC_FILE_SCALING: &str = "hicFileScalingFactor";
pub const STATISTICS: &str = "statistics";
pub const GRAPHS: &str = "graphs";
pub const NVI_INDEX: &str = "nviIndex";
pub const NVI_LENGTH: &str = "nviLength";

pub const DEFAULT_BP_BIN_SIZES: [i32; 10] =
    [2500000, 1000000, 500000, 250000, 100000, 50000, 25000, 10000, 5000, 1000];

/// Insertion-ordered map of EV vectors lives in `crate::ev::ExpectedValues`.

pub struct Preprocessor {
    pub handler: ChromosomeHandler,
    pub genome_id: String,
    pub bp_bin_sizes: Vec<i32>,
    pub count_threshold: i32,
    pub mapq_threshold: i32,
    pub diagonals_only: bool,
    pub hic_file_scaling_factor: f64,
    /// When `true`, run `NormalizationVectorUpdater.updateHicFile` after the
    /// footer has been written — i.e. `pre` *without* `-n`.
    ///
    /// Defaults to `false`, which reproduces the byte stream of the verified
    /// `pre -n` path exactly.
    pub do_normalize: bool,
    pub ev: ExpectedValues,
    /// `matrixPositions`, insertion-ordered.
    pub matrix_positions: Vec<(String, IndexEntry)>,
    pub out: Option<HicFileWriter>,
    pub master_index_position_position: u64,
    pub master_index_position: u64,
    pub norm_vector_index_position: u64,
    pub norm_vector_length_position: u64,
    /// Genomic offset (in kb) per chromosome index, for `getGenomicPosition`.
    genomic_offsets: Vec<i64>,
}

impl Preprocessor {
    pub fn new(handler: ChromosomeHandler, genome_id: String) -> Self {
        let bp_bin_sizes = DEFAULT_BP_BIN_SIZES.to_vec();
        let ev = Self::build_ev(&handler, &bp_bin_sizes);
        let genomic_offsets = Self::build_offsets(&handler);
        Self {
            handler,
            genome_id,
            bp_bin_sizes,
            count_threshold: 0,
            mapq_threshold: 0,
            diagonals_only: false,
            hic_file_scaling_factor: 1.0,
            do_normalize: false,
            ev,
            matrix_positions: Vec::new(),
            out: None,
            master_index_position_position: 0,
            master_index_position: 0,
            norm_vector_index_position: 0,
            norm_vector_length_position: 0,
            genomic_offsets,
        }
    }

    fn build_ev(handler: &ChromosomeHandler, bp_bin_sizes: &[i32]) -> ExpectedValues {
        let mut ev = ExpectedValues::default();
        for &b in bp_bin_sizes {
            ev.insert(
                &format!("BP_{}", b),
                ExpectedValueCalculation::new(handler, b, None),
            );
        }
        ev
    }

    fn build_offsets(handler: &ChromosomeHandler) -> Vec<i64> {
        let mut offsets = vec![0i64; handler.size()];
        let mut acc = 0i64;
        for i in 1..handler.size() {
            offsets[i] = acc;
            acc += handler.get_chromosome_from_index(i).length as i64;
        }
        offsets
    }

    /// `setResolutions`: each comma-separated token; a trailing `f` marks a
    /// fragment resolution.  Both lists are sorted ascending then reversed.
    pub fn set_resolutions(&mut self, specs: &[String]) {
        let mut bp: Vec<i32> = Vec::new();
        for s in specs {
            let s = s.trim();
            if s.is_empty() {
                continue;
            }
            if let Some(idx) = s.find('f') {
                // fragment resolutions are not supported by this port
                let _ = idx;
                continue;
            }
            if let Ok(v) = s.parse::<i32>() {
                bp.push(v);
            } else {
                panic!(
                    "Resolution improperly formatted: {}. It must be a number such as 1000000",
                    s
                );
            }
        }
        if !bp.is_empty() {
            bp.sort_unstable();
            bp.reverse();
            self.bp_bin_sizes = bp;
            self.ev = Self::build_ev(&self.handler, &self.bp_bin_sizes);
        }
    }

    /// `getGenomicPosition` — cumulative chromosome length in kb + position.
    #[inline]
    fn get_genomic_position(&self, chr: i32, pos: i32) -> i32 {
        let len = if chr > 0 && (chr as usize) < self.genomic_offsets.len() {
            self.genomic_offsets[chr as usize]
        } else {
            0
        };
        ((len + pos as i64) / 1000) as i32
    }

    /// `shouldSkipContact` with the supported option subset.
    #[inline]
    fn should_skip_contact(&self, pair: &AlignmentPair) -> bool {
        if self.diagonals_only && pair.chr1 != pair.chr2 {
            return true;
        }
        let mapq = pair.mapq1.min(pair.mapq2);
        if mapq < self.mapq_threshold {
            return true;
        }
        false
    }

    /// Run `pre` end to end, writing `output`.
    pub fn preprocess(&mut self, input: &Path, output: &Path) -> anyhow::Result<()> {
        self.out = Some(HicFileWriter::create(output)?);
        self.write_header()?;
        self.write_body(input)?;
        self.write_footer()?;
        let mut out = self.out.take().unwrap();
        // updateMasterIndex
        let buf = self.master_index_position.to_le_bytes();
        out.patch_at(self.master_index_position_position, &buf)?;
        out.finish()?;
        // `if (!noNorm) NormalizationVectorUpdater.updateHicFile(...)`
        if self.do_normalize {
            crate::norm::add_normalization_vectors(output)?;
        }
        Ok(())
    }

    fn write_header(&mut self) -> anyhow::Result<()> {
        let out = self.out.as_mut().unwrap();
        out.write_slice(b"HIC")?;
        out.write_u8(0)?;
        out.write_int(VERSION)?;
        self.master_index_position_position = out.written_count();
        out.write_long(0)?;

        out.write_string(&self.genome_id)?;

        // hicFileScaling is always non-null: `new StringBuilder().append(factor)`
        let n_attributes = 4; // software + hicFileScalingFactor + nviIndex + nviLength
        out.write_int(n_attributes)?;
        out.write_string(SOFTWARE)?;
        out.write_string(&format!("Juicer Tools Version {}", VERSION_NUM))?;
        out.write_string(HIC_FILE_SCALING)?;
        out.write_string(&java_double_to_string(self.hic_file_scaling_factor))?;

        out.write_string(NVI_INDEX)?;
        self.norm_vector_index_position = out.written_count();
        out.write_string("0000000000000000")?;
        out.write_string(NVI_LENGTH)?;
        self.norm_vector_length_position = out.written_count();
        out.write_string("0000000000000000")?;

        out.write_int(self.handler.size() as i32)?;
        for c in self.handler.chromosomes.iter() {
            out.write_string(&c.name)?;
            out.write_int(c.length)?;
        }
        out.write_int(self.bp_bin_sizes.len() as i32)?;
        for &b in self.bp_bin_sizes.iter() {
            out.write_int(b)?;
        }
        out.write_int(0)?; // nFragRes
        Ok(())
    }

    /// `computeWholeGenomeMatrix` — first pass over the input.
    fn compute_whole_genome_matrix(&mut self, input: &Path) -> anyhow::Result<MatrixPP> {
        let (bin_size, n_block_columns) = whole_genome_params(&self.handler);
        let mut matrix = MatrixPP::new_whole_genome(
            bin_size,
            n_block_columns,
            &self.handler,
            None,
            self.count_threshold,
        );

        let mut it = AsciiPairIterator::from_path(input, &self.handler)?;
        while let Some(pair) = it.next_pair() {
            if pair.is_contig_pair {
                continue;
            }
            if self.should_skip_contact(&pair) {
                continue;
            }
            let pos1 = self.get_genomic_position(pair.chr1, pair.pos1);
            let pos2 = self.get_genomic_position(pair.chr2, pair.pos2);
            matrix.increment_count(pos1, pos2, pos1, pos2, pair.score, &mut self.ev);
        }
        matrix.parsing_complete();
        Ok(matrix)
    }

    fn write_body(&mut self, input: &Path) -> anyhow::Result<()> {
        let mut whole = self.compute_whole_genome_matrix(input)?;
        self.write_matrix(&mut whole)?;

        let mut it = AsciiPairIterator::from_path(input, &self.handler)?;
        let mut written: HashSet<String> = HashSet::new();

        let mut current_chr1 = -1i32;
        let mut current_chr2 = -1i32;
        let mut current_key = String::new();
        let mut current: Option<MatrixPP> = None;

        while let Some(pair) = it.next_pair() {
            if pair.is_contig_pair {
                continue;
            }
            if self.should_skip_contact(&pair) {
                continue;
            }
            // Flip so chr1 <= chr2
            let (chr1, chr2, bp1, bp2, frag1, frag2) = if pair.chr1 < pair.chr2 {
                (pair.chr1, pair.chr2, pair.pos1, pair.pos2, pair.frag1, pair.frag2)
            } else {
                (pair.chr2, pair.chr1, pair.pos2, pair.pos1, pair.frag2, pair.frag1)
            };

            if current_chr1 != chr1 || current_chr2 != chr2 {
                if let Some(mut m) = current.take() {
                    m.parsing_complete();
                    self.write_matrix(&mut m)?;
                    written.insert(current_key.clone());
                }
                current_chr1 = chr1;
                current_chr2 = chr2;
                current_key = format!("{}_{}", chr1, chr2);
                if written.contains(&current_key) {
                    anyhow::bail!(
                        "Error: the chromosome combination {} appears in multiple blocks",
                        current_key
                    );
                }
                current = Some(MatrixPP::new(
                    chr1,
                    chr2,
                    &self.handler,
                    &self.bp_bin_sizes,
                    None,
                    self.count_threshold,
                ));
            }

            current.as_mut().unwrap().increment_count(
                bp1, bp2, frag1, frag2, pair.score, &mut self.ev,
            );
        }

        if let Some(mut m) = current.take() {
            m.parsing_complete();
            self.write_matrix(&mut m)?;
        }

        self.master_index_position = self.out.as_ref().unwrap().written_count();
        Ok(())
    }

    /// `writeMatrix` — header, then block payloads with back-patched indexes.
    fn write_matrix(&mut self, matrix: &mut MatrixPP) -> anyhow::Result<()> {
        let (position, size, block_index_positions) = {
            let out = self.out.as_mut().unwrap();
            let position = out.written_count();
            out.write_int(matrix.chr1_idx)?;
            out.write_int(matrix.chr2_idx)?;
            let n_res = matrix.zoom_data.len() as i32;
            out.write_int(n_res)?;

            let mut positions = Vec::with_capacity(matrix.zoom_data.len());
            for zd in matrix.zoom_data.iter_mut() {
                write_zoom_header(zd, out)?;
                positions.push(zd.block_index_position);
            }
            let size = (out.written_count() - position) as i32;
            (position, size, positions)
        };

        self.matrix_positions
            .push((matrix.get_key(), IndexEntry { id: 0, position, size }));

        for (i, zd) in matrix.zoom_data.iter_mut().enumerate() {
            let entries = {
                let out = self.out.as_mut().unwrap();
                zd.merge_and_write_blocks(out)?
            };
            self.patch_block_index(&entries, block_index_positions[i])?;
        }
        print!(".");
        std::io::stdout().flush().ok();
        Ok(())
    }

    /// `updateIndexPositions`.
    fn patch_block_index(&mut self, entries: &[IndexEntry], at: u64) -> anyhow::Result<()> {
        let mut buf = BufferedByteWriter::with_capacity(entries.len() * 16 + 16);
        for e in entries {
            buf.put_int(e.id);
            buf.put_long(e.position as i64);
            buf.put_int(e.size);
        }
        self.out.as_mut().unwrap().patch_at(at, buf.get_bytes())?;
        Ok(())
    }

    /// `writeFooter` — master index plus the expected-value section.
    fn write_footer(&mut self) -> anyhow::Result<()> {
        let mut buffer = BufferedByteWriter::with_capacity(1 << 20);
        buffer.put_int(self.matrix_positions.len() as i32);
        for (k, e) in self.matrix_positions.iter() {
            put_null_terminated(&mut buffer, k);
            buffer.put_long(e.position as i64);
            buffer.put_int(e.size);
        }

        // EV section
        buffer.put_int(self.ev.len() as i32);
        for ev in self.ev.order.iter_mut() {
            ev.compute_density();
            put_null_terminated(&mut buffer, if ev.is_frag { "FRAG" } else { "BP" });
            buffer.put_int(ev.get_grid_size());
            buffer.put_int(ev.density_avg.len() as i32);
            for v in ev.density_avg.iter() {
                buffer.put_double(canonical_double(*v));
            }
            buffer.put_int(ev.chr_scale_factors.len() as i32);
            for (k, v) in ev.chr_scale_factors.iter() {
                buffer.put_int(*k);
                buffer.put_double(canonical_double(*v));
            }
        }

        let bytes = buffer.get_bytes();
        let out = self.out.as_mut().unwrap();
        out.write_int(bytes.len() as i32)?;
        out.write_slice(bytes)?;
        Ok(())
    }
}

/// `Preprocessor.writeZoomHeader`.
///
/// Note `sum`/`cellCount`/`p5`/`p95` are snapshots taken *before* the blocks are
/// processed (`writeMatrix` writes all zoom headers first and only then calls
/// `mergeAndWriteBlocks`), so `cellCount` and both percentiles are always
/// written as 0.0 while `sum` already holds the parsing-time, mirror-doubled sum.
fn write_zoom_header(
    zd: &mut crate::matrix::MatrixZoomDataPP,
    out: &mut HicFileWriter,
) -> std::io::Result<()> {
    let number_of_blocks = zd.block_numbers.len() as i32;
    out.write_string(zd.get_unit())?;
    out.write_int(zd.zoom)?;
    out.write_float(zd.sum as f32)?;
    out.write_float(zd.cell_count as f32)?;
    out.write_float(zd.percent5 as f32)?;
    out.write_float(zd.percent95 as f32)?;
    out.write_int(zd.bin_size)?;
    out.write_int(zd.block_bin_count)?;
    out.write_int(zd.block_column_count)?;
    out.write_int(number_of_blocks)?;

    zd.block_index_position = out.written_count();
    for _ in 0..number_of_blocks {
        out.write_int(0)?;
        out.write_long(0)?;
        out.write_int(0)?;
    }
    Ok(())
}

/// `BufferedByteWriter.putNullTerminatedString` uses `String.getBytes()`
/// (platform default charset = UTF-8 here).
fn put_null_terminated(w: &mut BufferedByteWriter, s: &str) {
    w.put_slice(s.as_bytes());
    w.put_u8(0);
}

/// Java `Double.doubleToLongBits` canonicalises NaN.
#[inline]
fn canonical_double(d: f64) -> f64 {
    if d.is_nan() {
        f64::from_bits(0x7ff8_0000_0000_0000)
    } else {
        d
    }
}

/// Java `StringBuilder.append(double)` -> `Double.toString(double)`.
fn java_double_to_string(d: f64) -> String {
    if d.is_nan() {
        return "NaN".to_string();
    }
    if d.is_infinite() {
        return if d > 0.0 { "Infinity" } else { "-Infinity" }.to_string();
    }
    if d == d.trunc() && d.abs() < 1e7 {
        return format!("{:.1}", d);
    }
    format!("{}", d)
}

/// Convenience: build the resolution list from a `-r` style argument.
pub fn parse_resolution_arg(arg: &str) -> Vec<String> {
    arg.split(',').map(|s| s.to_string()).collect()
}

/// Path helper used by the CLI.
pub fn output_path(s: &str) -> PathBuf {
    PathBuf::from(s)
}
