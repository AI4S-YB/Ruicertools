//! Contact-matrix accumulation and `.hic` v8 block serialisation.
//!
//! Mirrors `MatrixPP`, `MatrixZoomDataPP`, `BlockPP` and `ContactCount`.

use std::collections::{HashMap, HashSet};

use crate::chrom::{Chromosome, ChromosomeHandler};
use crate::ev::ExpectedValues;
use crate::io::{float_to_short, BufferedByteWriter, HicFileWriter};

pub const BLOCK_SIZE: i32 = 1000;

/// `java.awt.Point` key; value equality on `(x, y)`.
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Point {
    pub x: i32,
    pub y: i32,
}

/// `ContactCount`: the accumulator is **f32**, one rounding per increment.
#[derive(Clone)]
pub struct ContactCount {
    pub value: f32,
}

impl ContactCount {
    #[inline]
    pub fn new(value: f32) -> Self {
        Self { value }
    }
    #[inline]
    pub fn increment_count(&mut self, increment: f32) {
        self.value += increment;
    }
    #[inline]
    pub fn get_counts(&self) -> f32 {
        self.value
    }
}

/// `BlockPP` — sparse cells of one block.
pub struct BlockPP {
    pub number: i32,
    pub records: HashMap<Point, ContactCount>,
}

impl BlockPP {
    pub fn new(number: i32) -> Self {
        Self {
            number,
            records: HashMap::new(),
        }
    }

    #[inline]
    pub fn increment_count(&mut self, col: i32, row: i32, score: f32) {
        let p = Point { x: col, y: row };
        match self.records.get_mut(&p) {
            Some(rec) => rec.increment_count(score),
            None => {
                self.records.insert(p, ContactCount::new(score));
            }
        }
    }

    /// `BlockPP.merge`.  The Java version aliases the source `ContactCount` on a
    /// miss; the source block is always discarded immediately afterwards, so a
    /// clone is equivalent.
    pub fn merge(&mut self, other: &BlockPP) {
        for (p, ov) in other.records.iter() {
            match self.records.get_mut(p) {
                Some(v) => v.increment_count(ov.get_counts()),
                None => {
                    self.records.insert(*p, ov.clone());
                }
            }
        }
    }
}

/// `IndexEntry`.
#[derive(Clone, Copy, Debug)]
pub struct IndexEntry {
    pub id: i32,
    pub position: u64,
    pub size: i32,
}

/// `MatrixZoomDataPP` — one resolution level of one chromosome pair.
pub struct MatrixZoomDataPP {
    pub is_frag: bool,
    pub block_numbers: HashSet<i32>,
    pub chr1: Chromosome,
    pub chr2: Chromosome,
    pub zoom: i32,
    pub bin_size: i32,
    pub block_bin_count: i32,
    pub block_column_count: i32,
    pub blocks: HashMap<i32, BlockPP>,
    pub count_threshold: i32,
    pub block_index_position: u64,
    pub sum: f64,
    pub cell_count: f64,
    pub percent5: f64,
    pub percent95: f64,
    /// `"BP_" | "FRAG_"` + binSize, the key of this zoom's EV vector.
    ev_key: String,
}

impl MatrixZoomDataPP {
    pub fn new(
        chr1: Chromosome,
        chr2: Chromosome,
        bin_size: i32,
        block_column_count: i32,
        zoom: i32,
        is_frag: bool,
        fragment_counts: Option<&HashMap<String, i64>>,
        count_threshold: i32,
    ) -> Self {
        // Chromosome longChr = chr1.getLength() > chr2.getLength() ? chr1 : chr2
        let long_chr = if chr1.length > chr2.length { &chr1 } else { &chr2 };
        let len: i64 = if is_frag {
            *fragment_counts
                .and_then(|fc| fc.get(&long_chr.name))
                .unwrap_or(&0)
        } else {
            long_chr.length as i64
        };
        let n_bins_x = len / bin_size as i64 + 1;
        let block_bin_count = n_bins_x / block_column_count as i64 + 1;
        let ev_key = format!("{}{}", if is_frag { "FRAG_" } else { "BP_" }, bin_size);
        Self {
            is_frag,
            block_numbers: HashSet::new(),
            chr1,
            chr2,
            zoom,
            bin_size,
            block_bin_count: block_bin_count as i32,
            block_column_count,
            blocks: HashMap::new(),
            count_threshold,
            block_index_position: 0,
            sum: 0.0,
            cell_count: 0.0,
            percent5: 0.0,
            percent95: 0.0,
            ev_key,
        }
    }

    #[inline]
    pub fn get_unit(&self) -> &'static str {
        if self.is_frag {
            "FRAG"
        } else {
            "BP"
        }
    }

    /// Verbatim `MatrixZoomDataPP.incrementCount`.
    ///
    /// EV accumulation reproduces **upstream**: one `addDistance` per input pair
    /// with weight `score`, inside `if (chr1.equals(chr2))`.  For MEDIUM input
    /// (score always 1.0) this is byte-identical to the per-cell variant.
    #[inline]
    pub fn increment_count(
        &mut self,
        pos1: i32,
        pos2: i32,
        score: f32,
        ev_map: &mut ExpectedValues,
    ) {
        self.sum += score as f64;
        if pos1 < 0 || pos2 < 0 {
            return;
        }
        let mut x_bin = pos1 / self.bin_size;
        let mut y_bin = pos2 / self.bin_size;

        if self.chr1.index == self.chr2.index {
            let b1 = x_bin.min(y_bin);
            let b2 = x_bin.max(y_bin);
            x_bin = b1;
            y_bin = b2;
            if b1 != b2 {
                self.sum += score as f64;
            }
            if let Some(ev) = ev_map.get_mut(&self.ev_key) {
                ev.add_distance(self.chr1.index, x_bin, y_bin, score);
            }
        }

        let block_col = x_bin / self.block_bin_count;
        let block_row = y_bin / self.block_bin_count;
        let block_number = self.block_column_count * block_row + block_col;

        match self.blocks.get_mut(&block_number) {
            Some(b) => b.increment_count(x_bin, y_bin, score),
            None => {
                let mut b = BlockPP::new(block_number);
                b.increment_count(x_bin, y_bin, score);
                self.blocks.insert(block_number, b);
            }
        }
    }

    /// `parsingComplete`: block numbers still in memory become `block_numbers`.
    /// We never spill to temp files, so every block created is counted — which
    /// is exactly what the Java spill path converges to as well.
    pub fn parsing_complete(&mut self) {
        for n in self.blocks.keys() {
            self.block_numbers.insert(*n);
        }
    }

    /// `mergeAndWriteBlocks`.  Writes the compressed block payloads and returns
    /// the (unpatched) index entries.
    ///
    /// Blocks are emitted in ascending block-number order, merging all queues
    /// that hold the same number; because everything is in memory here, this is
    /// simply a sorted traversal of `blocks`.
    pub fn merge_and_write_blocks(
        &mut self,
        out: &mut HicFileWriter,
    ) -> std::io::Result<Vec<IndexEntry>> {
        let mut nums: Vec<i32> = self.blocks.keys().copied().collect();
        nums.sort_unstable();

        let mut index_entries = Vec::with_capacity(nums.len());
        for num in nums {
            // Take ownership so the block memory can be released as we go and
            // `self` stays available for the `&mut self` write.
            let block = self.blocks.remove(&num).unwrap();
            let position = out.written_count();
            self.write_block(&block, out)?;
            let size = (out.written_count() - position) as i32;
            index_entries.push(IndexEntry {
                id: num,
                position,
                size,
            });
        }
        Ok(index_entries)
    }

    /// Verbatim `writeBlock`.  The block payload is serialised into a
    /// `BufferedByteWriter`, zlib-compressed at level 6, then appended.
    pub fn write_block(&mut self, block: &BlockPP, out: &mut HicFileWriter) -> std::io::Result<()> {
        let records = &block.records;

        let n_records: i32 = if self.count_threshold > 0 {
            records
                .values()
                .filter(|r| r.get_counts() >= self.count_threshold as f32)
                .count() as i32
        } else {
            records.len() as i32
        };

        let mut buffer = BufferedByteWriter::with_capacity((n_records as usize) * 12);
        buffer.put_int(n_records);
        self.cell_count += n_records as f64;

        // Extents over ALL records
        let mut bin_x_offset = i32::MAX;
        let mut bin_y_offset = i32::MAX;
        let mut bin_x_max = 0;
        let mut bin_y_max = 0;
        for p in records.keys() {
            bin_x_offset = bin_x_offset.min(p.x);
            bin_y_offset = bin_y_offset.min(p.y);
            bin_x_max = bin_x_max.max(p.x);
            bin_y_max = bin_y_max.max(p.y);
        }
        let _ = bin_y_max;

        buffer.put_int(bin_x_offset);
        buffer.put_int(bin_y_offset);

        // Sort keys in row-major order: by y, then x.
        let mut keys: Vec<Point> = records.keys().copied().collect();
        keys.sort_unstable_by(|a, b| {
            if a.y != b.y {
                a.y.cmp(&b.y)
            } else {
                a.x.cmp(&b.x)
            }
        });
        let last_point = *keys.last().unwrap();
        let w = (bin_x_max - bin_x_offset + 1) as i16;

        let mut is_integer = true;
        let mut max_counts: f32 = 0.0;

        // rows: py -> ordered list of (px, counts)
        let mut rows: Vec<(i32, Vec<(i32, f32)>)> = Vec::new();
        let mut row_index: HashMap<i32, usize> = HashMap::new();
        for point in keys.iter() {
            let counts = records[point].get_counts();
            if counts >= self.count_threshold as f32 {
                is_integer = is_integer && (counts.floor() == counts);
                max_counts = max_counts.max(counts);
                let px = point.x - bin_x_offset;
                let py = point.y - bin_y_offset;
                match row_index.get(&py) {
                    Some(&i) => rows[i].1.push((px, counts)),
                    None => {
                        row_index.insert(py, rows.len());
                        rows.push((py, vec![(px, counts)]));
                    }
                }
            }
        }

        let use_short = is_integer && (max_counts < i16::MAX as f32);
        let value_size: i32 = if use_short { 2 } else { 4 };

        let mut lor_size: i32 = 0;
        let n_dense_pts =
            (last_point.y - bin_y_offset) as i32 * w as i32 + (last_point.x - bin_x_offset) + 1;
        let dense_size = n_dense_pts * value_size;
        for (_, row) in rows.iter() {
            lor_size += 4 + row.len() as i32 * value_size;
        }

        buffer.put_u8(if use_short { 0 } else { 1 });

        if lor_size < dense_size {
            buffer.put_u8(1); // list of rows
            buffer.put_short(rows.len() as i16);
            for (py, row) in rows.iter() {
                buffer.put_short(*py as i16);
                buffer.put_short(row.len() as i16);
                for (px, counts) in row.iter() {
                    buffer.put_short(*px as i16);
                    if use_short {
                        buffer.put_short(float_to_short(*counts));
                    } else {
                        buffer.put_float(*counts);
                    }
                    self.sum += *counts as f64;
                }
            }
        } else {
            buffer.put_u8(2); // dense
            buffer.put_int(n_dense_pts);
            buffer.put_short(w);
            let mut last_idx = 0i32;
            for p in keys.iter() {
                let idx = (p.y - bin_y_offset) as i32 * w as i32 + (p.x - bin_x_offset);
                for _ in last_idx..idx {
                    if use_short {
                        buffer.put_short(i16::MIN);
                    } else {
                        buffer.put_float(f32::NAN);
                    }
                }
                let counts = records[p].get_counts();
                if use_short {
                    buffer.put_short(float_to_short(counts));
                } else {
                    buffer.put_float(counts);
                }
                last_idx = idx + 1;
                self.sum += counts as f64;
            }
        }

        let compressed = zlib_compress(buffer.get_bytes())?;
        out.write_slice(&compressed)
    }
}

/// zlib level 6 (`new Deflater()` + `DEFAULT_COMPRESSION`), byte-identical to
/// Java's `Deflater` (verified against real `.hic` block payloads).
pub fn zlib_compress(data: &[u8]) -> std::io::Result<Vec<u8>> {
    use std::io::Write;
    let mut e = flate2::write::ZlibEncoder::new(Vec::with_capacity(data.len() / 2 + 64), flate2::Compression::new(6));
    e.write_all(data)?;
    e.finish()
}

/// `MatrixPP` — a chromosome pair, holding one zoom per resolution.
pub struct MatrixPP {
    pub chr1_idx: i32,
    pub chr2_idx: i32,
    pub zoom_data: Vec<MatrixZoomDataPP>,
}

impl MatrixPP {
    /// Per-pair constructor (BP resolutions only; fragments unsupported).
    pub fn new(
        chr1_idx: i32,
        chr2_idx: i32,
        handler: &ChromosomeHandler,
        bp_bin_sizes: &[i32],
        fragment_counts: Option<&HashMap<String, i64>>,
        count_threshold: i32,
    ) -> Self {
        let chrom1 = handler.get_chromosome_from_index(chr1_idx as usize).clone();
        let chrom2 = handler.get_chromosome_from_index(chr2_idx as usize).clone();
        let mut zoom_data = Vec::with_capacity(bp_bin_sizes.len());
        for (zoom, bin_size) in bp_bin_sizes.iter().copied().enumerate() {
            let len = chrom1.length.max(chrom2.length) as i64;
            let n_bins = len / bin_size as i64 + 1;
            let n_columns = get_num_columns_from_num_bins(n_bins);
            zoom_data.push(MatrixZoomDataPP::new(
                chrom1.clone(),
                chrom2.clone(),
                bin_size,
                n_columns,
                zoom as i32,
                false,
                fragment_counts,
                count_threshold,
            ));
        }
        Self {
            chr1_idx,
            chr2_idx,
            zoom_data,
        }
    }

    /// Whole-genome constructor: a single zoom level (`zoomData[0]`).
    pub fn new_whole_genome(
        bin_size: i32,
        block_column_count: i32,
        handler: &ChromosomeHandler,
        fragment_counts: Option<&HashMap<String, i64>>,
        count_threshold: i32,
    ) -> Self {
        let chrom = handler.get_chromosome_from_index(0).clone();
        Self {
            chr1_idx: 0,
            chr2_idx: 0,
            zoom_data: vec![MatrixZoomDataPP::new(
                chrom.clone(),
                chrom,
                bin_size,
                block_column_count,
                0,
                false,
                fragment_counts,
                count_threshold,
            )],
        }
    }

    pub fn get_key(&self) -> String {
        format!("{}_{}", self.chr1_idx, self.chr2_idx)
    }

    pub fn increment_count(
        &mut self,
        pos1: i32,
        pos2: i32,
        frag1: i32,
        frag2: i32,
        score: f32,
        ev_map: &mut ExpectedValues,
    ) {
        for zd in self.zoom_data.iter_mut() {
            if zd.is_frag {
                zd.increment_count(frag1, frag2, score, ev_map);
            } else {
                zd.increment_count(pos1, pos2, score, ev_map);
            }
        }
    }

    pub fn parsing_complete(&mut self) {
        for zd in self.zoom_data.iter_mut() {
            zd.parsing_complete();
        }
    }
}

/// `getNumColumnsFromNumBins`.
pub fn get_num_columns_from_num_bins(n_bins: i64) -> i32 {
    let mut n_columns = n_bins / BLOCK_SIZE as i64 + 1;
    let limit = (i32::MAX as f64).sqrt() as i64; // 46340
    if n_columns > limit {
        n_columns = 46340 - 1;
    }
    n_columns as i32
}

/// `Preprocessor.getInitialGenomeWideMatrixPP` parameters.
pub fn whole_genome_params(handler: &ChromosomeHandler) -> (i32, i32) {
    let genome_length = handler.get_chromosome_from_index(0).length; // in kb
    let mut bin_size = genome_length / 500;
    if bin_size == 0 {
        bin_size = 1;
    }
    let n_bins_x = genome_length as i64 / bin_size as i64 + 1;
    let n_block_columns = n_bins_x / BLOCK_SIZE as i64 + 1;
    (bin_size, n_block_columns as i32)
}
