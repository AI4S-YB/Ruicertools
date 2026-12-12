//! Standalone, reusable reader for `.hic` v8 files.
//!
//! This module is deliberately independent of the `pre` writer: it parses an
//! existing `.hic` back from disk.  It exists because `juicer_tools pre`
//! *without* `-n` re-reads the file it just wrote in order to compute the
//! normalization vectors, and because `dump` / `validate` need the same
//! functionality.
//!
//! Everything here mirrors the upstream Java exactly, because the normalization
//! pass is order-sensitive at the level of the last bit of a `double`:
//!
//! * `DatasetReaderV2` reads the header, then the master index at
//!   `masterIndexPosition`, and computes the position of the normalization
//!   section as `masterIndexPos + 4 + footerLength`.
//! * `DatasetReaderV2.getBlockNumbers` returns `new ArrayList<>(blockIndex.keySet())`
//!   where `blockIndex` is a `java.util.HashMap<>(nBlocks)`.  Java 8 `HashMap`
//!   iteration is *bucket order*, not insertion order, so [`java_hashmap_order`]
//!   reproduces it.  Getting this wrong silently changes the normalization
//!   results in the last few bits (and occasionally a lot more).
//! * `readBlock` decodes the two block encodings (list-of-rows / dense) and
//!   skips the identity elements (`Short.MIN_VALUE` for short blocks, `NaN` for
//!   float blocks).
//!
//! All multi-byte values are little-endian.

use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};

/// One chromosome as stored in the `.hic` header.
///
/// Index 0 is the whole-genome pseudo-chromosome (`"All"`).
#[derive(Debug, Clone)]
pub struct Chromosome {
    pub name: String,
    pub length: i32,
}

/// A decoded contact matrix cell.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ContactRecord {
    pub bin_x: i32,
    pub bin_y: i32,
    /// `float` in the file; widened to `f64` by the callers that compute.
    pub counts: f32,
}

/// One entry of the `.hic` master index: where a matrix record lives.
#[derive(Debug, Clone, Copy)]
pub struct IndexEntry {
    pub position: u64,
    pub size: i32,
}

/// One block of one zoom level, with its absolute file offset.
#[derive(Debug, Clone, Copy)]
pub struct BlockRef {
    pub number: i32,
    pub position: u64,
    pub size: i32,
}

/// One resolution level of one chromosome pair.
#[derive(Debug, Clone)]
pub struct ZoomData {
    pub chr1_idx: i32,
    pub chr2_idx: i32,
    /// `"BP"` or `"FRAG"`.
    pub unit: String,
    pub zoom: i32,
    pub bin_size: i32,
    pub block_bin_count: i32,
    pub block_column_count: i32,
    /// Blocks in **Java `HashMap` iteration order** (= the order
    /// `ContactRecordIterator` visits them in).
    pub blocks: Vec<BlockRef>,
    /// `HiCGridAxis.getBinCount()` == `correctedBinCount * blockColumnCount`.
    /// This is the length of a normalization vector, and it includes trailing
    /// padding bins that carry no data.
    pub bin_count: i32,
}

/// A parsed `.hic` file held entirely in memory (files are ~100 MB for the
/// datasets this crate targets, and every access below is random).
pub struct HicFile {
    data: Vec<u8>,
    path: PathBuf,
    version: i32,
    genome_id: String,
    attributes: Vec<(String, String)>,
    chromosomes: Vec<Chromosome>,
    bp_resolutions: Vec<i32>,
    frag_resolutions: Vec<i32>,
    master_index_position: u64,
    norm_vector_file_position: u64,
    master_index: Vec<(String, IndexEntry)>,
}

impl HicFile {
    /// Parse `path` into memory.
    pub fn open<P: AsRef<Path>>(path: P) -> Result<Self> {
        let path = path.as_ref().to_path_buf();
        let data = std::fs::read(&path)
            .with_context(|| format!("reading .hic file {}", path.display()))?;
        Self::from_bytes(data, path)
    }

    /// Parse a `.hic` image already in memory.
    pub fn from_bytes(data: Vec<u8>, path: PathBuf) -> Result<Self> {
        let mut c = Cur::new(&data, 0);
        if c.take(4)? != b"HIC\x00" {
            bail!("not a .hic file (bad magic)");
        }
        let version = c.i32()?;
        let master_index_position = c.i64()? as u64;
        let genome_id = c.string()?;

        let n_attributes = c.i32()?;
        let mut attributes = Vec::with_capacity(n_attributes.max(0) as usize);
        for _ in 0..n_attributes {
            let k = c.string()?;
            let v = c.string()?;
            attributes.push((k, v));
        }

        let n_chrs = c.i32()?;
        let mut chromosomes = Vec::with_capacity(n_chrs.max(0) as usize);
        for _ in 0..n_chrs {
            let name = c.string()?;
            let length = c.i32()?;
            chromosomes.push(Chromosome { name, length });
        }

        let n_bp = c.i32()?;
        let mut bp_resolutions = Vec::with_capacity(n_bp.max(0) as usize);
        for _ in 0..n_bp {
            bp_resolutions.push(c.i32()?);
        }
        let n_frag = c.i32()?;
        let mut frag_resolutions = Vec::with_capacity(n_frag.max(0) as usize);
        for _ in 0..n_frag {
            frag_resolutions.push(c.i32()?);
        }

        // Master index (the "v5 footer buffer"): written by Preprocessor.writeFooter.
        c.p = master_index_position as usize;
        let footer_length = c.i32()?;
        let n_entries = c.i32()?;
        let mut master_index = Vec::with_capacity(n_entries.max(0) as usize);
        for _ in 0..n_entries {
            let key = c.string()?;
            let position = c.i64()? as u64;
            let size = c.i32()?;
            master_index.push((key, IndexEntry { position, size }));
        }
        // DatasetReaderV2: normVectorFilePosition = masterIndexPos + nBytes + 4
        let norm_vector_file_position = master_index_position + 4 + footer_length as u64;

        Ok(Self {
            data,
            path,
            version,
            genome_id,
            attributes,
            chromosomes,
            bp_resolutions,
            frag_resolutions,
            master_index_position,
            norm_vector_file_position,
            master_index,
        })
    }

    // ---------------------------------------------------------------- accessors

    pub fn path(&self) -> &Path {
        &self.path
    }
    pub fn version(&self) -> i32 {
        self.version
    }
    pub fn genome_id(&self) -> &str {
        &self.genome_id
    }
    pub fn attributes(&self) -> &[(String, String)] {
        &self.attributes
    }
    /// `chromosomes[0]` is `"All"`.
    pub fn chromosomes(&self) -> &[Chromosome] {
        &self.chromosomes
    }
    pub fn bp_resolutions(&self) -> &[i32] {
        &self.bp_resolutions
    }
    pub fn frag_resolutions(&self) -> &[i32] {
        &self.frag_resolutions
    }
    /// Absolute file offset of the master index (`DatasetReaderV2.masterIndexPos`).
    pub fn master_index_position(&self) -> u64 {
        self.master_index_position
    }
    /// Absolute file offset where the normalization section starts
    /// (`DatasetReaderV2.getNormFilePosition()`).
    pub fn norm_vector_file_position(&self) -> u64 {
        self.norm_vector_file_position
    }
    /// The master index in file (write) order.
    pub fn master_index(&self) -> &[(String, IndexEntry)] {
        &self.master_index
    }
    /// Raw file image.
    pub fn data(&self) -> &[u8] {
        &self.data
    }

    /// Look up one matrix record.
    pub fn index_entry(&self, key: &str) -> Option<IndexEntry> {
        self.master_index
            .iter()
            .find(|(k, _)| k == key)
            .map(|(_, e)| *e)
    }

    /// All zoom levels of the matrix `chr1_idx`/`chr2_idx`, in file order.
    ///
    /// Returns `Ok(None)` when the file has no record for that pair.
    pub fn matrix_zooms(&self, chr1_idx: i32, chr2_idx: i32) -> Result<Option<Vec<ZoomData>>> {
        let key = format!("{}_{}", chr1_idx, chr2_idx);
        let Some(entry) = self.index_entry(&key) else {
            return Ok(None);
        };
        let mut c = Cur::new(&self.data, entry.position as usize);
        let c1 = c.i32()?;
        let c2 = c.i32()?;
        let n_res = c.i32()?;

        let len1 = self.chromosomes.get(chr1_idx.max(0) as usize).map(|x| x.length);
        let len2 = self.chromosomes.get(chr2_idx.max(0) as usize).map(|x| x.length);

        let mut out = Vec::with_capacity(n_res.max(0) as usize);
        for _ in 0..n_res {
            let unit = c.string()?;
            let zoom = c.i32()?;
            let _sum = c.f32()?;
            let _cell_count = c.f32()?;
            let _p5 = c.f32()?;
            let _p95 = c.f32()?;
            let bin_size = c.i32()?;
            let block_bin_count = c.i32()?;
            let block_column_count = c.i32()?;
            let n_blocks = c.i32()?;

            let mut unordered = Vec::with_capacity(n_blocks.max(0) as usize);
            let mut numbers = Vec::with_capacity(n_blocks.max(0) as usize);
            for _ in 0..n_blocks {
                let number = c.i32()?;
                let position = c.i64()? as u64;
                let size = c.i32()?;
                unordered.push(BlockRef {
                    number,
                    position,
                    size,
                });
                numbers.push(number);
            }

            // `HashMap<Integer, IndexEntry> blockIndex = new HashMap<>(nBlocks)`.
            let order = java_hashmap_order(&numbers, n_blocks.max(0) as usize);
            let by_number: HashMap<i32, BlockRef> =
                unordered.iter().map(|b| (b.number, *b)).collect();
            let blocks = order
                .into_iter()
                .map(|n| by_number[&n])
                .collect::<Vec<_>>();

            // MatrixZoomData constructor: for version < 8 the block bin count is
            // recomputed when chr1 is shorter than chr2.
            let mut corrected = block_bin_count;
            if self.version < 8 {
                if let (Some(l1), Some(l2)) = (len1, len2) {
                    if l1 < l2 {
                        let n_bins_x = (l1.max(l2) as i64) / bin_size as i64 + 1;
                        corrected = (n_bins_x / block_column_count.max(1) as i64 + 1) as i32;
                    }
                }
            }

            out.push(ZoomData {
                chr1_idx: c1,
                chr2_idx: c2,
                unit,
                zoom,
                bin_size,
                block_bin_count,
                block_column_count,
                blocks,
                bin_count: corrected.saturating_mul(block_column_count),
            });
        }
        Ok(Some(out))
    }

    /// Decode every contact record of the intra-chromosomal BP matrix
    /// `(chr_idx, chr_idx)` at `bin_size`.
    ///
    /// Returns `(blocks, bin_count)` where `blocks` is one `Vec` per block in
    /// the order the Java `ContactRecordIterator` visits them, and `bin_count`
    /// is `HiCGridAxis.getBinCount()` (the normalization-vector length, padding
    /// bins included).  `Ok(None)` means the file has no such matrix/zoom.
    pub fn contact_records(
        &self,
        chr_idx: i32,
        bin_size: i32,
    ) -> Result<Option<(Vec<Vec<ContactRecord>>, i32)>> {
        self.contact_records_for(chr_idx, chr_idx, "BP", bin_size)
    }

    /// As [`HicFile::contact_records`] but for an explicit chromosome pair and
    /// unit (`"BP"` or `"FRAG"`).
    pub fn contact_records_for(
        &self,
        chr1_idx: i32,
        chr2_idx: i32,
        unit: &str,
        bin_size: i32,
    ) -> Result<Option<(Vec<Vec<ContactRecord>>, i32)>> {
        let Some(zooms) = self.matrix_zooms(chr1_idx, chr2_idx)? else {
            return Ok(None);
        };
        let Some(zd) = zooms
            .iter()
            .find(|z| z.bin_size == bin_size && z.unit == unit)
        else {
            return Ok(None);
        };
        let mut blocks = Vec::with_capacity(zd.blocks.len());
        for b in &zd.blocks {
            blocks.push(self.read_block(b)?);
        }
        Ok(Some((blocks, zd.bin_count)))
    }

    /// Flat record list for one matrix (convenience; preserves block order).
    pub fn flat_contact_records(
        &self,
        chr_idx: i32,
        bin_size: i32,
    ) -> Result<Option<(Vec<ContactRecord>, i32)>> {
        Ok(self
            .contact_records(chr_idx, bin_size)?
            .map(|(blocks, n)| (blocks.into_iter().flatten().collect(), n)))
    }

    /// `DatasetReaderV2.readBlock`: zlib-decompress and decode one block.
    pub fn read_block(&self, block: &BlockRef) -> Result<Vec<ContactRecord>> {
        let start = block.position as usize;
        let end = start
            .checked_add(block.size.max(0) as usize)
            .context("block offset overflow")?;
        if end > self.data.len() {
            bail!("block at {} size {} extends past EOF", start, block.size);
        }
        let raw = zlib_decompress(&self.data[start..end])
            .with_context(|| format!("decompressing block {}", block.number))?;

        let mut c = Cur::new(&raw, 0);
        let n_records = c.i32()?;
        let mut records = Vec::with_capacity(n_records.max(0) as usize);

        if self.version < 7 {
            for _ in 0..n_records {
                let bin_x = c.i32()?;
                let bin_y = c.i32()?;
                let counts = c.f32()?;
                records.push(ContactRecord {
                    bin_x,
                    bin_y,
                    counts,
                });
            }
            return Ok(records);
        }

        let bin_x_offset = c.i32()?;
        let bin_y_offset = c.i32()?;
        let use_short = c.u8()? == 0;
        let block_type = c.u8()?;

        match block_type {
            1 => {
                // List-of-rows.
                let row_count = c.i16()?;
                for _ in 0..row_count {
                    let bin_y = bin_y_offset + c.i16()? as i32;
                    let col_count = c.i16()?;
                    for _ in 0..col_count {
                        let bin_x = bin_x_offset + c.i16()? as i32;
                        let counts = if use_short {
                            c.i16()? as f32
                        } else {
                            c.f32()?
                        };
                        records.push(ContactRecord {
                            bin_x,
                            bin_y,
                            counts,
                        });
                    }
                }
            }
            2 => {
                // Dense (row-major y then x), with an identity sentinel.
                let n_pts = c.i32()?;
                let w = c.i16()? as i32;
                if w <= 0 {
                    bail!("dense block {} with non-positive width", block.number);
                }
                for i in 0..n_pts {
                    let row = i / w;
                    let col = i - row * w;
                    let bin_x = bin_x_offset + col;
                    let bin_y = bin_y_offset + row;
                    if use_short {
                        let counts = c.i16()?;
                        if counts != i16::MIN {
                            records.push(ContactRecord {
                                bin_x,
                                bin_y,
                                counts: counts as f32,
                            });
                        }
                    } else {
                        let counts = c.f32()?;
                        if !counts.is_nan() {
                            records.push(ContactRecord {
                                bin_x,
                                bin_y,
                                counts,
                            });
                        }
                    }
                }
            }
            other => bail!("unknown block type {} in block {}", other, block.number),
        }

        Ok(records)
    }
}

/// Java 8 `HashMap` iteration order for `keys`, mirroring
/// `HashMap<>(initial_capacity)` filled by `put` in the given order.
///
/// `cap = tableSizeFor(max(1, initial_capacity))`, then
/// `while initial_capacity > (int)(cap * 0.75f) { cap *= 2 }`, then a *stable*
/// sort by `(k ^ (k >>> 16)) & (cap - 1)`.
///
/// This is the order `DatasetReaderV2.getBlockNumbers` yields and therefore the
/// order contact records are enumerated in.
pub fn java_hashmap_order(keys: &[i32], initial_capacity: usize) -> Vec<i32> {
    let mut cap: usize = if initial_capacity <= 1 {
        1
    } else {
        initial_capacity.next_power_of_two()
    };
    // Java: `while (size > threshold) resize()`, threshold = (int)(cap * 0.75f).
    while initial_capacity > (cap as f32 * 0.75f32) as usize {
        cap *= 2;
    }
    let mask = (cap - 1) as i32;
    let mut order: Vec<i32> = keys.to_vec();
    // `sort_by_key` is a stable sort, so insertion order is preserved inside a
    // bucket — exactly like HashMap's per-bucket linked list.
    order.sort_by_key(|&k| {
        let h = k ^ ((k as u32 >> 16) as i32);
        h & mask
    });
    order
}

/// `java.util.zip.Inflater` equivalent for `.hic` block payloads.
pub fn zlib_decompress(data: &[u8]) -> Result<Vec<u8>> {
    let mut d = flate2::read::ZlibDecoder::new(data);
    let mut out = Vec::new();
    d.read_to_end(&mut out)?;
    Ok(out)
}

/// A little-endian cursor over a byte slice.
struct Cur<'a> {
    d: &'a [u8],
    p: usize,
}

impl<'a> Cur<'a> {
    fn new(d: &'a [u8], p: usize) -> Self {
        Self { d, p }
    }
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        if self.p + n > self.d.len() {
            bail!("unexpected end of file at offset {}", self.p);
        }
        let s = &self.d[self.p..self.p + n];
        self.p += n;
        Ok(s)
    }
    fn u8(&mut self) -> Result<u8> {
        Ok(self.take(1)?[0])
    }
    fn i16(&mut self) -> Result<i16> {
        let b = self.take(2)?;
        Ok(i16::from_le_bytes([b[0], b[1]]))
    }
    fn i32(&mut self) -> Result<i32> {
        let b = self.take(4)?;
        Ok(i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }
    fn i64(&mut self) -> Result<i64> {
        let b = self.take(8)?;
        Ok(i64::from_le_bytes([
            b[0], b[1], b[2], b[3], b[4], b[5], b[6], b[7],
        ]))
    }
    fn f32(&mut self) -> Result<f32> {
        Ok(f32::from_bits(self.i32()? as u32))
    }
    /// `LittleEndianInputStream.readString`: bytes until NUL, each widened as a
    /// `char` (i.e. Latin-1).
    fn string(&mut self) -> Result<String> {
        let start = self.p;
        while self.p < self.d.len() && self.d[self.p] != 0 {
            self.p += 1;
        }
        if self.p >= self.d.len() {
            bail!("unterminated string at offset {}", start);
        }
        let s: String = self.d[start..self.p].iter().map(|&b| b as char).collect();
        self.p += 1;
        Ok(s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hashmap_order_matches_java_examples() {
        // From the empirically verified spec: chr3/chr5 BP10000, nBlocks 6.
        let keys: Vec<i32> = vec![0, 3, 4, 6, 7, 8];
        assert_eq!(java_hashmap_order(&keys, 6), vec![0, 8, 3, 4, 6, 7]);
        // chr5 BP5000, nBlocks 21.
        let keys: Vec<i32> = vec![
            0, 6, 7, 12, 13, 14, 18, 19, 20, 21, 24, 25, 26, 27, 28, 30, 31, 32, 33, 34, 35,
        ];
        assert_eq!(
            java_hashmap_order(&keys, 21),
            vec![0, 32, 33, 34, 35, 6, 7, 12, 13, 14, 18, 19, 20, 21, 24, 25, 26, 27, 28, 30, 31]
        );
    }

    #[test]
    fn hashmap_order_is_ascending_when_lucky() {
        let keys: Vec<i32> = (0..40).collect();
        assert_eq!(java_hashmap_order(&keys, 40), keys);
    }
}
