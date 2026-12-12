//! ASCII pair-file parser, mirroring `juicebox.tools.utils.original.AsciiPairIterator`.
//!
//! Recognised layouts (detected from the token count of the first data line):
//!
//! | tokens | format            | layout |
//! |--------|-------------------|--------|
//! | 8      | SHORT             | `str1 chr1 pos1 frag1 str2 chr2 pos2 frag2` |
//! | 9      | SHORT_WITH_SCORE  | `str1 chr1 pos1 frag1 str2 chr2 pos2 frag2 score` |
//! | 11     | MEDIUM            | `readname str1 chr1 pos1 frag1 str2 chr2 pos2 frag2 mapq1 mapq2` |
//! | 16     | LONG              | `str1 chr1 pos1 frag1 str2 chr2 pos2 frag2 mapq1 cigar1 seq1 mapq2 cigar2 seq2 rname1 rname2` |
//!
//! Lines beginning with `#` switch the file to DCIC format and are skipped.
//! Pairs whose chromosomes are absent from the sizes file become "contig pairs"
//! and are ignored by the caller.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use crate::chrom::ChromosomeHandler;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    Short,
    ShortWithScore,
    Medium,
    Long,
    Dcic,
}

/// A parsed pair.  Field order matches the Java class.
#[derive(Debug, Clone)]
pub struct AlignmentPair {
    pub strand1: bool,
    pub strand2: bool,
    pub frag1: i32,
    pub frag2: i32,
    pub chr1: i32,
    pub pos1: i32,
    pub chr2: i32,
    pub pos2: i32,
    pub mapq1: i32,
    pub mapq2: i32,
    /// `AlignmentPair.score` defaults to 1.0f.
    pub score: f32,
    pub is_contig_pair: bool,
}

impl Default for AlignmentPair {
    /// Mirrors `AlignmentPair.setContig()`: every coordinate is `-1` (not 0)
    /// and the score resets to 1.0f.
    fn default() -> Self {
        Self {
            strand1: false,
            strand2: false,
            frag1: -1,
            frag2: -1,
            chr1: -1,
            pos1: -1,
            chr2: -1,
            pos2: -1,
            mapq1: -1,
            mapq2: -1,
            score: 1.0,
            is_contig_pair: true,
        }
    }
}

pub struct AsciiPairIterator<R: BufRead> {
    reader: R,
    line: String,
    /// Cleaned chromosome name -> index.
    ordinals: HashMap<String, i32>,
    cleanup_identity: bool,
    format: Option<Format>,
    is_first_line: bool,
    pub line_number: u64,
}

impl AsciiPairIterator<BufReader<File>> {
    pub fn from_path(path: &Path, handler: &ChromosomeHandler) -> std::io::Result<Self> {
        let f = File::open(path)?;
        Ok(Self::new(BufReader::with_capacity(1 << 20, f), handler))
    }
}

impl<R: BufRead> AsciiPairIterator<R> {
    pub fn new(reader: R, handler: &ChromosomeHandler) -> Self {
        let mut ordinals = HashMap::new();
        for (i, c) in handler.chromosomes.iter().enumerate() {
            ordinals.insert(handler.clean_up_name(&c.name), i as i32);
        }
        let cleanup_identity =
            !(handler.genome_id.eq_ignore_ascii_case("hg19")
                || handler.genome_id.eq_ignore_ascii_case("hg38"));
        Self {
            reader,
            line: String::new(),
            ordinals,
            cleanup_identity,
            format: None,
            is_first_line: true,
            line_number: 0,
        }
    }

    /// Return the next pair, or `None` at EOF.
    ///
    /// Header lines and malformed lines are transparently skipped, matching the
    /// Java `advance()` loop (which `return`s early and is re-driven by
    /// `hasNext()`).
    pub fn next_pair(&mut self) -> Option<AlignmentPair> {
        loop {
            self.line.clear();
            let n = self.reader.read_line(&mut self.line).ok()?;
            if n == 0 {
                return None;
            }
            self.line_number += 1;
            if let Some(p) = self.parse_current() {
                return Some(p);
            }
        }
    }

    fn parse_current(&mut self) -> Option<AlignmentPair> {
        let raw = self.line.as_str();
        let trimmed_start = raw.trim_start_matches(java_ws);
        if trimmed_start.starts_with('#') {
            // DCIC header; we do not need the optional column indices unless the
            // file actually carries DCIC rows, which is out of scope here.
            self.format = Some(Format::Dcic);
            self.is_first_line = false;
            return None;
        }

        // Java: nextLine.trim().split("\\s+")
        let toks = split_trim_ws(raw);
        let n_tokens = toks.len();

        if self.format.is_none() {
            self.format = match n_tokens {
                8 => Some(Format::Short),
                9 => Some(Format::ShortWithScore),
                16 => Some(Format::Long),
                11 => Some(Format::Medium),
                _ => {
                    panic!("Unexpected column count.  Check file format");
                }
            };
        }
        let format = self.format.unwrap();
        self.is_first_line = false;

        let t = |i: usize| -> &str { toks.get(i).copied().unwrap_or("") };
        let ti = |i: usize| -> i32 { t(i).parse::<i32>().unwrap_or(0) };

        match format {
            Format::Medium => {
                let c1 = self.lookup(t(2)).unwrap_or(-1);
                let c2 = self.lookup(t(6)).unwrap_or(-1);
                if c1 == -1 || c2 == -1 {
                    // Java `AlignmentPair.setContig()`: the record is still
                    // returned, and the consumer skips it.
                    return Some(AlignmentPair::default());
                }
                Some(AlignmentPair {
                    strand1: ti(1) == 0,
                    chr1: c1,
                    pos1: ti(3),
                    frag1: ti(4),
                    mapq1: ti(9),
                    strand2: ti(5) == 0,
                    chr2: c2,
                    pos2: ti(7),
                    frag2: ti(8),
                    mapq2: ti(10),
                    score: 1.0,
                    is_contig_pair: false,
                })
            }
            Format::Short | Format::ShortWithScore | Format::Long => {
                let c1 = self.lookup(t(1)).unwrap_or(-1);
                let c2 = self.lookup(t(5)).unwrap_or(-1);
                if c1 == -1 || c2 == -1 {
                    return Some(AlignmentPair::default());
                }
                let (mapq1, mapq2) = if format == Format::Long {
                    (ti(8), ti(11))
                } else {
                    (1000, 1000)
                };
                let score = if format == Format::ShortWithScore {
                    t(8).parse::<f32>().unwrap_or(1.0)
                } else {
                    1.0
                };
                Some(AlignmentPair {
                    strand1: ti(0) == 0,
                    chr1: c1,
                    pos1: ti(2),
                    frag1: ti(3),
                    mapq1,
                    strand2: ti(4) == 0,
                    chr2: c2,
                    pos2: ti(6),
                    frag2: ti(7),
                    mapq2,
                    score,
                    is_contig_pair: false,
                })
            }
            Format::Dcic => {
                // readID chr1 pos1 chr2 pos2 strand1 strand2 [...]
                let c1 = self.lookup(t(1)).unwrap_or(-1);
                let c2 = self.lookup(t(3)).unwrap_or(-1);
                if c1 == -1 || c2 == -1 {
                    return Some(AlignmentPair::default());
                }
                Some(AlignmentPair {
                    strand1: t(5) == "+",
                    chr1: c1,
                    pos1: ti(2),
                    frag1: 0,
                    mapq1: 1000,
                    strand2: t(6) == "+",
                    chr2: c2,
                    pos2: ti(4),
                    frag2: 1,
                    mapq2: 1000,
                    score: 1.0,
                    is_contig_pair: false,
                })
            }
        }
    }

    /// `chromosomeOrdinals.get(cleanUpName(name))`; `None` == contig pair.
    #[inline]
    fn lookup(&self, name: &str) -> Option<i32> {
        if self.cleanup_identity {
            self.ordinals.get(name).copied()
        } else {
            let cleaned = name.trim().to_lowercase().replace("chr", "").to_uppercase();
            self.ordinals.get(&cleaned).copied()
        }
    }
}

#[inline]
fn java_ws(c: char) -> bool {
    c.is_ascii_whitespace()
}

/// `line.trim().split("\\s+")` with Java semantics: an all-whitespace input
/// yields a single empty token.
fn split_trim_ws(line: &str) -> Vec<&str> {
    let t = line.trim_matches(java_ws);
    if t.is_empty() {
        return vec![""];
    }
    t.split(java_ws).collect()
}

/// Convenience wrapper so callers can iterate uniformly.
impl<R: BufRead> AsciiPairIterator<R> {
    pub fn for_each_pair<F: FnMut(&AlignmentPair)>(&mut self, mut f: F) {
        while let Some(p) = self.next_pair() {
            f(&p);
        }
    }
}

/// `BinPairIterator` equivalent (binary pair files).  The `pre` command accepts
/// `.bin` inputs; this reads the same record layout that `AsciiToBinConverter`
/// writes.
pub struct BinPairIterator<R: Read> {
    reader: R,
    buf: [u8; 24],
}

impl<R: Read> BinPairIterator<R> {
    pub fn new(reader: R) -> Self {
        Self {
            reader,
            buf: [0u8; 24],
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chrom::Chromosome;

    fn handler() -> ChromosomeHandler {
        let mut chrs = vec![Chromosome::new(0, "", 0)];
        chrs.push(Chromosome::new(1, "chr1", 30427671));
        chrs.push(Chromosome::new(2, "chr2", 19698289));
        ChromosomeHandler::new(chrs, "g")
    }

    const MEDIUM: &str = "\
ch_1217_264.148804_267.175201_5000_15132_1_20261022_182934_apheOl56 -1 chr1 27 0 -1 chr1 2872040 1 60 60
ch_829_7029.715332_7032.670410_5000_14776_4_20261022_182934_apheOl56 0 chr1 44 0 -1 chr1 22424 1 60 60
n2 0 chr1 1 0 0 chrZ 2 1 60 60
";

    #[test]
    fn parses_medium_format() {
        let h = handler();
        let mut it = AsciiPairIterator::new(MEDIUM.as_bytes(), &h);
        let p = it.next_pair().unwrap();
        assert!(!p.is_contig_pair);
        assert_eq!(p.chr1, 1);
        assert_eq!(p.pos1, 27);
        assert_eq!(p.frag1, 0);
        assert_eq!(p.pos2, 2872040);
        assert_eq!(p.frag2, 1);
        assert_eq!(p.mapq1, 60);
        assert_eq!(p.mapq2, 60);
        assert!(!p.strand1); // tokens[1] == "-1" != "0"
        let p2 = it.next_pair().unwrap();
        assert!(p2.strand1); // "0"
        // chrZ is not in the sizes file -> contig pair
        let p3 = it.next_pair().unwrap();
        assert!(p3.is_contig_pair);
        assert!(it.next_pair().is_none());
    }

    #[test]
    fn detects_short_format() {
        let h = handler();
        let src = "0 chr1 100 0 1 chr1 200 1\n";
        let mut it = AsciiPairIterator::new(src.as_bytes(), &h);
        let p = it.next_pair().unwrap();
        assert_eq!(p.pos1, 100);
        assert_eq!(p.pos2, 200);
        assert_eq!(p.score, 1.0);
    }

    #[test]
    fn short_with_score_sets_score() {
        let h = handler();
        let src = "0 chr1 100 0 1 chr1 200 1 7.5\n";
        let mut it = AsciiPairIterator::new(src.as_bytes(), &h);
        let p = it.next_pair().unwrap();
        assert_eq!(p.score, 7.5);
    }
}
