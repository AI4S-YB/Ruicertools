//! Chromosome model, mirroring `juicebox.data.ChromosomeHandler` +
//! `juicebox.data.HiCFileTools.loadChromosomes`.

use std::collections::HashMap;
use std::path::Path;

/// One chromosome (`juicebox.data.Chromosome`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Chromosome {
    pub index: i32,
    pub name: String,
    pub length: i32,
}

impl Chromosome {
    pub fn new(index: i32, name: impl Into<String>, length: i32) -> Self {
        Self {
            index,
            name: name.into(),
            length,
        }
    }
}

/// Chromosome collection.
///
/// Index 0 is always the whole-genome pseudo-chromosome `"All"`, whose length is
/// the sum of all real chromosome lengths **divided by 1000** (i.e. stored in kb).
pub struct ChromosomeHandler {
    pub chromosomes: Vec<Chromosome>,
    pub genome_id: String,
    /// `cleanUpName(name) -> index`, where the map keys are the *cleaned* names.
    name_to_index: HashMap<String, usize>,
    /// `cleanUpName` is the identity function unless the genome is hg19/hg38.
    hg: bool,
}

pub const CHR_ALL: &str = "All";

impl ChromosomeHandler {
    /// Mirror `HiCFileTools.loadChromosomes(idOrFile)` for the file case:
    /// each line with exactly two whitespace-separated tokens becomes a
    /// chromosome, index 0 is the `All` pseudo-chromosome.
    ///
    /// `genome_id` is the raw argument string (recorded verbatim into the .hic
    /// header by the caller).
    pub fn from_sizes_file(path: &Path, genome_id: &str) -> std::io::Result<Self> {
        let text = std::fs::read_to_string(path)?;
        let mut chromosomes = vec![Chromosome::new(0, "", 0)]; // placeholder @0
        let mut idx = 1i32;
        for line in text.split('\n') {
            let line = line.strip_suffix('\r').unwrap_or(line);
            // Java: Pattern.compile("\\s+").split(line)
            let toks: Vec<&str> = split_ws_java(line);
            if toks.len() == 2 {
                let name = toks[0].to_string();
                let length: i32 = toks[1].parse().unwrap_or_else(|_| {
                    // Java would throw NumberFormatException, caught and printed
                    0
                });
                chromosomes.push(Chromosome::new(idx, name, length));
                idx += 1;
            } else {
                eprintln!("Skipping {}", line);
            }
        }
        Ok(Self::new(chromosomes, genome_id))
    }

    /// In-memory constructor mirroring
    /// `new ChromosomeHandler(chromosomes, genomeID, /*inferID=*/false)`.
    ///
    /// `chromosomes[0]` is a placeholder that is *replaced* by the `All`
    /// pseudo-chromosome.
    pub fn new(mut chromosomes: Vec<Chromosome>, genome_id: &str) -> Self {
        let genome_length: i64 = chromosomes
            .iter()
            .skip(1)
            .map(|c| c.length as i64)
            .sum();
        // chromosomes.set(0, new Chromosome(0, cleanUpName("All"), (int)(genomeLength/1000)))
        let all_len = (genome_length / 1000) as i32;
        if chromosomes.is_empty() {
            chromosomes.push(Chromosome::new(0, CHR_ALL, all_len));
        } else {
            chromosomes[0] = Chromosome::new(0, CHR_ALL, all_len);
        }

        let hg = genome_id.eq_ignore_ascii_case("hg19") || genome_id.eq_ignore_ascii_case("hg38");
        let mut handler = Self {
            chromosomes,
            genome_id: genome_id.to_string(),
            name_to_index: HashMap::new(),
            hg,
        };
        // `chromosomeMap` is keyed on the cleaned name.
        let mut map = HashMap::new();
        for (i, c) in handler.chromosomes.iter().enumerate() {
            map.insert(handler.clean_up_name(&c.name), i);
        }
        handler.name_to_index = map;
        handler
    }

    /// `ChromosomeHandler.cleanUpName`.  Identity except for hg19/hg38.
    pub fn clean_up_name(&self, name: &str) -> String {
        if name.eq_ignore_ascii_case("assembly") {
            return "assembly".to_string();
        }
        if name.eq_ignore_ascii_case("pseudoassembly") {
            return "pseudoassembly".to_string();
        }
        if self.hg {
            return name.trim().to_lowercase().replace("chr", "").to_uppercase();
        }
        name.to_string()
    }

    #[inline]
    pub fn size(&self) -> usize {
        self.chromosomes.len()
    }

    #[inline]
    pub fn get_chromosome_from_index(&self, i: usize) -> &Chromosome {
        &self.chromosomes[i]
    }

    /// `getChromosomeFromName` — returns `None` for names absent from the sizes
    /// file (which makes the pair a "contig pair", i.e. skipped).
    pub fn get_chromosome_from_name(&self, name: &str) -> Option<usize> {
        self.name_to_index.get(&self.clean_up_name(name)).copied()
    }

    /// `chromosomeIndexes`: name -> index, as built by the `Preprocessor`
    /// constructor from the *uncleaned* chromosome names.
    pub fn chromosome_indexes(&self) -> HashMap<String, i32> {
        let mut m = HashMap::new();
        for (i, c) in self.chromosomes.iter().enumerate() {
            m.insert(c.name.clone(), i as i32);
        }
        m
    }
}

/// Java `Pattern.compile("\\s+").split(line)` semantics on a single line.
///
/// Differences from Rust's `split_whitespace`: Java keeps a leading empty token
/// and drops only *trailing* empties, and an empty input yields one empty token.
fn split_ws_java(line: &str) -> Vec<&str> {
    if line.is_empty() {
        return vec![""];
    }
    // Java's \s+ splitting (no limit): split on runs of whitespace, keep leading
    // empty string, drop trailing empty strings.
    let mut out = Vec::new();
    let bytes = line.as_bytes();
    let mut i = 0usize;
    // leading whitespace -> leading empty token
    if is_ws(bytes[0]) {
        out.push("");
    }
    while i < bytes.len() {
        while i < bytes.len() && is_ws(bytes[i]) {
            i += 1;
        }
        if i >= bytes.len() {
            break;
        }
        let start = i;
        while i < bytes.len() && !is_ws(bytes[i]) {
            i += 1;
        }
        out.push(&line[start..i]);
    }
    out
}

#[inline]
fn is_ws(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

#[cfg(test)]
mod tests {
    use super::*;

    fn handler() -> ChromosomeHandler {
        let mut chrs = vec![Chromosome::new(0, "", 0)];
        chrs.push(Chromosome::new(1, "chr1", 30427671));
        chrs.push(Chromosome::new(2, "chr2", 19698289));
        ChromosomeHandler::new(chrs, "some/path.chr.fa.len")
    }

    #[test]
    fn all_chromosome_is_sum_over_1000() {
        let h = handler();
        assert_eq!(h.chromosomes[0].name, "All");
        assert_eq!(h.chromosomes[0].length, (30427671 + 19698289) / 1000);
    }

    #[test]
    fn cleanup_is_identity_for_non_hg() {
        let h = handler();
        assert_eq!(h.clean_up_name("chr1"), "chr1");
        assert_eq!(h.get_chromosome_from_name("chr1"), Some(1));
        assert_eq!(h.get_chromosome_from_name("chrZ"), None);
    }

    #[test]
    fn cleanup_normalises_for_hg19() {
        let mut chrs = vec![Chromosome::new(0, "", 0)];
        chrs.push(Chromosome::new(1, "1", 249250621));
        let h = ChromosomeHandler::new(chrs, "hg19");
        assert_eq!(h.clean_up_name("chr1"), "1");
        assert_eq!(h.get_chromosome_from_name("chr1"), Some(1));
    }

    #[test]
    fn java_split_semantics() {
        assert_eq!(split_ws_java("a\tb  c"), vec!["a", "b", "c"]);
        assert_eq!(split_ws_java(""), vec![""]);
        assert_eq!(split_ws_java("  a"), vec!["", "a"]);
    }
}
