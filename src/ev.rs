//! Expected-value calculation, mirroring
//! `juicebox.tools.utils.original.ExpectedValueCalculation`.
//!
//! Only chromosomes 1..N participate — index 0 (`All`) has no entry in
//! `chromosomesMap`, so `add_distance(0, ..)` is a no-op and no scale factor is
//! emitted for it.

use std::collections::{BTreeMap, HashMap};

use crate::chrom::ChromosomeHandler;

/// Insertion-ordered map of EV vectors, mirroring Java's `LinkedHashMap`.
///
/// The footer emits one EV block per entry in insertion order, so a plain
/// `HashMap` is not sufficient.
#[derive(Default)]
pub struct ExpectedValues {
    pub order: Vec<ExpectedValueCalculation>,
    pub index: HashMap<String, usize>,
}

impl ExpectedValues {
    pub fn insert(&mut self, key: &str, ev: ExpectedValueCalculation) {
        self.index.insert(key.to_string(), self.order.len());
        self.order.push(ev);
    }

    #[inline]
    pub fn get_mut(&mut self, key: &str) -> Option<&mut ExpectedValueCalculation> {
        match self.index.get(key) {
            Some(i) => Some(&mut self.order[*i]),
            None => None,
        }
    }

    pub fn len(&self) -> usize {
        self.order.len()
    }

    pub fn is_empty(&self) -> bool {
        self.order.is_empty()
    }
}

pub struct ExpectedValueCalculation {
    pub grid_size: i32,
    pub number_of_bins: usize,
    /// `null` for the `pre` footer EVs (`NormalizationType.NONE`); otherwise the
    /// normalization type label (`"VC"`, `"VC_SQRT"`, `"KR"`, `"SCALE"`).
    ///
    /// Only the appended normalization section writes this; the `pre` footer
    /// writer never looks at it, so the `-n` byte stream is unaffected.
    pub norm_label: Option<&'static str>,
    /// Chromosome index -> running total weight.  Only intra-chromosomal,
    /// non-`All` matrices feed this.
    pub chromosome_counts: HashMap<i32, f64>,
    /// Emitted ascending by chromosome index (Java's ConcurrentHashMap order for
    /// small integer keys is ascending, verified up to N=300).
    pub chr_scale_factors: BTreeMap<i32, f64>,
    pub is_frag: bool,
    pub actual_distances: Vec<f64>,
    pub density_avg: Vec<f64>,
    /// `(index, length)` for chromosomes 1..N, in ascending index order.
    /// `length` is in fragments when `is_frag`, else bp.
    pub chromosomes_map: Vec<(i32, i64)>,
}

impl ExpectedValueCalculation {
    /// `new ExpectedValueCalculation(handler, gridSize, fragmentCountMap, NONE)`.
    ///
    /// `fragment_counts` maps chromosome name -> number of fragments; when
    /// present the EV uses `sites.length + 1` (note: matrices use `sites.length`).
    pub fn new(
        handler: &ChromosomeHandler,
        grid_size: i32,
        fragment_counts: Option<&HashMap<String, i64>>,
    ) -> Self {
        let is_frag = fragment_counts.is_some();
        let mut chromosomes_map = Vec::new();
        let mut max_len: i64 = 0;
        for c in handler.chromosomes.iter().skip(1) {
            let len = match fragment_counts {
                Some(fc) => *fc.get(&c.name).unwrap_or(&0),
                None => c.length as i64,
            };
            max_len = max_len.max(len);
            chromosomes_map.push((c.index, len));
        }
        let number_of_bins = (max_len / grid_size as i64) as usize + 1;
        Self {
            grid_size,
            number_of_bins,
            norm_label: None,
            chromosome_counts: HashMap::new(),
            chr_scale_factors: BTreeMap::new(),
            is_frag,
            actual_distances: vec![0.0; number_of_bins],
            density_avg: Vec::new(),
            chromosomes_map,
        }
    }

    /// `new ExpectedValueCalculation(handler, gridSize, fragmentCountMap, type)`
    /// for the normalization section (`type != NONE`).
    pub fn new_norm(
        handler: &ChromosomeHandler,
        grid_size: i32,
        is_frag: bool,
        label: &'static str,
    ) -> Self {
        let mut ev = Self::new(handler, grid_size, None);
        ev.is_frag = is_frag;
        ev.norm_label = Some(label);
        ev
    }

    /// `hasData()`: at least one chromosome contributed counts.
    pub fn has_data(&self) -> bool {
        !self.chromosome_counts.is_empty()
    }

    pub fn get_grid_size(&self) -> i32 {
        self.grid_size
    }

    /// Verbatim `addDistance`.  `weight` is a `float` widened to `double`.
    pub fn add_distance(&mut self, chr_idx: i32, bin1: i32, bin2: i32, weight: f32) {
        self.add_distance_f64(chr_idx, bin1, bin2, weight as f64);
    }

    /// `addDistance` with a `double` weight — the normalization pass feeds
    /// `counts / (norm[x] * norm[y])`, which is already `double` in Java and
    /// must **not** be rounded back through `f32`.
    pub fn add_distance_f64(&mut self, chr_idx: i32, bin1: i32, bin2: i32, weight: f64) {
        if weight.is_nan() {
            return;
        }
        // chromosomesMap has no entry for index 0
        if !self.chromosomes_map.iter().any(|(i, _)| *i == chr_idx) {
            return;
        }
        let w = weight;
        match self.chromosome_counts.get_mut(&chr_idx) {
            // NOTE: first insert stores `weight` verbatim (Java `put(k, weight)`),
            // it is not `0.0 + weight`; this differs for -0.0.
            None => {
                self.chromosome_counts.insert(chr_idx, w);
            }
            Some(c) => *c += w,
        }
        let dist = (bin1 - bin2).unsigned_abs() as usize;
        self.actual_distances[dist] += w;
    }

    /// Verbatim `computeDensity`.
    pub fn compute_density(&mut self) {
        let mut max_num_bins: usize = 0;
        let mut possible_distances = vec![0.0f64; self.number_of_bins];

        for (idx, len) in self.chromosomes_map.iter().copied() {
            if !self.chromosome_counts.contains_key(&idx) {
                continue;
            }
            let n_chr_bins = (len / self.grid_size as i64) as usize;
            max_num_bins = max_num_bins.max(n_chr_bins);
            for i in 0..n_chr_bins {
                possible_distances[i] += (n_chr_bins - i) as f64;
            }
        }

        let mut density_avg = vec![0.0f64; max_num_bins];
        let actual = &self.actual_distances;
        let n_bins = self.number_of_bins;

        let mut num_sum = actual[0];
        let mut den_sum = possible_distances[0];
        let mut bound1: usize = 0;
        let mut bound2: usize = 0;

        for ii in 0..max_num_bins {
            if num_sum < 400.0 {
                while num_sum < 400.0 && bound2 < max_num_bins {
                    bound2 += 1;
                    num_sum += actual[bound2];
                    den_sum += possible_distances[bound2];
                }
            } else if num_sum >= 400.0 && bound2 > bound1 {
                while bound2 > bound1
                    && bound2 < n_bins
                    && bound1 < n_bins
                    && num_sum - actual[bound1] - actual[bound2] >= 400.0
                {
                    num_sum = num_sum - actual[bound1] - actual[bound2];
                    den_sum = den_sum - possible_distances[bound1] - possible_distances[bound2];
                    bound1 += 1;
                    bound2 -= 1;
                }
            }
            density_avg[ii] = num_sum / den_sum;
            if bound2 + 2 < max_num_bins {
                num_sum += actual[bound2 + 1] + actual[bound2 + 2];
                den_sum += possible_distances[bound2 + 1] + possible_distances[bound2 + 2];
                bound2 += 2;
            } else if bound2 + 1 < max_num_bins {
                num_sum += actual[bound2 + 1];
                den_sum += possible_distances[bound2 + 1];
                bound2 += 1;
            }
        }

        for (idx, len) in self.chromosomes_map.iter().copied() {
            if !self.chromosome_counts.contains_key(&idx) {
                continue;
            }
            let n_chr_bins = (len / self.grid_size as i64) as usize;
            let mut expected_count = 0.0f64;
            for n in 0..n_chr_bins {
                if n < max_num_bins {
                    let v = density_avg[n];
                    expected_count += (n_chr_bins - n) as f64 * v;
                }
            }
            let observed_count = self.chromosome_counts[&idx];
            self.chr_scale_factors
                .insert(idx, expected_count / observed_count);
        }

        self.density_avg = density_avg;
    }
}
