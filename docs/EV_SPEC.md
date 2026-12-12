# Exact specification: `juicer_tools pre` expected-value machinery (Juicebox 1.22, HiPMCL tree)

Sources (all in this workspace):
- `Juicebox-1.22/src/juicebox/tools/utils/original/ExpectedValueCalculation.java`
- `Juicebox-1.22/src/juicebox/tools/utils/original/MatrixPP.java`
- `Juicebox-1.22/src/juicebox/tools/utils/original/Preprocessor.java`
- `Juicebox-1.22/src/juicebox/tools/utils/original/MatrixZoomDataPP.java`
- `Juicebox-1.22/src/juicebox/tools/utils/original/BlockPP.java`, `ContactCount.java`
- `Juicebox-1.22/src/juicebox/data/ChromosomeHandler.java`, `HiCFileTools.java`
- `Juicebox-1.22/src/juicebox/tools/utils/original/AsciiPairIterator.java`

The four `original/` files here are **not** pristine upstream: they are the optimized fork.
Pristine upstream copies live in `JuicerTools-pre-opt/_verify/upstream-originals/`.
The only EV-relevant divergence is in `MatrixZoomDataPP` (see §5). The optimized build and the
stock `juicer_tools_stock_1.22.jar` produce **byte-identical** `.hic` files for MEDIUM/SHORT
format input (score always `1.0f`); they diverge only when per-pair scores are not exactly
representable as small integers.

Everything below was verified bit-for-bit: `rustprobe/ev_sim.py` re-implements the algorithm and
reproduces the EV vectors and chromosome scale factors of Java-generated `.hic` files exactly
(including full-length 1000-element vectors).

---

## 0. Numeric / serialisation primitives

* All `.hic` integers/floats/doubles are **little-endian**.
* `BufferedByteWriter.putDouble(double)` writes `Double.doubleToLongBits(v)` as LE i64.
  ⇒ **NaN is canonicalised to `0x7ff8000000000000`**. Plain `f64::to_bits()` in Rust may give a
  different payload, so canonicalise NaN before writing.
* `putFloat(float)` writes `Float.floatToIntBits(v)` (NaN → `0x7fc00000`).
* `putNullTerminatedString(s)` = `s.getBytes(defaultCharset)` then a single `0x00`.
* Doubles elsewhere in the EV math are ordinary IEEE-754 binary64 (`+`, `-`, `*`, `/`, no FMA,
  no extended precision). Java evaluates strictly left-to-right.

Constants: `Preprocessor.VERSION = 8`, `Preprocessor.BLOCK_SIZE = 1000`,
`MatrixZoomDataPP.BLOCK_CAPACITY = 1000000`, `HiC.Unit` enum = `{BP, FRAG}` with default
`toString()` ⇒ `"BP"`, `"FRAG"`.

---

## 1. `ExpectedValueCalculation`

### 1.1 Fields

```java
private final int gridSize;                        // == binSize (bp or fragments)
private final int numberOfBins;                    // maxLen/gridSize + 1   (maxLen over ALL real chrs)
private final Map<Integer,Double> chromosomeCounts = new ConcurrentHashMap<>();
private final Map<Integer,Double> chrScaleFactors  = new ConcurrentHashMap<>();
private final NormalizationType type;              // NormalizationHandler.NONE in `pre`; never written
public  boolean isFrag = false;
private final double[] actualDistances;            // length numberOfBins
private double[] densityAvg = null;                // length maxNumBins after computeDensity()
private final Map<Integer,Chromosome> chromosomesMap = new ConcurrentHashMap<>();  // idx->chr, real chrs only
private final Map<String,Integer> fragmentCountMap; // name -> (fragfile sites.length + 1)
```

`addDistance` is `synchronized`; `computeDensity` is `synchronized`. (Single-threaded `pre` ⇒ no effect.)

### 1.2 Constructor (the only one used by `pre`)

```java
ExpectedValueCalculation(ChromosomeHandler h, int gridSize,
                         Map<String,Integer> fragmentCountMap, NormalizationType type)
```

Rust-equivalent:

```rust
let type = NONE; let grid_size = gridSize;
self.is_frag = fragment_count_map.is_some();

let mut max_len: i64 = 0;
for chr in h.get_chromosome_array_without_all_by_all() {   // indices 1..N, NO pseudo-chr 0
    self.chromosomes_map.insert(chr.index, chr);
    let len = if self.is_frag { fragment_count_map[chr.name] as i64 }  // NPE -> exit(63) if missing
              else { chr.length as i64 };
    max_len = max(max_len, len);
}
self.number_of_bins = (max_len / grid_size as i64) as i32 + 1;   // Java (int)(maxLen/gridSize)+1
self.actual_distances = vec![0.0; self.number_of_bins as usize]; // Arrays.fill(...,0)
```

* `chromosomeHandler.getChromosomeArrayWithoutAllByAll()` = the chromosome array minus index 0.
* The chromosome list at index 0 is `new Chromosome(0, "ALL", genomeLengthBasePairs / 1000)`
  (`ChromosomeHandler` ctor, before that `chromosomes[0]` is `null` and is skipped by the sum).
  So index 0's "length" is in **kilobases**; real chromosomes' lengths are in bp.
* `fragmentCountMap` is built in `Preprocessor` as
  `sitesMap[name].length + 1` (note `+1`; `FragmentCalculation.getNumberFragments()` returns
  `sites.length` **without** the +1 — this inconsistency is real, see §3/§4).

### 1.3 `addDistance` — exact body (verbatim)

```java
public synchronized void addDistance(Integer chrIdx, int bin1, int bin2, double weight) {
    // Ignore NaN values
    if (Double.isNaN(weight)) return;
    int dist;
    Chromosome chr = chromosomesMap.get(chrIdx);
    if (chr == null) return;
    Double count = chromosomeCounts.get(chrIdx);
    if (count == null) {
        chromosomeCounts.put(chrIdx, weight);
    } else {
        chromosomeCounts.put(chrIdx, count + weight);
    }
    dist = Math.abs(bin1 - bin2);
    actualDistances[dist] += weight;
}
```

Rust:

```rust
fn add_distance(&mut self, chr_idx: i32, bin1: i32, bin2: i32, weight: f64) {
    if weight.is_nan() { return; }                       // NOTE: +inf/-inf pass through
    if !self.chromosomes_map.contains_key(&chr_idx) { return; }   // index 0 → early return
    match self.chromosome_counts.get_mut(&chr_idx) {              // exact: first insert stores
        Some(c) => *c += weight,                                  // `weight` verbatim (not 0.0+w)
        None    => { self.chromosome_counts.insert(chr_idx, weight); }
    }
    let dist = (bin1 - bin2).abs() as usize;             // i32 arithmetic
    self.actual_distances[dist] += weight;
}
```

`chromosomeCounts[k]` = running sum of `weight` over every `addDistance` call for chromosome `k`
(= total number of contact records attributed to that chromosome's intra-chromosomal matrices).

**Accumulation order** is the call order of `addDistance`. In this fork it is *not* the input-file
order (see §5). It only matters for the last bits when the values are not exactly representable;
with pair score `1.0f` every weight is an exact integer ≤ 2^24 and every partial sum is an exact
integer < 2^53, so **order is irrelevant** for HiPMCL data.

### 1.4 `computeDensity` — exact body (verbatim)

```java
public synchronized void computeDensity() {
    int maxNumBins = 0;
    double[] possibleDistances = new double[numberOfBins];

    for (Chromosome chr : chromosomesMap.values()) {
        if (chr == null || !chromosomeCounts.containsKey(chr.getIndex())) continue;
        int len = isFrag ? fragmentCountMap.get(chr.getName()) : chr.getLength();
        int nChrBins = len / gridSize;
        maxNumBins = Math.max(maxNumBins, nChrBins);
        for (int i = 0; i < nChrBins; i++) {
            possibleDistances[i] += (nChrBins - i);
        }
    }
    densityAvg = new double[maxNumBins];

    double numSum = actualDistances[0];
    double denSum = possibleDistances[0];
    int bound1 = 0;
    int bound2 = 0;
    for (int ii = 0; ii < maxNumBins; ii++) {
        if (numSum < 400) {
            while (numSum < 400 && bound2 < maxNumBins) {
                bound2++;
                numSum += actualDistances[bound2];
                denSum += possibleDistances[bound2];
            }
        } else if (numSum >= 400 && bound2 - bound1 > 0) {
            while (bound2 - bound1 > 0 && bound2 < numberOfBins && bound1 < numberOfBins
                   && numSum - actualDistances[bound1] - actualDistances[bound2] >= 400) {
                numSum = numSum - actualDistances[bound1] - actualDistances[bound2];
                denSum = denSum - possibleDistances[bound1] - possibleDistances[bound2];
                bound1++;
                bound2--;
            }
        }
        densityAvg[ii] = numSum / denSum;
        if (bound2 + 2 < maxNumBins) {
            numSum += actualDistances[bound2 + 1] + actualDistances[bound2 + 2];
            denSum += possibleDistances[bound2 + 1] + possibleDistances[bound2 + 2];
            bound2 += 2;
        } else if (bound2 + 1 < maxNumBins) {
            numSum += actualDistances[bound2 + 1];
            denSum += possibleDistances[bound2 + 1];
            bound2++;
        }
    }

    for (Chromosome chr : chromosomesMap.values()) {
        if (chr == null || !chromosomeCounts.containsKey(chr.getIndex())) continue;
        int len = isFrag ? fragmentCountMap.get(chr.getName()) : chr.getLength();
        int nChrBins = len / gridSize;

        double expectedCount = 0;
        for (int n = 0; n < nChrBins; n++) {
            if (n < maxNumBins) {
                final double v = densityAvg[n];
                expectedCount += (nChrBins - n) * v;
            }
        }
        double observedCount = chromosomeCounts.get(chr.getIndex());
        double f = expectedCount / observedCount;
        chrScaleFactors.put(chr.getIndex(), f);
    }
}
```

Rust notes:

* `nChrBins = len / gridSize` is **integer** division; `possibleDistances[i] += (nChrBins - i) as f64`.
* Only chromosomes present in `chromosomeCounts` contribute to `possibleDistances` and receive a
  scale factor. A chromosome with inter-chromosomal contacts only gets **no** scale factor.
* `maxNumBins` = max `nChrBins` over chromosomes **with data**. `densityAvg.len()` is `maxNumBins`,
  which can be `0`; `numberOfBins` (length of `actualDistances`) can be larger.
* `expectedCount` must be accumulated for `n = 0,1,2,...` in that order — `(nChrBins - n)` is an
  `int` promoted to `double`, multiplied by `densityAvg[n]`, then added (left-to-right).
* Division-by-zero / NaN:
  * `observedCount == 0` (possible when every cell of that chromosome has weight 0, e.g. a score
    of `0.0f`) ⇒ `f = 0.0/0.0 = NaN` ⇒ written as `0x7ff8000000000000`. Verified experimentally.
  * `nChrBins == 0` ⇒ `expectedCount == 0.0`, so `f = 0.0` (if `observedCount > 0`). If *all*
    data chromosomes have `nChrBins == 0`, then `maxNumBins == 0` ⇒ `nValues = 0` but the scale
    factors section is still written (`nChrScaleFactors > 0` with `0.0` values). Verified.
  * `denSum == 0` can only happen when `maxNumBins == 0`, in which case the smoothing loop body
    never runs, so no NaN density is ever written. (In general the `numSum >= 400` guard keeps
    `denSum > 0`.)
* `densityAvg` values are **not** further smoothed/normalised. The old 3-stage smoothing code at
  the bottom of the file is commented out and dead.

### 1.5 Accessors used by `pre`

* `getGridSize() -> int` (the binSize written into the footer)
* `getDensityAvg() -> &[f64]` (length = `maxNumBins`)
* `getChrScaleFactors() -> Map<i32,f64>`
* `isFrag` public field.
* `getExpectedValueFunction()` calls `computeDensity()` and wraps the result; it is **not** called by
  `pre` (only `ExpectedValueCalculation.computeDensity()` directly, in `writeFooter`).

### 1.6 Map iteration order (must be replicated for byte-identity)

* `chrScaleFactors` is a `ConcurrentHashMap<Integer,Double>` built with the **default** constructor.
  For ascending integer keys `1..N` `ConcurrentHashMap` iterates in **ascending key order** for all
  realistic N (verified with OpenJDK 11 for N = 1,2,3,7,20,24,25,40,60,100,300 and shuffled
  insertion order): the table length is always > max key, `spread(h) = h` for `h < 2^16`, and the
  bucket index is `h & (len-1) == h`. ⇒ write the scale-factor pairs in ascending chromosome index.
* `chromosomesMap.values()` order does not affect the result (per-chromosome sums are independent;
  `possibleDistances` gets only integer-valued additions).
* `chromosomeCounts` is only read by key, never iterated.

### 1.7 Concrete sizes

Let `Lmax = max over real chromosomes of length` (bp), `gridSize = g`.

* `actualDistances.len() = numberOfBins = Lmax/g + 1` (integer div), even for chromosomes with no data.
* `densityAvg.len() = nValues = max over chromosomes-with-data of (len/g)`.
* Distance index `i` means "bin distance `i`", i.e. pair positions differing by
  `>= i*g` and `< (i+1)*g` after integer division by `g`.
* Example (Arabidopsis, chr1 = 30 427 671 bp):
  * g = 1000 → `numberOfBins = 30428`, written `nValues = 30427`.
  * g = 2 500 000 → `numberOfBins = 13`, `nValues = 12`.
* **Whole-genome matrix has no EV vector at all**: `chromosome 0` is not in `chromosomesMap`, so
  `addDistance(0, …)` returns immediately, and the scale-factor list never contains index 0.
  The whole-genome matrix's bin size `= (total_bp/1000)/500` is normally not a key in the EV map.

---

## 2. `Preprocessor` — EV creation and footer bytes

### 2.1 Resolution lists

```java
protected int[] bpBinSizes   = {2500000,1000000,500000,250000,100000,50000,25000,10000,5000,1000};
protected int[] fragBinSizes = {500,200,100,50,20,5,2,1};
```

`setResolutions(list)` (from `-r`): for each token, an `f` suffix ⇒ fragment; strip the suffix;
parse int. Then **sort ascending and reverse** each non-empty list separately, so both lists end up
in strict descending order regardless of user order (e.g. `-r 1000,5000,25000` ⇒ `[25000,5000,1000]`).
If a list is empty it becomes `new int[0]`. Defaults are untouched if `-r` is absent.

### 2.2 Creation (`preprocess`, lines 381-407)

```java
if (expectedVectorFile == null) {
    expectedValueCalculations = Collections.synchronizedMap(new LinkedHashMap<>());
    for (int bBinSize : bpBinSizes) {
        expectedValueCalculations.put("BP_" + bBinSize,
            new ExpectedValueCalculation(chromosomeHandler, bBinSize, null, NormalizationHandler.NONE));
    }
}
if (fragmentCalculation != null) {
    Map<String,Integer> fragmentCountMap = new HashMap<>();
    for (Map.Entry<String,int[]> e : fragmentCalculation.getSitesMap().entrySet())
        fragmentCountMap.put(e.getKey(), e.getValue().length + 1);
    if (expectedVectorFile == null) {
        for (int fBinSize : fragBinSizes) {
            expectedValueCalculations.put("FRAG_" + fBinSize,
                new ExpectedValueCalculation(chromosomeHandler, fBinSize, fragmentCountMap,
                                             NormalizationHandler.NONE));
        }
    }
}
```

⇒ key order in the footer = `BP_<bpBinSizes[0]>`, `BP_<bpBinSizes[1]>`, … (descending),
then `FRAG_<fragBinSizes[0]>`, … (descending). `LinkedHashMap` preserves insertion order.
`fragmentCountMap` is a `HashMap` but is only read by key.

### 2.3 Footer (`writeFooter`) — exact byte layout when `expectedVectorFile == null`

```java
BufferedByteWriter buffer = new BufferedByteWriter();
buffer.putInt(matrixPositions.size());
for (Map.Entry<String,IndexEntry> e : matrixPositions.entrySet()) {   // LinkedHashMap, insertion order
    buffer.putNullTerminatedString(e.getKey());   // "<chr1>_<chr2>", "0_0" first
    buffer.putLong(e.getValue().position);
    buffer.putInt(e.getValue().size);
}
buffer.putInt(expectedValueCalculations.size());
for (Map.Entry<String,ExpectedValueCalculation> entry : expectedValueCalculations.entrySet()) {
    ExpectedValueCalculation ev = entry.getValue();
    ev.computeDensity();                       // computed HERE, after the whole body
    int binSize = ev.getGridSize();
    HiC.Unit unit = ev.isFrag ? HiC.Unit.FRAG : HiC.Unit.BP;
    buffer.putNullTerminatedString(unit.toString());   // "BP" or "FRAG"
    buffer.putInt(binSize);
    double[] expectedValues = ev.getDensityAvg();
    buffer.putInt(expectedValues.length);
    for (double expectedValue : expectedValues) buffer.putDouble(expectedValue);
    Map<Integer,Double> normalizationFactors = ev.getChrScaleFactors();
    buffer.putInt(normalizationFactors.size());
    for (Map.Entry<Integer,Double> nf : normalizationFactors.entrySet()) {
        buffer.putInt(nf.getKey());
        buffer.putDouble(nf.getValue());
    }
}
byte[] bytes = buffer.getBytes();
los[0].writeInt(bytes.length);   // little-endian i32 length of everything above
los[0].write(bytes);
```

So, byte-exact:

```
i32   footerLength                       // == length of the remaining footer content
--- footer content starts here ---
i32   nMatrices
repeat nMatrices:
      NUL-terminated ASCII matrix key ("0_0", "1_1", "1_2", ...)
      i64 position                       // absolute file offset of the matrix record
      i32 size                           // bytes of the matrix zoom-header section
i32   nEV
repeat nEV (LinkedHashMap insertion order):
      NUL-terminated "BP" | "FRAG"
      i32 binSize                        // == gridSize
      i32 nValues                        // == densityAvg.len() == maxNumBins
      f64[nValues]                       // doubleToLongBits, LE; NaN → 0x7ff8000000000000
      i32 nChrScaleFactors
      repeat: i32 chromosomeIndex (ascending in practice), f64 scaleFactor
--- footer content ends here ---
```

`masterIndexPosition` is the file offset of the `i32 footerLength` field; it is patched into the
header placeholder by `updateMasterIndex` after the footer is written.

The EV section is the **last** thing in the file for `-n` runs (single-threaded `pre` passes
`headerFile == footerFile == outputFile`). Nothing else follows (no norm-vector index).

If `expectedVectorFile != null`, none of the above EV block is produced; that path is not described
here (it is a different wiggle-format import and is incomplete in the Java source).

### 2.4 Where `addDistance` is called from (this fork)

`Preprocessor`/`MatrixPP` never call `addDistance`. It is only called from
`MatrixZoomDataPP.writeBlock` (see §5), i.e. once per **occupied cell** per zoom, weight =
the cell's `float` count. Only for `chr1.equals(chr2) && chr1.getIndex() != 0`.

---

## 3. `MatrixPP`

### 3.1 Fields

```java
private final int chr1Idx, chr2Idx;
private final MatrixZoomDataPP[] zoomData;
```

### 3.2 Per-pair constructor (used for every `chr1_chr2` matrix in the body)

```java
MatrixPP(int chr1Idx, int chr2Idx, ChromosomeHandler chromosomeHandler, int[] bpBinSizes,
         FragmentCalculation fragmentCalculation, int[] fragBinSizes, int countThreshold) {
    this.chr1Idx = chr1Idx; this.chr2Idx = chr2Idx;
    int nResolutions = bpBinSizes.length;
    if (fragmentCalculation != null) nResolutions += fragBinSizes.length;
    zoomData = new MatrixZoomDataPP[nResolutions];

    int zoom = 0;
    for (int idx = 0; idx < bpBinSizes.length; idx++) {
        int binSize = bpBinSizes[zoom];
        Chromosome chrom1 = chromosomeHandler.getChromosomeFromIndex(chr1Idx);
        Chromosome chrom2 = chromosomeHandler.getChromosomeFromIndex(chr2Idx);
        int len = Math.max(chrom1.getLength(), chrom2.getLength());
        int nBins = len / binSize + 1;
        int nColumns = getNumColumnsFromNumBins(nBins);
        zoomData[idx] = new MatrixZoomDataPP(chrom1, chrom2, binSize, nColumns, zoom, false,
                                             fragmentCalculation, countThreshold);
        zoom++;
    }
    if (fragmentCalculation != null) {
        Chromosome chrom1 = chromosomeHandler.getChromosomeFromIndex(chr1Idx);
        Chromosome chrom2 = chromosomeHandler.getChromosomeFromIndex(chr2Idx);
        int nFragBins1 = Math.max(fragmentCalculation.getNumberFragments(chrom1.getName()),
                                  fragmentCalculation.getNumberFragments(chrom2.getName()));
        zoom = 0;                                   // <-- zoom index RESTARTS at 0
        for (int idx = bpBinSizes.length; idx < nResolutions; idx++) {
            int binSize = fragBinSizes[zoom];
            int nBins = nFragBins1 / binSize + 1;
            int nColumns = getNumColumnsFromNumBins(nBins);
            zoomData[idx] = new MatrixZoomDataPP(chrom1, chrom2, binSize, nColumns, zoom, true,
                                                 fragmentCalculation, countThreshold);
            zoom++;
        }
    }
}
```

* Zoom levels are created in this order: **all BP resolutions in `bpBinSizes` order (descending
  binSize), then all FRAG resolutions in `fragBinSizes` order (descending binSize)**.
* `zoom` written into the file restarts at 0 for the fragment section, so a matrix with both units
  has duplicate zoom indices (e.g. BP zoom 0 and FRAG zoom 0). This is upstream behaviour.
* `getNumberFragments(name)` returns `sites.length` (and `1` if the chromosome has no entries).
  Note the EV path uses `sites.length + 1` (§1.2) — a genuine asymmetry.

```java
private int getNumColumnsFromNumBins(int nBins) {
    int nColumns = nBins / Preprocessor.BLOCK_SIZE + 1;         // BLOCK_SIZE = 1000
    if (nColumns > Math.sqrt(Integer.MAX_VALUE))                 // 46340.95...
        nColumns = (int) Math.sqrt(Integer.MAX_VALUE) - 1;       // = 46339
    return nColumns;
}
```

### 3.3 Whole-genome constructor

```java
MatrixPP(int chr1Idx, int chr2Idx, int binSize, int blockColumnCount,
         ChromosomeHandler chromosomeHandler, FragmentCalculation fragmentCalculation, int countThreshold) {
    this.chr1Idx = chr1Idx; this.chr2Idx = chr2Idx;
    zoomData = new MatrixZoomDataPP[1];
    zoomData[0] = new MatrixZoomDataPP(chromosomeHandler.getChromosomeFromIndex(chr1Idx),
                                       chromosomeHandler.getChromosomeFromIndex(chr2Idx),
                                       binSize, blockColumnCount, 0, false, fragmentCalculation, countThreshold);
}
```

Called via:

```java
protected MatrixPP getInitialGenomeWideMatrixPP(ChromosomeHandler chromosomeHandler) {
    int genomeLength = chromosomeHandler.getChromosomeFromIndex(0).getLength();  // in KILOBASES
    int binSize = genomeLength / 500;
    if (binSize == 0) binSize = 1;
    int nBinsX = genomeLength / binSize + 1;
    int nBlockColumns = nBinsX / BLOCK_SIZE + 1;
    return new MatrixPP(0, 0, binSize, nBlockColumns, chromosomeHandler, fragmentCalculation, countThreshold);
}
```

For the sample file (`All.len = 119667`): `binSize = 239`, `nBinsX = 501`,
`blockColumnCount = 1`; `MatrixZoomDataPP` then computes `blockBinCount = 501/1 + 1 = 502`
(written header showed exactly `binSize 239, blockBinCount 502, blockColumnCount 1`).

Note: because positions fed to this matrix are `getGenomicPosition()` = `(offset_bp+pos)/1000`,
i.e. also in kb, the whole-genome matrix really does use `binSize` kb bins.

### 3.4 Other methods

```java
String getKey() { return "" + chr1Idx + "_" + chr2Idx; }   // e.g. "1_1", "0_0"

void incrementCount(int pos1, int pos2, int frag1, int frag2, float score,
                    Map<String,ExpectedValueCalculation> ev, File tmpDir) {
    for (MatrixZoomDataPP aZoomData : zoomData) {           // array order: BP desc, then FRAG desc
        if (aZoomData.isFrag) aZoomData.incrementCount(frag1, frag2, score, ev, tmpDir);
        else                  aZoomData.incrementCount(pos1,  pos2,  score, ev, tmpDir);
    }
}

void parsingComplete() { for (MatrixZoomDataPP zd : zoomData) if (zd != null) zd.parsingComplete(); }

void mergeMatrices(MatrixPP other) {                        // multi-threaded path only
    for (MatrixZoomDataPP a : zoomData)
        for (MatrixZoomDataPP b : other.zoomData)
            if (a.getZoom() == b.getZoom()) a.mergeMatrices(b);   // matches on zoom INDEX only
}
```

`incrementCount` is called by `Preprocessor.writeBody` **once per zoom** (the loop above), and
`Preprocessor` passes the already-swapped `(bp1,bp2,frag1,frag2)` with `chr1Idx <= chr2Idx`.

---

## 4. `MatrixZoomDataPP`

### 4.1 Fields

```java
final boolean isFrag;
final Set<Integer> blockNumbers;          // HashSet(BLOCK_CAPACITY)
final List<File> tmpFiles;
private final Chromosome chr1, chr2;
private final int zoom;
private final int binSize;
private final int blockBinCount;
private final int blockColumnCount;
private final LinkedHashMap<Integer,BlockPP> blocks;
private final int countThreshold;
long blockIndexPosition;
private double sum = 0;                   // accumulated during parsing AND during writeBlock
private double cellCount = 0;             // only incremented in writeBlock (after headers are written)
private double percent5, percent95;       // computed in computeStats (after headers are written)
// fork-only:
private Map<String,ExpectedValueCalculation> expectedValueCalculationsRef = null;
private ExpectedValueCalculation expectedValueCalculation = null;
private boolean expectedValueResolved = false;
```

### 4.2 Constructor

```java
MatrixZoomDataPP(Chromosome chr1, Chromosome chr2, int binSize, int blockColumnCount, int zoom,
                 boolean isFrag, FragmentCalculation fragmentCalculation, int countThreshold) {
    this.tmpFiles = new ArrayList<>();
    this.blockNumbers = new HashSet<>(BLOCK_CAPACITY);
    this.countThreshold = countThreshold;
    this.sum = 0;
    this.chr1 = chr1; this.chr2 = chr2;
    this.binSize = binSize; this.blockColumnCount = blockColumnCount;
    this.zoom = zoom; this.isFrag = isFrag;

    Chromosome longChr = chr1.getLength() > chr2.getLength() ? chr1 : chr2;
    int len = isFrag ? fragmentCalculation.getNumberFragments(longChr.getName())  // = sites.length
                     : longChr.getLength();
    int nBinsX = len / binSize + 1;
    blockBinCount = nBinsX / blockColumnCount + 1;
    blocks = new LinkedHashMap<>(blockColumnCount * blockColumnCount);   // capacity only
}
```

* `blockBinCount` uses the **bp-longer** chromosome in the fragment case, while the passed-in
  `blockColumnCount` came from `max(fragCount(chr1), fragCount(chr2))` in `MatrixPP` — these can
  disagree. Replicate literally.
* `chr1.equals(chr2)` (used below and in `writeBlock`) is `Chromosome.equals` =
  `index == index && length == length` (`org.broad.igv.feature.Chromosome`), i.e. effectively
  `chr1Idx == chr2Idx`.

### 4.3 `incrementCount` — exact body of the fork

```java
void incrementCount(int pos1, int pos2, float score,
                    Map<String,ExpectedValueCalculation> expectedValueCalculations, File tmpDir) {
    if (expectedValueCalculations != null && expectedValueCalculationsRef == null)
        expectedValueCalculationsRef = expectedValueCalculations;      // fork-only latch

    sum += score;                                                       // BEFORE the negative check

    if (pos1 < 0 || pos2 < 0) return;                                   // only skip condition

    int xBin = pos1 / binSize;                                          // int division, pos >= 0
    int yBin = pos2 / binSize;

    if (chr1.equals(chr2)) {                                            // intra-chromosomal
        int b1 = Math.min(xBin, yBin);
        int b2 = Math.max(xBin, yBin);
        xBin = b1; yBin = b2;                                           // keep lower diagonal
        if (b1 != b2) sum += score;                                     // mirror cell counted again
        // (upstream additionally called expectedValue.addDistance(...,score) here; removed)
    }

    int blockCol   = xBin / blockBinCount;
    int blockRow   = yBin / blockBinCount;
    int blockNumber = blockColumnCount * blockRow + blockCol;           // i32 multiply

    BlockPP block = blocks.get(blockNumber);
    if (block == null) { block = new BlockPP(blockNumber); blocks.put(blockNumber, block); }
    block.incrementCount(xBin, yBin, score);

    if (blocks.size() > BLOCK_CAPACITY) {                               // 1_000_000
        File tmpfile = tmpDir == null ? File.createTempFile("blocks","bin")
                                      : File.createTempFile("blocks","bin", tmpDir);
        dumpBlocks(tmpfile); tmpFiles.add(tmpfile); tmpfile.deleteOnExit();
    }
}
```

* `dumpBlocks` sorts blocks by block number and writes `i32 blockNumber, i32 nRecords,
  {i32 x, i32 y, f32 count}*` and removes them from the map; `parsingComplete()` re-adds the
  in-memory block numbers to `blockNumbers` (used for the zoom header's `numberOfBlocks`).
* `BlockPP.incrementCount(col,row,score)` stores a `HashMap<Point,ContactCount>` keyed on
  `java.awt.Point` (absolute bin coordinates; `equals`/`hashCode` are `Point2D`'s: `x==x && y==y`,
  `Double.doubleToLongBits(x) ^ (Double.doubleToLongBits(y)*31)`-style). `ContactCount.value` is a
  **`float`** and `incrementCount(float)` does `value += increment` — per-cell sums are float-rounded
  at every addition.
* `Point.x`/`Point.y` in `writeBlock` are absolute bins (not block-local).
* `countThreshold` is **not** consulted in `incrementCount`.

### 4.4 `writeBlock` — EV accumulation and byte-relevant quirks

```java
final Map<Point,ContactCount> records = block.getContactRecordMap();

int nRecords;
if (countThreshold > 0) {
    nRecords = 0;
    for (ContactCount rec : records.values()) if (rec.getCounts() >= countThreshold) nRecords++;
} else nRecords = records.size();
BufferedByteWriter buffer = new BufferedByteWriter(nRecords * 12);
buffer.putInt(nRecords);
zd.cellCount += nRecords;

int binXOffset = Integer.MAX_VALUE, binYOffset = Integer.MAX_VALUE, binXMax = 0, binYMax = 0;

final ExpectedValueCalculation expectedValue =
        (chr1.equals(chr2) && chr1.getIndex() != 0) ? getExpectedValueCalculation() : null;
for (Map.Entry<Point,ContactCount> entry : records.entrySet()) {   // HashMap order
    Point point = entry.getKey();
    binXOffset = Math.min(binXOffset, point.x); binYOffset = Math.min(binYOffset, point.y);
    binXMax    = Math.max(binXMax,    point.x); binYMax    = Math.max(binYMax,    point.y);
    if (expectedValue != null)
        expectedValue.addDistance(chr1.getIndex(), point.x, point.y, entry.getValue().getCounts());
}
buffer.putInt(binXOffset); buffer.putInt(binYOffset);
// ... sort keys row-major by (y, x), then build rows of cells with counts >= countThreshold,
//     choose short (isInteger && maxCounts < Short.MAX_VALUE) vs float,
//     choose LOR (type 1) if lorSize < denseSize else dense (type 2) ...
```

`getExpectedValueCalculation()` (fork-only, latched once per zoom):

```java
if (!expectedValueResolved) {
    if (expectedValueCalculationsRef == null) return null;
    String evKey = (isFrag ? "FRAG_" : "BP_") + binSize;
    expectedValueCalculation = expectedValueCalculationsRef.get(evKey);
    expectedValueResolved = true;
}
return expectedValueCalculation;
```

Consequences that affect output bytes:

1. EV accumulation happens **once per occupied cell**, at block-write time, in this order:
   blocks in ascending `blockNumber` order, and within a block in `HashMap<Point,…>` iteration
   order. Weight = `(double)(float)cellCount`.
2. Cells below `countThreshold` still feed EV (the accumulation loop has no threshold filter),
   even though they are excluded from `nRecords`/`headers` and from the LOR body.
3. In the **dense** representation the body iterates **all** `keys` (no threshold filter), so
   below-threshold cells are written in dense blocks. `zd.sum += counts` and `sampledData.add(counts)`
   likewise include them. (Upstream quirk; replicate.)
4. `binXOffset/binYOffset/binXMax/binYMax` are computed over all records, so `w` and `nDensePts`
   are unaffected by the threshold.
5. `sum`, `cellCount`, `percent5`, `percent95` are written into the zoom header **before**
   `mergeAndWriteBlocks()` runs. `sum` already contains the parsing-time contributions
   (`+= score`, doubled for off-diagonal intra-chromosomal cells), so it is non-zero; `cellCount`
   is always `0.0` and the percentiles are always `0.0` in the written header.
6. `writeZoomHeader` emits: `String unit`, `i32 zoom`, `f32 (float)sum`, `f32 (float)cellCount`,
   `f32 (float)percent5`, `f32 (float)percent95`, `i32 binSize`, `i32 blockBinCount`,
   `i32 blockColumnCount`, `i32 numberOfBlocks`, then `numberOfBlocks * {i32,i64,i32}` placeholders.

### 4.5 `mergeMatrices` (multi-threaded only)

```java
sum += otherMatrixZoom.sum;
for (entry : otherMatrixZoom.blocks.entrySet()) {
    if (blocks.get(n) == null) { blocks.put(n, otherBlock); blockNumbers.add(n); }
    else blocks.get(n).merge(otherBlock);      // value.incrementCount(otherValue.getCounts()) per cell
}
```

---

## 5. Fork vs. pristine upstream (critical)

Pristine upstream `MatrixZoomDataPP.incrementCount` contains, inside the
`if (chr1.equals(chr2))` block and after the `b1/b2` swap:

```java
if (expectedValueCalculations != null) {
    String evKey = (isFrag ? "FRAG_" : "BP_") + binSize;
    ExpectedValueCalculation ev = expectedValueCalculations.get(evKey);
    if (ev != null) ev.addDistance(chr1.getIndex(), xBin, yBin, score);
}
```

i.e. **one `addDistance` per input pair, weight = `score` (float), in input order**.

The fork instead accumulates **per occupied cell at write time**, weight = the cell's `float`
count. Consequences:

* For `score == 1.0f` (SHORT format, and MEDIUM format which is what HiPMCL emits — MEDIUM has no
  score column, `AlignmentPair.score` defaults to `1.0f`), both produce identical
  `actualDistances`, `chromosomeCounts` and hence identical EV bytes. Verified: the optimized jar
  and `juicer_tools_stock_1.22.jar` give md5-identical files on a 200k-line MEDIUM input.
* With fractional or large scores they diverge. Verified with a 9-column SHORT_WITH_SCORE file
  using `0.1` per line: opt and stock md5 differ.
* Even with `1.0f`, if a single cell accumulated ≥ 2^24 pairs the `float` cell count would round;
  the fork would then differ from upstream.

**Recommendation for the Rust port:** implement the *fork* semantics (§1.3 + §4.4) if the reference
is the jar built from this tree; implement the upstream call site if the reference is
`juicer_tools_stock_1.22.jar`. For HiPMCL MEDIUM output they are equivalent.

---

## 6. Rust pseudocode for the EV pipeline

```rust
struct ExpectedValueCalculation {
    grid_size: i32,
    number_of_bins: i32,
    chromosome_counts: HashMap<i32, f64>,      // only used by key
    chr_scale_factors: BTreeMap<i32, f64>,     // CHM iterates ascending -> BTreeMap is correct
    is_frag: bool,
    actual_distances: Vec<f64>,                // len = number_of_bins
    density_avg: Vec<f64>,                     // set by compute_density
    chromosomes_map: Vec<Chromosome>,          // index -> real chromosome (1..N)
    fragment_count_map: Option<HashMap<String, i32>>, // sites.len()+1
}

impl ExpectedValueCalculation {
    fn new(h: &ChromosomeHandler, grid_size: i32,
           fragment_count_map: Option<HashMap<String, i32>>) -> Self {
        let is_frag = fragment_count_map.is_some();
        let mut max_len: i64 = 0;
        let mut map = Vec::new();
        for chr in h.chromosomes_without_all() {          // indices 1..N
            map.push(chr);
            let len = if is_frag { fragment_count_map.as_ref().unwrap()[&chr.name] as i64 }
                      else { chr.length as i64 };
            max_len = max_len.max(len);
        }
        let number_of_bins = (max_len / grid_size as i64) as i32 + 1;
        Self { grid_size, number_of_bins,
               chromosome_counts: HashMap::new(),
               chr_scale_factors: BTreeMap::new(),
               is_frag, actual_distances: vec![0.0; number_of_bins as usize],
               density_avg: Vec::new(), chromosomes_map: map, fragment_count_map }
    }

    fn add_distance(&mut self, chr_idx: i32, bin1: i32, bin2: i32, weight: f64) {
        if weight.is_nan() { return; }
        if chr_idx <= 0 || chr_idx as usize > self.chromosomes_map.len() { return; }
        match self.chromosome_counts.get_mut(&chr_idx) {
            Some(c) => *c += weight,
            None    => { self.chromosome_counts.insert(chr_idx, weight); }
        }
        let dist = (bin1 - bin2).abs() as usize;
        self.actual_distances[dist] += weight;
    }

    fn compute_density(&mut self) {
        let n = self.number_of_bins as usize;
        let mut max_num_bins: usize = 0;
        let mut possible = vec![0.0f64; n];
        for c in &self.chromosomes_map {
            let idx = c.index;
            if !self.chromosome_counts.contains_key(&idx) { continue; }
            let len = if self.is_frag { self.fragment_count_map.as_ref().unwrap()[&c.name] }
                      else { c.length };
            let n_chr_bins = (len / self.grid_size) as usize;   // truncating i32 division
            max_num_bins = max_num_bins.max(n_chr_bins);
            for i in 0..n_chr_bins { possible[i] += (n_chr_bins - i) as f64; }
        }
        self.density_avg = vec![0.0; max_num_bins];

        let mut num_sum = self.actual_distances[0];
        let mut den_sum = possible[0];
        let mut bound1: usize = 0;
        let mut bound2: usize = 0;
        for ii in 0..max_num_bins {
            if num_sum < 400.0 {
                while num_sum < 400.0 && bound2 < max_num_bins {
                    bound2 += 1;
                    num_sum += self.actual_distances[bound2];
                    den_sum += possible[bound2];
                }
            } else if num_sum >= 400.0 && bound2 > bound1 {
                while bound2 > bound1 && bound2 < n && bound1 < n
                      && num_sum - self.actual_distances[bound1] - self.actual_distances[bound2] >= 400.0 {
                    num_sum = num_sum - self.actual_distances[bound1] - self.actual_distances[bound2];
                    den_sum = den_sum - possible[bound1] - possible[bound2];
                    bound1 += 1; bound2 -= 1;
                }
            }
            self.density_avg[ii] = num_sum / den_sum;
            if bound2 + 2 < max_num_bins {
                num_sum += self.actual_distances[bound2 + 1] + self.actual_distances[bound2 + 2];
                den_sum += possible[bound2 + 1] + possible[bound2 + 2];
                bound2 += 2;
            } else if bound2 + 1 < max_num_bins {
                num_sum += self.actual_distances[bound2 + 1];
                den_sum += possible[bound2 + 1];
                bound2 += 1;
            }
        }

        let mut facs = BTreeMap::new();
        for c in &self.chromosomes_map {
            if !self.chromosome_counts.contains_key(&c.index) { continue; }
            let len = if self.is_frag { self.fragment_count_map.as_ref().unwrap()[&c.name] }
                      else { c.length };
            let n_chr_bins = (len / self.grid_size) as usize;
            let mut expected = 0.0f64;
            for nn in 0..n_chr_bins {
                if nn < max_num_bins { expected += (n_chr_bins - nn) as f64 * self.density_avg[nn]; }
            }
            let observed = self.chromosome_counts[&c.index];
            facs.insert(c.index, expected / observed);          // 0/0 -> NaN
        }
        self.chr_scale_factors = facs;
    }
}

// Footer emission (EV part), after the matrix-index section:
buf.put_i32(evs.len() as i32);
for ev in evs {                                   // insertion order: BP desc, then FRAG desc
    ev.compute_density();
    buf.put_null_terminated(if ev.is_frag { "FRAG" } else { "BP" });
    buf.put_i32(ev.grid_size);
    buf.put_i32(ev.density_avg.len() as i32);
    for v in &ev.density_avg { buf.put_f64_bits(java_double_to_long_bits(*v)); }
    buf.put_i32(ev.chr_scale_factors.len() as i32);
    for (k, v) in &ev.chr_scale_factors {          // ascending chromosome index
        buf.put_i32(*k); buf.put_f64_bits(java_double_to_long_bits(*v));
    }
}
```

`java_double_to_long_bits(v)` = `if v.is_nan() { 0x7ff8_0000_0000_0000 } else { v.to_bits() }`.

---

## 7. Validation

`rustprobe/ev_sim.py` reproduces the Java EV bytes from the pairs file alone:

```
$ python3 rustprobe/ev_sim.py JuicerTools-pre-opt/_verify/ab-work/stock.hic \
      JuicerTools-pre-opt/_verify/ab-work/pairs.txt \
      JuicerTools-pre-opt/_verify/ab-work/chrom.sizes 25000 5000 1000
binSize=25000  numberOfBins=41 maxNumBins(nValues)=40  refnv=40  density_bitidentical=True  facs_identical=True
binSize=5000   numberOfBins=201 maxNumBins(nValues)=200 refnv=200 density_bitidentical=True  facs_identical=True
binSize=1000   numberOfBins=1001 maxNumBins(nValues)=1000 refnv=1000 density_bitidentical=True facs_identical=True
OVERALL PASS
```

Additional Java experiments (all in `rustprobe/evwork/`, opt jar) that were used to pin down edge
behaviour:

| case | chrom.sizes | input | observed footer |
|---|---|---|---|
| B | `chrA 100`, `chrB 200000`; contacts on both | `nv = 200`, facs `{(1, 0.0), (2, 2.000000000000001)}` |
| C | `chrC 100000`, `chrD 100000`; **inter**-chromosomal contacts only | `nEV = 1`, `nv = 0`, `nChrScaleFactors = 0` |
| D | `chrA 200000`; one pair with score `0.0` | `facs = {(1, NaN)}` → `0x7ff8000000000000` |
| E | `chrA 100`; intra-chromosomal contacts | `nv = 0`, `facs = {(1, 0.0)}` |
| A/B | 0.1-score 9-column input | opt jar md5 ≠ stock jar md5; 1.0-score input ⇒ opt md5 == stock md5 |
