# Rust reimplementation spec: `juicer_tools pre` (Juicebox/Juicer Tools 1.22, DEFAULT = WITH normalization)

Reference output: `sample/newjuicerpart2go.hic`, md5 `e7385b2505ddc574c945276012e2fe63`.
Header says `software = "Juicer Tools Version 1.22.01"` (`HiCGlobals.versionNum = "1.22.01"`), version 8.
40 normalization EV vectors, 280 norm-vector index entries, 10 NONE EVs, 29 master-index entries.

All Java references below are to `Juicebox-1.22/src/...` unless noted.

---

## 0. EMPIRICAL VERIFICATION (what is proven bit-exact)

I built a Python/numpy model of the Java norm code (reading contact records straight out of the finished
`.hic`) and compared with the stored vectors, using **float64 equality** (NaN-aware). Results:

| thing | chr / resolution | result |
|---|---|---|
| VC vector | 7@1000, 7@2500000, 3@10000, 3@1000, 5@5000, 4@1000, 1@1000, 1@2500000 | 0 mismatches |
| VC_SQRT vector | 7@1000, 3@10000, 1@2500000 | 0 mismatches |
| KR vector | 7@1000, 3@10000, 6@1000, 1@50000, 4@5000, 3@1000, 1@1000 | 0 mismatches (incl. the `rowsTossed` 2-iteration path) |
| SCALE vector | 7@1000, 3@10000, 3@1000, 1@1000 | 0 mismatches (up to 20 MMBA iterations) |
| VC EV (density + all chrScaleFactors) | BP 10000, BP 2500000 (whole genome, all 7 chromosomes) | 0 mismatches |
| VC_SQRT EV, KR EV, SCALE EV (density + scaleFactors) | BP 10000 | 0 mismatches |
| **counterproof**: ascending block order instead of Java `HashMap` order | VC EV @BP10000 | **2955/3042 mismatches, max |Δ| 4.96e-13, all 7 scale factors differ** |

`getOffset(percent>0)` (i.e. `StatUtils.percentile`) is **never reached for this file**: `computeKRNormVector`
never returned `null`, and `iteration` never reached 5 (max observed: 2 iterations at 5 chromosome/resolutions:
1@50000, 1@1000, 3@1000, 4@5000, 6@1000). `computeKR` never returned all-NaN. Both still need to exist in a
general implementation.

Scripts: `rustprobe/verify_kr.py`, `rustprobe/verify_scale.py`, `rustprobe/verify_ev.py`,
`rustprobe/verify_vcsq.py`, `rustprobe/check_kr_nan.py`, `rustprobe/dump_footer.py`.

---

## 1. CLI `pre`

### 1.1 Dispatch
`HiCTools.main` -> `CLTFactory.getCLTCommand`: `cmd.equals("pre") -> new PreProcessing()`.
`PreProcessing extends CommandLineParser` support class and uses the **base** `CommandLineParser`
(NOT `CommandLineParserForJuicer`), so `isJuicerCommand("pre") == false` — i.e. **no `-n`-style defaults are
injected by the juicer parser**, and the positional-argument layout is exactly
`pre [options] <infile> <outfile> <genomeID>` (args[0]="pre", args[1]=infile, args[2]=outfile, args[3]=genomeID).

### 1.2 Options and defaults that matter (from `clt/CommandLineParser.java`)
`optionToInt(null) = 0`, `optionToBoolean(null) = false`, `optionToString(null) = null`,
`optionToDouble(null) = -1`, `optionToLong(null) = 0`, `optionToStringList/Set(null) = null`.

| flag | default | effect on default `pre` |
|---|---|---|
| `<infile>` `<outfile>` `<genomeID>` | required | positional; `args[3]` = genomeID, missing -> "No genome ID given" + usage exit |
| `-n/--no_normalization` | false | **false** -> run `NormalizationVectorUpdater` (our target). true -> skip it, print "Done creating .hic file. Normalization not calculated due to -n flag." and "To run normalization, run: juicebox addNorm <hicfile>" |
| `-k/--normalization` | null -> `NormalizationHandler.getDefaultSetForHiCFileBuilding()` = **`[VC, VC_SQRT, KR, SCALE]`** in that order | norm types |
| `-w/--genomewide` | 0 | `genomeWideLowestResolutionAllowed`; only triggers GW norms when >= 10000. 0 -> `GenomeWideNormalizationVectorUpdater` is a no-op |
| `-F/--no_fragment-normalization` | false | `noFrag`; skips FRAG zooms (none here) |
| `-j/--threads` | 0 | `numThreads>0` -> that; `<0` -> `availableProcessors()`; `0` -> **1**. 1 -> plain `Preprocessor` (our target). else `MultithreadedPreprocessor` |
| `-m/--min-count` | 0 | `countThreshold` |
| `-q/--mapq` | 0 | `mapqThreshold` |
| `-d/--diagonals` | false | intra only |
| `-x/--remove-memory-cache` | false | not consumed by `PreProcessing` at all |
| `-p/--pearsons-all-resolutions` | false | not consumed by `PreProcessing` |
| `-z/--scale` | -1 -> **1.0** | `hicFileScalingFactor` ctor arg |
| `-c/--chromosomes` | null | `Set<String>`; null = all |
| `-r/--resolutions` | null | `setResolutions` (matrix resolutions, not norm thresholds) |
| `-t/--tmpdir` `-s/--statistics` `-g/--graphs` `-f/--restriction-fragment-site-file` `-e/--expected-vector-file` `-i/--mndindex` `--frag-site-maps` | null | not used in default run |
| `--randomize_position` `--skip-intra-frag` | false | |
| `-a/--alignment` | 0 -> `null` | 1..5 -> INNER/OUTER/LL/RR/TANDEM |
| `--random-seed` | 0 | `setPositionRandomizerSeed(0)` always called; irrelevant without `-f` |

There is **no default `-j` > 1 and no parallel reduction** in the norm pass for the default invocation.
`-k` list order is preserved (`optionToStringList` -> `new ArrayList<>(Arrays.asList(split(",")))`), but the
build order is fixed by the code (VC, VC_SQRT, KR, SCALE), independent of `-k` order.

### 1.3 genome id + chromosome sizes (`PreProcessing.readArguments` + `HiCFileTools.loadChromosomes`)
```java
genomeId = args[3];                                  // no cleaning, used verbatim
ChromosomeHandler chromHandler = HiCFileTools.loadChromosomes(genomeId);
```
`loadChromosomes(idOrFile)`:
1. `is = ChromosomeSizes.class.getResourceAsStream(idOrFile + ".chrom.sizes")` — a classpath lookup of known
   genome ids (e.g. `hg19`, `mm10`).
2. if null: `new File(idOrFile)`; if it exists -> `FileInputStream`; else error + `System.exit(35)`.
3. parse: `Pattern.compile("\\s+")`; keep only lines with **exactly 2 tokens** (name, length), else print
   `"Skipping " + line`; index counter starts at 1, `chromosomes.add(idx++, new Chromosome(idx, name, len))`;
   `chromosomes.get(0)` is left `null`.
4. `return new ChromosomeHandler(chromosomes, idOrFile, false)` — `inferID=false`, so
   **`genomeID` = the raw 4th CLI argument**; `inferGenomeId()` is NOT used.

`ChromosomeHandler` (inferID=false, createAllChr=true) then:
* `genomeLength = sum of non-null chromosome lengths` (long);
* `chromosomes.set(0, new Chromosome(0, cleanUpName("All"), (int)(genomeLength/1000)))` -> `"All"`, length
  = total/1000 (integer division). For the reference: `All` = 119667.
* `cleanUpName` only modifies names when `genomeID.equalsIgnoreCase("hg19")||("hg38")` (lowercase, strip
  "chr", uppercase). Otherwise names are used **verbatim**. In the reference the 4th arg was
  `../../Arabidopsis_thaliana.TAIR10.dna.toplevel.chr.fa.len`, which does not match hg19/hg38, so names are raw.
* `chromosomesArray` = indices 0..N ("All" + chroms); `chromosomeArrayWithoutAllByAll()` = 1..N.

### 1.4 Constructor mapping (`PreProcessing.readArguments`/`run`)
```java
double hicFileScalingFactor = parser.getScalingOption();          // 1.0
if (numCPUThreads == 1) preprocessor = new Preprocessor(new File(outputFile), genomeId, chromHandler, hicFileScalingFactor);
preprocessor.setIncludedChromosomes(null); setCountThreshold(0); setMapqThreshold(0); setDiagonalsOnly(false);
setFragmentFile(null); setExpectedVectorFile(null); setTmpdir(null); setStatisticsFile(null); setGraphFile(null);
setGenome(parser.getGenomeOption());   // -y, null by default -> no override
setResolutions(null); setAlignmentFilter(null); setRandomizePosition(false);
setPositionRandomizerSeed(0); setRandomizeFragMaps(null); setThrowOutIntraFragOption(false);
noNorm = false; genomeWide = 0; noFragNorm = false;
normalizationTypes = [VC, VC_SQRT, KR, SCALE];

preprocessor.preprocess(inputFile, outputFile, outputFile, null);           // header+body+footer(v5 part)
if (!noNorm) {
    Map<NormalizationType,Integer> resolutionsToBuildTo = AddNorm.defaultHashMapForResToBuildTo(normalizationTypes);
    // -> {VC:0, VC_SQRT:0, KR:0, SCALE:0};
    new NormalizationVectorUpdater().updateHicFile(outputFile, normalizationTypes, resolutionsToBuildTo, genomeWide, noFragNorm);
}
```
`setGenome(genomeOption)`: only if `-y` is given; it re-loads a chromosome handler by that id. Default null ->
no change.

---

## 2. `.hic` v8 header written by the preprocess pass (`Preprocessor.writeHeader`, `VERSION=8`)

Little-endian throughout. `BufferedByteWriter` = LE, `putNullTerminatedString` = platform-default-charset bytes
+ `0x00` (all strings here are ASCII).

```
offset 0 : 4 bytes: 'H','I','C', 0x00
offset 4 : int32  version = 8
offset 8 : int64  masterIndexPosition    <-- placeholder 0, patched at the end by updateMasterIndex()
           char*  genomeId                       (verbatim 4th CLI arg)
           int32  nAttributes
           for each attribute: char* key, char* value
             keys/order: "software"      -> "Juicer Tools Version 1.22.01"
                         [ "statistics"  -> stats.toString()   if -s ]   (absent by default)
                         [ "graphs"      -> graphs.toString()  if -g ]   (absent by default)
                         "hicFileScalingFactor" -> new StringBuilder().append(1.0).toString() == "1.0"
                         "nviIndex"     -> "0000000000000000"   <-- literal placeholder, NEVER updated
                         "nviLength"    -> "0000000000000000"   <-- literal placeholder, NEVER updated
             (default nAttributes = 4)
           int32  nChrs                           (8: "All" + 7)
           for each: char* name, int32 length     ("All" first, length = total/1000)
           int32  nBpRes = 10
           int32[10] bpBinSizes = {2500000,1000000,500000,250000,100000,50000,25000,10000,5000,1000}
           int32  nFragRes = 0                    (no -f)
           [ fragment sites if nFragRes>0 ]
```
Note `nviIndex`/`nviLength` stay `"0000000000000000"` because the updater that would set them
(`Preprocessor.updateNormVectorIndexInfo`) is commented out; the real norm-vector locations are only reachable
through the footer written by `NormVectorUpdater`. This is exactly what the reference file shows.

Body: `writeBody` writes `computeWholeGenomeMatrix(inputFile)` first (`"0_0"`), then the pairs in input-file
order, each matrix = `int32 chr1Idx, int32 chr2Idx, int32 numResolutions, zoom headers..., block index...,
deflate blocks...`; `matrixPositions` is a `LinkedHashMap` so the master index is in write order.
`masterIndexPosition = current written count` after the body.

---

## 3. Footer layout — EXACT

Let `MIP` = masterIndexPosition (int64 at header offset 8), `L` = the int32 written immediately at `MIP`,
and `NFP = MIP + L + 4` (this is `DatasetReaderV2.getNormFilePosition()` = `masterIndexPos + nBytes + 4`).

```
MIP   : int32 L
MIP+4 : [ the "v5 footer buffer", exactly L bytes ]           <-- written by Preprocessor.writeFooter
          int32 nEntries  (master index; 29 here)
          nEntries * { char* key ; int64 position ; int32 sizeInBytes }
          int32 nExpectedValues  (NONE EVs; 10 here, one per BP bin size 2500000..1000)
          nExpectedValues * {
              char* unit                 // "BP"
              int32 binSize
              int32 nValues
              double[nValues]            // densityAvg
              int32 nNormalizationFactors                    // chr indices WITH DATA, ascending 1..7
              nNormalizationFactors * { int32 chrIdx ; double factor }
          }
        (len(bytes) is written as the preceding int32)
NFP   : int32 nNormEVs   (40 here)                            <-- written by the norm pass (overwrite from NFP on)
        nNormEVs * {                                          // order: zoom-major, then type VC,VC_SQRT,KR,SCALE
              char* type                 // "VC" | "VC_SQRT" | "KR" | "SCALE"
              char* unit                 // "BP"
              int32 binSize
              int32 nValues              // == maxNumBins (see §5)
              double[nValues]            // densityAvg from the *scaled* norm vector
              int32 nNormalizationFactors                        // chromosomes with data, ascending 1..7
              nNormalizationFactors * { int32 chrIdx ; double factor }
        }
        int32 nNormIndexEntries  (280 here)
        nNormIndexEntries * {                                 // order: zoom-major, chr ascending 1..7, type VC,VC_SQRT,KR,SCALE
              char* type
              int32 chrIdx
              char* unit
              int32 resolution
              int64 position          // ABSOLUTE file offset = NFP + sizeOf(index) + relative offset in blob
              int32 sizeInBytes       // == 4 + 8*nValues
        }
        [ raw blob: for each index entry in the same order, int32 nValues + double[nValues] ]
EOF
```
Key point: `NormVectorUpdater.writeNormsToBuffer` first serialises the index into a temp buffer to learn its
byte length, adds `raf.getChannel().position()` (= NFP) to every `entry.position`, then writes the index and
the blob. `entry.position` was accumulated as `normVectorBuffer.bytesWritten()` before each vector
(`NormalizationVectorUpdater/NormVectorUpdater.updateNormVectorIndexWithVector`) — i.e. it is the offset of the
vector *within the blob*, later rebased to an absolute file offset.

Ordering proofs:
* NONE EV order = `LinkedHashMap` insertion order in `Preprocessor.preprocess` (`"BP_"+bBinSize` for each
  `bpBinSizes` entry, in array order), NOT the order matrices were written. So 2500000 first.
* norm EV order = order of `List<ExpectedValueCalculation> expectedValueCalculations` (an `ArrayList`), filled
  per zoom with VC, VC_SQRT, KR, SCALE (`NormalizationVectorUpdater.updateHicFile` lines 155-166).
* zoom order = `ds.getAllPossibleResolutions()` = `bpZooms` (header order) then `fragZooms`.
* norm index order = the order vectors were appended in `updateHicFile`: for each zoom, for each chromosome in
  `getChromosomeArrayWithoutAllByAll()` (ascending index), VC then VC_SQRT (both written inside
  `buildVCOrVCSQRT`), then KR, then SCALE.
* `normVectorIndexEntries` is a plain `ArrayList`, so insertion order == write order.

---

## 4. The default normalization pipeline (`NormalizationVectorUpdater.updateHicFile`)

```java
minResolution = min(values of resolutionsToBuildTo)          // 0
reader = new DatasetReaderV2(path); ds = reader.read();      // re-reads the file we just wrote
resolutions = ds.getAllPossibleResolutions();                // bpZooms then fragZooms
reEvaluateWhichIntraNormsToBuild(normalizationTypes);        // weShouldBuildVC/VCSqrt/KR/Scale
for (zoom : resolutions) {
    if (zoom.binSize < minResolution) { skip; }              // never with 0
    if (noFrag && zoom.unit == FRAG) continue;
    if (zoom.unit == BP && zoom.binSize >= genomeWide)       // genomeWide==0 -> true, but
        GenomeWideNormalizationVectorUpdater....             //   ...see below: no-op for VC/VCSQRT/KR/SCALE
    evVC, evVCSqrt, evKR, evSCALE = new ExpectedValueCalculation(chromosomeHandler, zoom.binSize, null, TYPE);
    for (chr : chromosomeHandler.getChromosomeArrayWithoutAllByAll()) {   // chr 1..N ascending
        zd = HiCFileTools.getMatrixZoomData(ds, chr, chr, zoom);  if (zd == null) continue;
        nc = new NormalizationCalculations(zd);
        if (!nc.isEnoughMemory()) { warn; continue; }        // count*1000 < Runtime.maxMemory()
        if (weShouldBuildVC || weShouldBuildVCSqrt) buildVCOrVCSQRT(...);
        if (weShouldBuildKR)  buildKR(...);
        if (weShouldBuildScale) buildScale(...);
    }
    // hasData() == !chromosomeCounts.isEmpty(); default types only -> genome-wide map stays empty
    if (weShouldBuildVC && evVC.hasData()) expectedValueCalculations.add(evVC);
    ... same for VC_SQRT, KR, SCALE ...
}
writeNormsToUpdateFile(reader, path, true, expectedValueCalculations, null, normVectorIndices, normVectorBuffer,
                       "Finished writing norms");
```
* `isEnoughMemory()` = `zd.getNumberOfContactRecords()*1000 < Runtime.getRuntime().maxMemory()`; if false the
  chromosome is skipped ENTIRELY (no VC/VCSQRT/KR/SCALE vectors, no EV contributions). Nothing was skipped for
  the reference (all 70 chromosome/resolution vectors of each type are present).
* `GenomeWideNormalizationVectorUpdater.updateHicFileForGWfromPreAddNormOnly` with `genomeWideLowestResolutionAllowed=0`:
  it iterates zooms with `binSize >= 0` but its inner filter is `if (genomeWideResolution==0 && zoom.unit==FRAG) continue;`
  and `isGenomeWideNorm(type)` is false for VC/VC_SQRT/KR/SCALE, so it writes nothing and leaves
  `expectedValueCalculations`/`normVectorIndex`/`normVectorBuffer` untouched. Treat as a no-op for the default case.
* `failureSetKR`/`failureSetMMBA`/`failureSetKR` are instance fields that persist across zooms (coarse->fine), so
  a failure at a coarse resolution suppresses that chromosome+type at all finer resolutions. Not exercised here
  (`computeKRNormVector` never returned null; `FinalScale` never returns null).
* `buildVCOrVCSQRT` ALWAYS calls `nc.computeVC()` (even if only VC_SQRT is configured), then
  `vcSqrt[i] = Math.sqrt(vc[i])` only if needed; VC is written before VC_SQRT.

### 4.0 Contact-record iteration order — THE #1 byte-identity risk
All of VC/KR/SCALE/EV iterate `zd.getContactRecordList()`, which is `ContactRecordIterator` order:
1. `DatasetReaderV2.getBlockNumbers(zd)` = `new ArrayList<>(blockIndex.keySet())` where
   `blockIndex` is a **`HashMap<Integer,IndexEntry>`** built by `new HashMap<>(nBlocks)` and filled by
   `.put(blockNumber, ...)` for `b = 0..nBlocks-1` in the order the block numbers appear in the zoom header
   (which is ascending block number, as written by `MatrixZoomDataPP`). So block iteration is **Java HashMap
   bucket order, not ascending**.
2. within a block, the records in the order they were decoded (= stored order; for type 1 dense blocks this is
   row-major y-then-x, for type 2 sparse blocks ascending linear index = y-then-x).

Java 8 `HashMap` order rule (reproduce exactly):
```
cap = tableSizeFor(nBlocks)              // smallest power of two >= max(1,nBlocks)
while (nBlocks > (int)(cap * 0.75f)) cap *= 2
order = stable_sort_by(keys, k -> (k ^ (k >>> 16)) & (cap - 1))    // stable = insertion order within bucket
```
`tableSizeFor(c) = 1 if c<=0 else (1 << (32 - nlz(c-1)))`.

Observed non-ascending matrices in the reference (block numbers in iteration order):
* chr3 BP 10000, nblocks 6, cap 8: `[0,8,3,4,6,7]`
* chr5 BP 10000, nblocks 6, cap 8: `[0,8,3,4,6,7]`
* chr5 BP 5000, nblocks 21, cap 32: `[0,32,33,34,35,6,7,12,13,14,18,19,20,21,24,25,26,27,28,30,31]`
* chr3 BP 1000, nblocks 300, cap 512 (maxkey 575)
* chr4 BP 1000, nblocks 190, cap 256 (maxkey 360)
* chr5 BP 1000, nblocks 378, cap 512 (maxkey 728)
All other 24 matrices happen to already be ascending. Full orders are reproducible with the rule above
(`rustprobe/` has the dumper).

`TotSize` (`NormalizationCalculations.totSize`) = `zd.getXGridAxis().getBinCount()` =
`blockBinCount * blockColumnCount` (v8: `correctedBinCount = blockBinCount`; the <v8 correction is skipped).
This INCLUDES trailing padding bins with no data. VC/VC_SQRT vectors are `totSize` long; `nValues` of the
corresponding EV is NOT totSize (see §5).

### 4.1 VC (`buildVCOrVCSQRT` -> `computeVC`)
`computeVC` = `getOffset`-style row sums of the raw counts (`float` widened to `double`):
```
rowsums[i] = 0 (double)
for each record (x,y,counts as float->double) in contact-list order:
    rowsums[x] += counts
    if (x != y) rowsums[y] += counts
```
Then `updateExpectedValueCalculationForChr(chrIdx, nc, vc, VC, zoom, zd, evVC, ...)`:
```java
double factor = nc.getSumFactor(vec);                  // §4.5
for (i) vec[i] = vec[i] * factor;                       // in place
updateNormVectorIndexWithVector(...)                    // int32 vec.length + doubles
ev.addDistancesFromIterator(chrIdx, zd.getContactRecordList(), vec);   // §5
```
Note: zero entries stay 0.0 (not NaN) in VC/VC_SQRT.

### 4.2 VC_SQRT
`vcSqrt[i] = Math.sqrt(vc[i])` on the **pre-sum-factor** VC vector, then the same
`updateExpectedValueCalculationForChr` (own `getSumFactor`, own index entry & EV).

### 4.3 KR (`computeKR`, `computeKRNormVector`)
Entry point:
```java
double[] computeKR() {
    boolean recalculate = true;
    int[] offset = getOffset(0);
    double[] kr = null;
    int iteration = 1;
    while (recalculate && iteration <= 6) {
        int newSize = count of offset[i] != -1;
        double[] x0 = new double[newSize]; Arrays.fill(x0, 1);
        x0 = computeKRNormVector(offset, contactRecords, 0.000001, x0, 0.1);
        recalculate = false;
        if (x0 == null || iteration == 5) {
            recalculate = true;
            offset = (iteration < 5) ? getOffset(iteration) : getOffset(10);
        } else {
            kr = new double[totSize]; int krIndex = 0;
            for (int offset1 : offset) kr[krIndex++] = (offset1 == -1) ? Double.NaN : (1.0 / x0[offset1]);
            double mySum = getSumFactor(kr);
            int index = 0;
            for (int i = 0; i < kr.length; i++) {
                if (kr[i] * mySum < 0.01) { offset[i] = -1; rowsTossed++; recalculate = true; }
                else { if (offset[i] != -1) offset[i] = index++; }
            }
        }
        iteration++;
    }
    if (iteration > 6 && recalculate) { kr = new double[totSize]; Arrays.fill(kr, Double.NaN); }
    return kr;   // NOTE: never null in practice (buildKR's null check is dead code)
}
```
`getOffset(percent)`:
```java
double[] rowSums; // same accumulation as computeVC
double thresh = 0;
if (percent > 0) {
    int j = number of rowSums[i] != 0;
    double[] posRowSums = those values, in index order;
    thresh = StatUtils.percentile(posRowSums, percent);      // commons-math3 3.6.1, LEGACY estimation
}
int[] offset; int index = 0;
for (i) offset[i] = (rowSums[i] <= thresh) ? -1 : index++;
```
commons-math3-3.6.1 `StatUtils.percentile(values,p)` uses `Percentile` with
`EstimationType.LEGACY`, i.e. (verified by calling the real jar): sort ascending, `n=len`,
`pos = p*(n+1)/100`; if `pos<1` -> `v[0]`; if `pos>=n` -> `v[n-1]`; else
`f=floor(pos)`, `d=pos-f`, result `v[f-1] + d*(v[f]-v[f-1])`. **Not exercised for this file** (only `getOffset(0)`).

`computeKRNormVector(offset, records, tol=1e-6, x0, delta=0.1)` — verbatim structure (all `double`):
```java
int n = x0.length;  e[] = 1;
g = 0.9; etamax = 0.1; eta = etamax;
rt = Math.pow(tol,2);
v = sparseMultiplyFromContactRecords(offset, records, x0);
rk[i] = 1 - (v[i]*x0[i])  (also v[i]*=x0[i]);
rho_km1 = sum(rk[i]*rk[i]);   rout = rho_km1; rold = rout; MVP = 0; not_changing = 0;
while (rout > rt && not_changing < 100) {
    k = 0; y[]=e; ynew,Z,p,w = 0; rho_km2 = rho_km1;
    innertol = Math.max(Math.pow(eta,2)*rout, rt);
    while (rho_km1 > innertol) {
        k++;
        if (k==1) { rho_km1 = 0;
            for i: Z[i] = rk[i]/v[i]; p[i] = Z[i]; rho_km1 += rk[i]*Z[i]; }
        else { beta = rho_km1/rho_km2; for i: p[i] = Z[i] + beta*p[i]; }
        for i: tmp[i] = x0[i]*p[i];
        tmp = sparseMultiplyFromContactRecords(offset, records, tmp);
        alpha = 0;
        for i: w[i] = x0[i]*tmp[i] + v[i]*p[i]; alpha += p[i]*w[i];
        alpha = rho_km1/alpha;
        minynew = MIN_VALUE;
        for i: ynew[i] = y[i] + alpha*p[i]; if (ynew[i] < minynew) minynew = ynew[i];
        if (minynew <= delta) {
            if (delta == 0) break;
            gamma = Double.MAX_VALUE;
            for i: if (alpha*p[i] < 0 && (delta-y[i])/(alpha*p[i]) < gamma) gamma = (delta-y[i])/(alpha*p[i]);
            for i: y[i] = y[i] + gamma*alpha*p[i];
            break;
        }
        rho_km2 = rho_km1; rho_km1 = 0;
        for i: y[i] = ynew[i]; rk[i] = rk[i] - alpha*w[i]; Z[i] = rk[i]/v[i]; rho_km1 += rk[i]*Z[i];
    }
    for i: x0[i] = x0[i]*y[i];
    v = sparseMultiplyFromContactRecords(offset, records, x0);
    rho_km1 = 0;
    for i: v[i] = v[i]*x0[i]; rk[i] = 1 - v[i]; rho_km1 += rk[i]*rk[i];
    if (Math.abs(rho_km1 - rout) < 0.000001 || Double.isInfinite(rho_km1)) not_changing++;
    rout = rho_km1;  MVP += k + 1;
    rat = rout/rold; rold = rout; r_norm = Math.sqrt(rout); eta_o = eta; eta = g*rat;
    if (g*Math.pow(eta_o,2) > 0.1) eta = Math.max(eta, g*Math.pow(eta_o,2));
    eta = Math.max(Math.min(eta, etamax), 0.5*tol/r_norm);
}
if (not_changing >= 100) return null;
return x0;
```
`sparseMultiplyFromContactRecords(offset, records, vector)` — **order matters**: one pass over the records in
contact-list order, and within one record the `result[row]` add precedes the `result[col]` add:
```java
double[] result = new double[vector.length];
for (record : records in order) {
    int row = offset[cr.binX], col = offset[cr.binY]; float value = cr.counts;
    if (row != -1 && col != -1) {
        result[row] += vector[col] * value;
        if (row != col) result[col] += vector[row] * value;
    }
}
```
(`vector[col]*value`: `value` is a `float` widened exactly to `double`.)
`buildKR` then calls `updateExpectedValueCalculationForChr(chrIdx, nc, kr, KR, ...)` (in-place `*getSumFactor(kr)`,
index entry, EV). Note `getSumFactor` skips NaN entries (`isValidNormValue`), so the scaling factor is computed
over the surviving rows only.

### 4.4 SCALE (`ZeroScale.mmbaScaleToVector` -> `final2.FinalScale.scaleToTargetVector` -> `normalizeVectorByScaleFactor`)
`nc.computeMMBA()`: `tempTargetVector = all ones; return ZeroScale.mmbaScaleToVector(contactRecords, tempTargetVector)`.

`FinalScale` constants (note **`float`** literals):
```java
tol=.0005f; percentLowRowSumExcluded=.0001f; dp=percentLowRowSumExcluded/2; percentZValsToIgnore=0; dp1=0;
tolerance=.0005f; maxIter=100; totalIterations=3*maxIter; minErrorThreshold=.02f; OFFSET=.5f;
zerodiag=false; removeZerosOnDiag=false;  // -> `bad` starts all-zero, `bad1` derived from one/z
```
`scaleToTargetVector(records, targetVectorInitial)` (k = totSize, all double except the two local
`float` percentages):
1. `zTargetVector = clone(target)` (all 1.0). Collect strictly positive, non-NaN values into `zz[0..l)`, sort
   ascending (`Arrays.sort(double[])`). `zlind=(int)Math.max(0, l*pctZ+OFFSET)`,
   `zhind=(int)Math.min(l-1, l*(1.0-pctZ)+OFFSET)`, `zLow=zz[zlind]`, `zHigh=zz[zhind]` — **float arithmetic
   then truncating cast**.
2. `for p: if (z>0 && (z<zLow || z>zHigh)) z = NaN;`
3. `one[p]=0 where z==0` (never for MMBA), `bad[]=0` (removeZerosOnDiag false).
4. `numNonZero[x]++` and `numNonZero[y]++` if x!=y, over all records.
5. `r0` = sorted `numNonZero` values that are `>0` (length n0). `rlind=(int)Math.max(0, n0*pctLow+OFFSET)`;
   `low = r0[rlind]` (double).
6. `for p: if ((numNonZero[p] < low && z[p] > 0) || isNaN(z[p])) { bad[p]=1; z[p]=1.0; }`
7. `row = sparseMultiplyGetRowSums(one)`; `rowBackup = row.clone()`;
   `dr=dc=one=1-bad`; then `one[p]=0 where z[p]==0`; `bad1[p] = (int)(1-one[p])`; `current=dr`.
8. Iterate (`ber=10*(1+tolerance)`, `err=ber`, `iter=0`, `allItersI=0`, `nerr=0`):
```
while ((ber > tolerance || err > 5*tolerance) && iter < maxIter && allItersI < totalIterations
       && pctLow <= 0.2 && pctZ <= 0.1) {
    iter++; allItersI++; fail = 1;
    for p: if (bad1[p]==1) row[p] = 1.0;
    for p: s[p] = z[p]/row[p];
    for p: dr[p] *= s[p];
    col = sparseMultiplyGetRowSums(dr);  for p: col[p] *= dc[p];
    for p: if (bad1[p]==1) col[p] = 1.0;
    for p: s[p] = z[p]/col[p];
    for p: dc[p] *= s[p];
    row = sparseMultiplyGetRowSums(dc);  for p: row[p] *= dr[p];
    for p: calc[p] = Math.sqrt(dr[p]*dc[p]);
    ber = max over p with bad1[p]!=1 of |calc[p]-current[p]|;
    reportErrorForIteration[allItersI-1] = ber; numItersForAllIterations[allItersI-1] = iter;
    if (iter % 10 == 0) {
        col = sparseMultiplyGetRowSums(calc);
        err = max over p with bad1[p]!=1 of |col[p]*calc[p] - z[p]|;
        errors[nerr++] = err;
    }
    current = calc.clone();
    if ((ber < tolerance) && (nerr < 2 || (nerr>=2 && errors[nerr-1] < 0.5*errors[nerr-2]))) continue;
    if (iter > 5) {
        for (p=1..5) if (reportErrorForIteration[allItersI-p]*(1.0+minErrorThreshold) < reportErrorForIteration[allItersI-p-1]) fail = 0;
        if (nerr>=2 && errors[nerr-1] > 0.75*errors[nerr-2]) fail = 1;
        if (iter >= maxIter) fail = 1;
        if (fail == 1) {
            pctLow += dp; pctZ += dp1; nerr = 0;          // float += float
            rlind = (int)Math.max(0, n0*pctLow+OFFSET); low = r0[rlind];
            zlind = (int)Math.max(0, l*pctZ+OFFSET);
            zhind = (int)Math.min(l-1, l*(1.0-pctZ)+OFFSET);
            zLow = zz[zlind]; zHigh = zz[zhind];
            for p: if (z[p]>0 && (z[p]<zLow || z[p]>zHigh)) z[p] = NaN;
            for p: if ((numNonZero[p]<low && z[p]>0) || isNaN(z[p])) { bad[p]=1; bad1[p]=1; one[p]=0; z[p]=1.0; }
            ber = 10.0*(1.0+tol); err = 10.0*(1.0+tol);
            if (reportErrorForIteration[allItersI-1] > reportErrorForIteration[allItersI-6]) {
                for p: dr[p] = 1 - bad[p];
                dc = dr.clone(); one = dr.clone(); current = dr.clone(); row = rowBackup.clone();
            } else {
                for p: dr[p] *= (1-bad[p]);
                for p: dc[p] *= (1-bad[p]);
            }
            iter = 0;
        }
    }
}
if (iter % 10 == 0) { col = sparseMultiplyGetRowSums(calc); err = max ... }    // final error
reportErrorForIteration[allItersI+1]=ber; reportErrorForIteration[allItersI+2]=err;
for p: if (bad[p]==1) calc[p] = NaN;
return calc;   // never null
```
`sparseMultiplyGetRowSums(records, vector, k)` — note: **no `x!=y` guard, diagonal counts are halved**:
```java
float counts = cr.getCounts(); if (x == y) counts *= 0.5f;      // float*float, exact here
sumVector[x] += counts * vector[y];
sumVector[y] += counts * vector[x];
```
Then `normalizeVectorByScaleFactor(newNormVector, records)`:
```java
for k: newNormVector[k] = (newNormVector[k] <= 0 || isNaN) ? NaN : 1/newNormVector[k];
double normalizedSumTotal = 0, sumTotal = 0;
for (record) { x,y,counts(float);
    if (!isNaN(nv[x]) && !isNaN(nv[y])) {
        double normalizedValue = counts / (nv[x]*nv[y]);
        normalizedSumTotal += normalizedValue; sumTotal += counts;
        if (x != y) { normalizedSumTotal += normalizedValue; sumTotal += counts; }
    } }
double scaleFactor = Math.sqrt(normalizedSumTotal/sumTotal);
for k: if (!isNaN(nv[k])) nv[k] = scaleFactor * nv[k];
```
`buildScale` then calls `updateExpectedValueCalculationForChr(..., SCALE, ...)` — i.e. the SCALE vector gets
`getSumFactor` again (a second global rescale), and feeds `evSCALE`.

### 4.5 `getSumFactor` / `getNormMatrixSumFactor` (used by VC, VC_SQRT, KR, SCALE after their own scaling)
```java
public double getSumFactor(double[] norm) {
    Double[] sums = getNormMatrixSumFactor(norm);
    return Math.sqrt(sums[0]/sums[1]);
}
private Double[] getNormMatrixSumFactor(double[] norm) {
    double norm_sum = 0, matrix_sum = 0;
    for (record in contact-list order) {  x=binX, y=binY, value=counts(float);
        if (!isNaN(norm[x]) && !isNaN(norm[y]) && norm[x] > 0 && norm[y] > 0) {
            if (x == y) { norm_sum += value/(norm[x]*norm[y]); matrix_sum += value; }
            else        { norm_sum += 2*value/(norm[x]*norm[y]); matrix_sum += 2*value; }
        } }
    return {norm_sum, matrix_sum};
}
```
`isValidNormValue(v) = v > 0 && !Double.isNaN(v)` (`NormVectorUpdater`).
Sequential accumulation order over records is significant here (it consumes products/quotients).

### 4.6 Which chromosomes get vectors/EV contributions
Only intra-chromosomal matrices (`chr1Idx == chr2Idx`), for chromosomes 1..N (never `All`). A chromosome with
`zd == null` (no matrix) is skipped. All 7 chromosomes x 10 BP resolutions have all 4 vectors here.

---

## 5. Expected-value vectors: exact formula (`ExpectedValueCalculation`)

Construction (`ExpectedValueCalculation(chromosomeHandler, gridSize=binSize, fragmentCountMap=null, type)`):
```java
for (chr : chromosomes without All) { chromosomesMap.put(chr.getIndex(), chr);
    maxLen = max(maxLen, chr.getLength()); }          // isFrag=false
numberOfBins = (int)(maxLen / gridSize) + 1;
actualDistances = new double[numberOfBins];            // zeroed
```
`chromosomesMap` and `chromosomeCounts` and `chrScaleFactors` are `ConcurrentHashMap<Integer,...>`; for
contiguous keys 1..7 with default capacity 16 the iteration order is **ascending 1..7** (verified; any
Rust implementation can just iterate 1..N ascending).

`addDistancesFromIterator(chrIdx, records, vector)` (called once per chromosome, right after the vector is
written and scaled):
```java
for (record in contact-list order) { x,y,counts(float);
    if (isValidNormValue(vector[x]) & isValidNormValue(vector[y])) {   // bitwise &, same value as &&
        addDistance(chrIdx, x, y, counts / (vector[x]*vector[y]));
    } }
```
`addDistance`:
```java
if (isNaN(weight)) return;
Chromosome chr = chromosomesMap.get(chrIdx); if (chr == null) return;
Double count = chromosomeCounts.get(chrIdx);
chromosomeCounts.put(chrIdx, count == null ? weight : count + weight);
actualDistances[Math.abs(bin1-bin2)] += weight;
```
`hasData() = !chromosomeCounts.isEmpty()`.

`computeDensity()` (called once per EV at write time, verbatim algorithm):
```java
double[] possibleDistances = new double[numberOfBins];
for (chr : chromosomesMap.values()) {                     // ascending 1..7
    if (chr == null || !chromosomeCounts.containsKey(chr.getIndex())) continue;
    int len = chr.getLength();
    int nChrBins = len / gridSize;
    maxNumBins = Math.max(maxNumBins, nChrBins);           // field, monotone across calls
    for (i = 0; i < nChrBins; i++) possibleDistances[i] += (nChrBins - i);
}
densityAvg = new double[maxNumBins];
double numSum = actualDistances[0], denSum = possibleDistances[0];
int bound1 = 0, bound2 = 0;
for (ii = 0; ii < maxNumBins; ii++) {
    if (numSum < 400) {
        while (numSum < 400 && bound2 < maxNumBins) { bound2++; numSum += actualDistances[bound2]; denSum += possibleDistances[bound2]; }
    } else if (numSum >= 400 && bound2 - bound1 > 0) {
        while (bound2-bound1 > 0 && bound2 < numberOfBins && bound1 < numberOfBins
               && numSum - actualDistances[bound1] - actualDistances[bound2] >= 400) {
            numSum = numSum - actualDistances[bound1] - actualDistances[bound2];
            denSum = denSum - possibleDistances[bound1] - possibleDistances[bound2];
            bound1++; bound2--;
        }
    }
    densityAvg[ii] = numSum / denSum;
    if (bound2 + 2 < maxNumBins)      { numSum += actualDistances[bound2+1] + actualDistances[bound2+2]; denSum += possibleDistances[bound2+1] + possibleDistances[bound2+2]; bound2 += 2; }
    else if (bound2 + 1 < maxNumBins) { numSum += actualDistances[bound2+1]; denSum += possibleDistances[bound2+1]; bound2++; }
}
for (chr : chromosomesMap.values()) {
    if (chr == null || !chromosomeCounts.containsKey(chr.getIndex())) continue;
    int nChrBins = chr.getLength() / gridSize;
    double expectedCount = 0;
    for (n = 0; n < nChrBins; n++) if (n < maxNumBins) expectedCount += (nChrBins - n) * densityAvg[n];
    double observedCount = chromosomeCounts.get(chr.getIndex());
    chrScaleFactors.put(chr.getIndex(), expectedCount / observedCount);
}
```
* `nValues` of an EV = `densityAvg.length` = `maxNumBins` = max over chromosomes **that have data** of
  `chrLength/binSize` (integer division; NO `+1`). e.g. BP10000 -> 3042 (chr1 30427671/10000).
* For chromosomes whose `nChrBins == 0` (e.g. chr6/chr7 at 2500000) the EV still gets a scale factor:
  `expectedCount = 0`, `observedCount > 0` -> `0.0`; the entry IS written. Chromosomes with no data at all are
  omitted from both `densityAvg`'s possible-distances and the scale-factor map.
* The chromosome scale factors enter the EV `nNormalizationFactors` block in **ascending chr index** order
  (`ConcurrentHashMap` order for keys 1..7 = ascending; verified against the file).
* `maxNumBins` is a field that is only ever increased, so if `computeDensity()` were called twice for the same
  EV the second call would reuse the larger value; in this pipeline it is called exactly once per EV.
* `densityAvg` is built from the *scaled then EV-weighted* vector passed to `addDistancesFromIterator`, so the
  EV depends on the norm vector type (that is why VC/VC_SQRT/KR/SCALE EVs differ).

---

## 6. Rust-equivalent pseudocode (whole default path)

```rust
// ---------- preprocess (header/body/footer-part-1) ----------
let chroms = load_chrom_sizes(args.genome_id);          // §1.3, All = total/1000 at index 0
let bp_bins = [2500000,1000000,500000,250000,100000,50000,25000,10000,5000,1000];
write u32 magic "HIC\0"; i32 version=8; i64 master_index_pos_placeholder(0);
write_str(genome_id);
write_i32(4);
write_str("software"); write_str("Juicer Tools Version 1.22.01");
write_str("hicFileScalingFactor"); write_str(&format!("{}", 1.0f64));   // "1.0"
write_str("nviIndex");  write_str("0000000000000000");
write_str("nviLength"); write_str("0000000000000000");
write_i32(chroms.len()); for c in chroms { write_str(name); write_i32(len); }
write_i32(10); for b in bp_bins { write_i32(b); }
write_i32(0);                                            // nFragRes
// body: whole-genome matrix ("0_0") first, then pair blocks in input order, LinkedHashMap of matrix positions
// ... (see the body spec; unchanged from the pre-only path)
let master_index_pos = current_offset;
// footer part 1
let mut buf = Vec::new();
buf.i32(master_index.len());
for (k,(pos,size)) in master_index_in_insertion_order { buf.str(k); buf.i64(pos); buf.i32(size); }
buf.i32(10);
for bin in bp_bins {                                     // NONE EVs, in bp_bins order
    let ev = EvCalc::none(bin, &chroms);
    for records in all_intra_records_in_all_matrices_in_master_index_order { ev.add(x,y, counts) }  // during preprocess
    ev.compute_density();
    buf.str("BP"); buf.i32(bin); buf.i32(ev.density.len());
    for d in ev.density { buf.f64(d) }
    buf.i32(ev.scale_factors.len());
    for (idx,f) in ev.scale_factors_iter_ascending { buf.i32(idx); buf.f64(f) }
}
write_i32(buf.len() as i32); write(buf);

// ---------- normalization pass (re-read the file) ----------
let mut norm_evs: Vec<EvWrite> = vec![];
let mut norm_index: Vec<IdxEntry> = vec![];
let mut blob: Vec<u8> = vec![];
for zoom in bp_zooms_then_frag_zooms {
    let mut ev = [EvCalc::new(VC), EvCalc::new(VC_SQRT), EvCalc::new(KR), EvCalc::new(SCALE)];
    for chr in chroms[1..] {
        let Some(zd) = matrix(chr, chr, zoom) else { continue };
        if !(zd.n_records as u64 * 1000 < java_max_memory) { continue }
        let recs = contact_records(zd);                  // §4.0 Java-HashMap block order, stored order inside
        let tot = zd.block_bin_count * zd.block_column_count;
        // VC / VC_SQRT
        let vc = compute_vc(&recs, tot);
        if build[VC]      { write_vec(&mut blob,&mut norm_index, chr.idx, VC, zoom, scale_by_sum_factor(&mut vc.clone(),&recs)); ev[0].add_all(chr.idx,&recs,&scaled); }
        if build[VC_SQRT] { let mut vs = vc.iter().map(f64::sqrt).collect(); ... }
        // KR
        if build[KR] { if let Some(mut kr) = compute_kr(&recs, tot) { let s = scale_by_sum_factor(&mut kr,&recs); write_vec(...); ev[2].add_all(...) } }
        // SCALE
        if build[SCALE] { let mut ms = mmba_scale_to_vector(&recs, tot); let s = scale_by_sum_factor(&mut ms,&recs); write_vec(...); ev[3].add_all(...) }
    }
    for t in [VC,VC_SQRT,KR,SCALE] { if build[t] && ev[t].has_data() { norm_evs.push(...) } }
}
let nfp = master_index_pos + 4 + L;                       // L = len of footer part 1 buffer
let mut out = Vec::new();
out.i32(norm_evs.len());
for e in &norm_evs { e.compute_density(); out.str(type); out.str("BP"); out.i32(bin); out.i32(density.len());
    for d in density { out.f64(d) } out.i32(sf.len()); for (i,f) in sf.asc { out.i32(i); out.f64(f) } }
let index_bytes = size_of_index(&norm_index);
let base = nfp + index_bytes;
out.i32(norm_index.len());
for e in &norm_index { out.str(type); out.i32(chr); out.str(unit); out.i32(res); out.i64(base + e.rel_pos); out.i32(e.size) }
out.extend(blob);
seek(nfp); write(out);                                    // raw concatenation, no extra padding
```
`scale_by_sum_factor(v, recs)` = `let f = get_sum_factor(v, recs); for x in v { *x *= f }; v`.

---

## 7. Things that can change a single byte — audit list

1. **Block iteration order (§4.0)** — MUST be the Java 8 `HashMap` bucket order, not ascending. Proven to
   change the VC EV at BP10000 in 2955/3042 entries and all 7 scale factors. Affects VC (EV only), VC_SQRT
   (EV only), KR, SCALE, and all EVs.
2. **`float` vs `double`**:
   * `ContactRecord.getCounts()` is a `float`; it is widened to `double` exactly on use. Do NOT store counts as
     f32 arithmetic; widen first (`(double)counts`).
   * `sparseMultiplyGetRowSums` (FinalScale) does `counts *= 0.5f` in **float**, then `counts*vector[y]` in
     double.
   * `FinalScale`'s `localPercentLowRowSumExcluded` / `localPercentZValsToIgnore` and `dp`, `dp1`, `OFFSET`,
     `tol`, `tolerance`, `minErrorThreshold`, `percentLowRowSumExcluded`, `percentZValsToIgnore` are **`float`**;
     `n0*pct+OFFSET`, `l*pct+OFFSET`, `l*(1.0-pct)+OFFSET`, `pct += dp` are float-then-double promotions and
     truncating `(int)` casts. Use `f32` for those six variables and the two accumulations.
   * `Math.pow`, `Math.sqrt`, `Math.max/min` on doubles -> f64 intrinsics; `np.sqrt`/Rust `f64::sqrt` match Java
     bit-for-bit (confirmed by the exact VC_SQRT matches).
3. **Sequential accumulation order** (do not vectorize/reassociate):
   * `computeVC`/`getOffset` row sums (`result[x]+=v; if x!=y result[y]+=v`).
   * `sparseMultiplyFromContactRecords`: per record, `result[row]` add BEFORE `result[col]` add; no reassociation.
   * `getNormMatrixSumFactor` (`norm_sum`, `matrix_sum`) one record at a time.
   * `normalizeVectorByScaleFactor` (`normalizedSumTotal`, `sumTotal`) one record at a time, with the `x!=y`
     double-add in the same iteration.
   * `numNonZero` counting; `actualDistances[dist] += weight`; `chromosomeCounts` read-modify-write (`put(count+weight)`),
     NOT a parallel/atomic merge.
   * `densityAvg` smoothing `numSum`/`denSum` (adds and subtracts in the exact order shown).
   * A plain `np.add.at`-style accumulation over an interleaved `[row,col,row,col,...]` index array reproduces
     Java exactly; two separate passes (all rows then all cols) do NOT.
4. **Java `HashMap`/`LinkedHashMap` vs Rust maps**:
   * `DatasetReaderV2.blockIndex` is a `HashMap` -> §4.0 order.
   * `Preprocessor.matrixPositions` is a `LinkedHashMap` -> master index in write order (whole genome `"0_0"`
     first, then pair blocks in input-file order).
   * `Preprocessor.expectedValueCalculations` (NONE EVs) is a `Collections.synchronizedMap(new LinkedHashMap<>())`
     -> BP bin sizes in array order.
   * `NormalizationVectorUpdater.expectedValueCalculations` and `normVectorIndices` are `ArrayList`s -> insertion
     order.
   * `ExpectedValueCalculation.chromosomesMap`/`chromosomeCounts`/`chrScaleFactors` are `ConcurrentHashMap`
     with keys 1..7 -> ascending order (safe to hardcode ascending).
   * `normVectorIndex` on read is a `HashMap` used only for lookups.
5. **`getSumFactor` is applied twice for every stored vector** (once inside VC/VC_SQRT/KR/SCALE construction,
   once inside `updateExpectedValueCalculationForChr`). Strangely, this second factor is a no-op-ish
   normalization constant: it is `sqrt(norm_sum/matrix_sum)` computed on the already-scaled vector. Do not
   skip it.
6. **`nValues` semantics differ between EV and norm vector**: EV `nValues = maxNumBins` (max `chrLen/binSize`
   over chromosomes with data), norm vector `nValues = totSize = blockBinCount*blockColumnCount` (includes
   padding bins). The reference file's `sizeInBytes` for every norm vector entry is exactly `4 + 8*nValues`.
7. **`sparseMultiplyGetRowSums` has no `if (x != y)` guard and halves the diagonal count**, unlike
   `sparseMultiplyFromContactRecords` which has the guard and does not halve. Easy to mix up.
8. **NaN handling**: Java `isValidNormValue(v) = v > 0 && !isNaN(v)`; in Rust `!(v > 0.0)` covers NaN and <=0
   (make sure `!(v > 0)` is used, not `v <= 0`, if you ever care about NaN — the first is what Java's `&&`
   combination effectively gives). `NaN*anything < 0.01` is false — used in `computeKR`'s toss loop.
9. **`getOffset(percent>0)`** uses commons-math3 3.6.1 `StatUtils.percentile` = `Percentile` with
   `EstimationType.LEGACY` (formula in §4.3; verified by invoking the real jar via jjs). Not exercised for this
   file, but if you want general correctness, implement exactly that (positions are 1-based on the sorted
   positive row sums, no interpolation at the ends).
10. **`-j` / `MultithreadedPreprocessor`**: with `-j=1` (the default) the base `Preprocessor` is used. If a
    multi-threaded preprocess is used, the *norm pass is identical* but the body/footer part 1 must still be
    byte-identical; the workspace copy of `MultithreadedPreprocessor` / `MatrixZoomDataPP` has local patches
    (see below), so for a byte-identical file use the single-threaded path or replicate the patched behavior.
11. **Local workspace divergences to be aware of** (files differ from the pristine 1.22 tarball:
    `AlignmentPair.java`, `AsciiPairIterator.java`, `BlockPP.java`, `MatrixZoomDataPP.java`,
    `MultithreadedPreprocessor.java`, `Preprocessor.java`): the `Preprocessor.java` changes are cosmetic
    (memoized per-chromosome offsets for `getGenomicPosition`, removed `System.gc()`, added comment) and
    computed-identical. `MatrixZoomDataPP` moves NONE-EV accumulation from per-pair to per-merged-cell at write
    time with `counts`; with `countThreshold=0` and integer scores every partial sum is exact, and
    inter-chromosomal contributions are excluded in both versions, so it is bit-identical for this input —
    but verify if you change count thresholds. `norm/`, `data/`, `windowui/`, `clt/` are byte-identical to the
    pristine tarball (the norm spec above is unaffected by any of these patches).
12. **No trailing padding**: `NormVectorUpdater.update` writes the EV block and then the index+blob, exactly
    ending the file. The reference EOF is 102680899 = data start 97399427 + 280*(4+8*n) summed.
13. **The header's `nviIndex`/`nviLength` stay literal `"0000000000000000"`.** Do not patch them.
14. **Master index positions/sizes are computed before the norm pass and are absolute offsets**; the norm
    pass appends after `masterIndexPos + 4 + L` and must not disturb anything earlier. The final file length
    equals the original pre-`-n` file plus the norm EVs + index + blob (+ nothing else), because the norm pass
    writes with `RandomAccessFile` at exactly `NFP`.
