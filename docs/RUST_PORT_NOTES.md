# Exact reverse-engineering notes: DownsampledDoubleArrayList + StatUtils.percentile

Read-only reverse engineering from `Juicebox-1.22/lib/broadinstitute/igv.jar`
(JDK 8 `javap -c -p`), cross-checked against upstream source and executed against
the real classes. Sources of truth:

* Bytecode: `org/broad/igv/util/collections/DownsampledDoubleArrayList.class`,
  `org/broad/igv/util/collections/DoubleArrayList.class`,
  `org/apache/commons/math/stat/StatUtils.class`,
  `org/apache/commons/math/stat/descriptive/rank/Percentile.class`,
  `org/apache/commons/math/stat/descriptive/AbstractUnivariateStatistic.class`
  inside `Juicebox-1.22/lib/broadinstitute/igv.jar`
* IGV upstream source, tag `v2.7.0`:
  `src/main/java/org/broad/igv/util/collections/DownsampledDoubleArrayList.java`
  (matches bytecode exactly, including the `data.size() - 1` quirk)
* commons-math **2.2** upstream source, tag `MATH_2_2`:
  `src/main/java/org/apache/commons/math/stat/descriptive/rank/Percentile.java`
  (matches bytecode exactly)

## commons-math version

`commons-math 2.2` (the shaded copy is package `org.apache.commons.math`, i.e.
the pre-3.x line). Evidence:

* Maven Central publishes `commons-math-2.2.jar` on **2011-02-26 18:24 UTC**;
  every shaded `org/apache/commons/math/*.class` entry in igv.jar is stamped
  **02-26-2011 20:16** (zip local time = 2 h after the UTC publish time).
* The class `org.apache.commons.math.exception.NonMonotonousSequenceException`
  (2.x spelling) plus `MathRuntimeException` / `LocalizedFormats` /
  `NotPositiveException` / `NullArgumentException` identify the 2.x exception
  refactor.
* `Percentile` uses the 2.2-only *selection + cachedPivots* implementation
  ("Since 2.2, Percentile implementation uses only selection instead of
  complete sorting"). The MATH_2_2 source is byte-for-byte consistent with the
  disassembly (same `serialVersionUID = -8091216485095130416L`,
  `MIN_SELECT_SIZE = 15`, `MAX_CACHED_LEVELS = 10`, 1023-entry pivot heap).

(I could not download the 2.2 jar to hash-compare: the bash sandbox has no DNS.)

## 1. DownsampledDoubleArrayList (IGV v2.7.0)

```java
private static final Random RAND = new Random(System.currentTimeMillis());
int maxSize;
DoubleArrayList data;
int downsampledCount = 0;

DownsampledDoubleArrayList(int initialSize, int maxSize) {
    this.maxSize = maxSize;
    data = new DoubleArrayList(initialSize);   // initialSize == array capacity only
}

void add(double d) {
    if (data.size() < maxSize) {
        data.add(d);
    } else {
        double samplingProb = ((double) maxSize) / (maxSize + downsampledCount + 1);
        if (RAND.nextDouble() < samplingProb) {
            int idx = (int) (RAND.nextDouble() * (data.size() - 1)); // NOTE: -1
            data.set(idx, d);
        }
        downsampledCount++;
    }
}
```

`DoubleArrayList.toArray()` calls `trimToSize()` then returns the backing array,
so it returns exactly `size` values in **stored (insertion-with-overwrites)
order — never sorted**.

Rust equivalent:

```rust
struct DownsampledDoubleArrayList {
    max_size: u64,
    data: Vec<f64>,
    downsampled_count: u64,
}

impl DownsampledDoubleArrayList {
    fn new(initial_size: usize, max_size: u64) -> Self {
        // initial_size only sets Vec capacity; it does not affect values
        Self { max_size, data: Vec::with_capacity(initial_size), downsampled_count: 0 }
    }

    fn add(&mut self, d: f64) {
        if (self.data.len() as u64) < self.max_size {
            self.data.push(d);
        } else {
            let sampling_prob =
                self.max_size as f64
                / (self.max_size + self.downsampled_count + 1) as f64;
            if java_random_next_double() < sampling_prob {
                // Java: (int)(nextDouble() * (data.size() - 1))  -> truncation
                let idx = (java_random_next_double()
                           * ((self.data.len() - 1) as f64)) as usize;
                self.data[idx] = d;
            }
            self.downsampled_count += 1;
        }
    }

    fn to_array(&self) -> Vec<f64> { self.data.clone() } // length == data.len()
    fn is_sampled(&self) -> bool { self.downsampled_count > 0 }
}
```

Exact semantics / boundaries:

* `RAND` is `java.util.Random(System.currentTimeMillis())` — **non-deterministic**.
  A bit-for-bit clone of the *sampled subset* is impossible unless the RNG is
  injected/seeded. For a Rust port, take an RNG parameter; to reproduce Java's
  sequence for a chosen seed, implement `java.util.Random.nextDouble()`
  (`((next(26) as u64) << 27) + next(27)` scaled by `2^-53`) and its 48-bit LCG.
* It is reservoir sampling by *probability* (the k-th value beyond `maxSize`
  is kept with probability `maxSize/(maxSize+k)`), but the replacement index is
  chosen uniformly over `[0, size-2]` because of `data.size() - 1`. **Slot
  `maxSize-1` is therefore never overwritten** — an IGV off-by-one quirk that
  must be preserved. Verified empirically (see below).
* No sampling occurs while `data.size() < maxSize`; only additions strictly
  after the list is full are candidates for replacement, and they always
  increment `downsampledCount` (whether or not they are kept).

With the actual arguments `new DownsampledDoubleArrayList(10000, 10000)`:

* If total `add` calls `N <= 10000`: `downsampledCount == 0`, `isSampled() ==
  false`, and `toArray()` is exactly the `N` values in the order they were
  added. This is the common real case for `MatrixZoomDataPP`.
* If `N > 10000`: `toArray()` has exactly 10000 elements: the first 10000 added
  values in order, each later value replacing a random index in `[0, 9998]`
  with probability `10000/(10000+k)`. `data[9999]` (the 10000th value added) is
  frozen forever.

## 2. StatUtils.percentile(double[] values, double p)

`StatUtils.percentile` delegates to a single shared `static final Percentile
PERCENTILE = new Percentile()`. Because that instance never had `setData`
called, `getDataRef() == null`, so `Percentile.evaluate` always takes the
**copy** branch: the caller's array is **not modified** (verified
`inputMutated=false` for every case below).

Exact legacy formula (`pos = p*(n+1)/100`, clamp, linear interpolation) — this
is the Hyndman & Fan **type 6 / Weibull** estimator:

```text
percentile(values, p):
    # test(): values != null, and <-- StatUtils path passes valid array
    if p > 100.0 or p <= 0.0: raise IllegalArgumentException   # (0, 100]
    n = values.length
    if n == 0: return NaN
    if n == 1: return values[0]                 # regardless of p
    nd  = (double) n
    pos = p * (nd + 1.0) / 100.0                # MULTIPLY first, then divide by 100.0
    fpos = floor(pos)
    intPos = (int) fpos                          # truncation
    dif = pos - fpos                             # exact IEEE double subtraction
    work = copy of values
    if pos < 1.0:  return kthSmallest(work, 0)
    if pos >= nd:  return kthSmallest(work, n - 1)
    lower = kthSmallest(work, intPos - 1)
    upper = kthSmallest(work, intPos)
    return lower + dif * (upper - lower)
```

Rust equivalent (non-NaN data). This reproduces every finite result bit-for-bit:

```rust
fn stat_utils_percentile(values: &[f64], p: f64) -> f64 {
    if p > 100.0 || p <= 0.0 {
        panic!("out of bounds quantile value, must be in (0, 100]");
    }
    let n = values.len();
    if n == 0 { return f64::NAN; }
    if n == 1 { return values[0]; }
    let nd = n as f64;
    let pos = p * (nd + 1.0) / 100.0;   // multiply, then divide — same order as Java
    let fpos = pos.floor();
    let int_pos = fpos as usize;        // truncation
    let dif = pos - fpos;
    let mut w = values.to_vec();
    w.sort_by(|a, b| a.partial_cmp(b).unwrap()); // ascending
    if pos < 1.0  { return w[0]; }
    if pos >= nd  { return w[n - 1]; }
    let lower = w[int_pos - 1];
    let upper = w[int_pos];
    lower + dif * (upper - lower)
}
```

### Full-fidelity version (required only if NaN can be present)

commons-math 2.2 does **not** fully sort; it uses medians-of-3 quickselect
(`SELECT` with a 1023-entry cached-pivot heap, insertion sort for ranges <= 15).
For finite data that is observationally identical to sorting. **With NaN it is
not** (verified — see fixtures). If the input can contain NaN, port the
selection exactly (plain `<`, `<=`, `>=`, `>` operators; NaN comparisons are
false, as in Java):

```rust
const MIN_SELECT_SIZE: usize = 15;

fn evaluate(values: &[f64], begin: usize, length: usize, p: f64) -> f64 {
    if p > 100.0 || p <= 0.0 { panic!("out of bounds quantile value"); }
    if length == 0 { return f64::NAN; }
    if length == 1 { return values[begin]; }
    let n = length as f64;
    let pos = p * (n + 1.0) / 100.0;
    let fpos = pos.floor();
    let int_pos = fpos as i64;
    let dif = pos - fpos;
    let mut work = values[begin..begin + length].to_vec();
    let mut pivots = [-1i32; 1023];
    if pos < 1.0 { return select(&mut work, &mut pivots, 0); }
    if pos >= n { return select(&mut work, &mut pivots, length - 1); }
    let lower = select(&mut work, &mut pivots, (int_pos - 1) as usize);
    let upper = select(&mut work, &mut pivots, int_pos as usize);
    lower + dif * (upper - lower)
}

fn select(w: &mut [f64], piv: &mut [i32; 1023], k: usize) -> f64 {
    let (mut begin, mut end, mut node) = (0usize, w.len(), 0usize);
    while end - begin > MIN_SELECT_SIZE {
        let pivot;
        if node < piv.len() && piv[node] >= 0 {
            pivot = piv[node] as usize;
        } else {
            pivot = partition(w, begin, end, median_of_3(w, begin, end));
            if node < piv.len() { piv[node] = pivot as i32; }
        }
        if k == pivot { return w[k]; }
        else if k < pivot { end = pivot; node = (2 * node + 1).min(piv.len()); }
        else { begin = pivot + 1; node = (2 * node + 2).min(piv.len()); }
    }
    insertion_sort(w, begin, end);
    w[k]
}

fn median_of_3(w: &[f64], begin: usize, end: usize) -> usize {
    let inclusive_end = end - 1;
    let middle = begin + (inclusive_end - begin) / 2;
    let (wb, wm, we) = (w[begin], w[middle], w[inclusive_end]);
    if wb < wm {
        if wm < we { middle } else if wb < we { inclusive_end } else { begin }
    } else {
        if wb < we { begin } else if wm < we { inclusive_end } else { middle }
    }
}

fn partition(w: &mut [f64], begin: usize, end: usize, pivot: usize) -> usize {
    let value = w[pivot];
    w[pivot] = w[begin];
    let mut i = begin + 1;
    let mut j = end - 1;
    while i < j {
        while i < j && w[j] >= value { j -= 1; }
        while i < j && w[i] <= value { i += 1; }
        if i < j { w.swap(i, j); i += 1; j -= 1; }
    }
    if i >= end || w[i] > value { i -= 1; }
    w[begin] = w[i];
    w[i] = value;
    i
}

fn insertion_sort(w: &mut [f64], begin: usize, end: usize) {
    for j in (begin + 1)..end {
        let saved = w[j];
        let mut i = j as isize - 1;
        while i >= begin as isize && saved < w[i as usize] {
            w[i as usize + 1] = w[i as usize];
            i -= 1;
        }
        w[(i + 1) as usize] = saved;
    }
}
```

### Boundary behaviour (all executed)

| input | p | result |
|---|---|---|
| `[]` | 5 | `NaN` (length 0 -> NaN) |
| `[3.5]` | any p in (0,100] | `3.5` (length 1 shortcut, array not sorted) |
| any | `0` | throws `IllegalArgumentException` ("out of bounds quantile value: 0, must be in (0, 100]") — **not** the minimum |
| any | `<0` or `>100` | throws `IllegalArgumentException` |
| any | `100` | max = `x[n-1]` (pos = n+1 >= n) |
| very small p (e.g. 1e-4) | | `x[0]` once `pos < 1` |
| `[1..10]` | 50 | `5.5` |

Note: `NaN` as `p` slips past the range check (`NaN > 100` and `NaN <= 0` are
both false) and the Java code then indexes `intPos - 1 == -1`, throwing
`ArrayIndexOutOfBoundsException`. Not reachable from the caller's fixed 5/95.

### NaN in the data

Verified: the quickselect result is **not** the sorted/interpolated order
statistic. Exact observed values are in the fixtures below; the Java
quickselect port above matched the real class bit-for-bit on all of them.
If `counts` are guaranteed finite non-negative floats, use the simple sorted
form.

### Caller note

`MatrixZoomDataPP` writes `percent5`/`percent95` as `float`. The `(float)`
casts of the fixtures are recorded below. `counts` is a `float`, widened
exactly to `f64` on `add`.

## 3. Actually-executed fixtures

Probe programs: `PercentileProbe.java`, `Neighbours.java` (this directory),
compiled with
`javac -cp Juicebox-1.22/lib/broadinstitute/igv.jar` (JDK 1.8.0_92) and run
against the real jar. Full raw output: `out.txt`, `neighbours.txt`.

### Fixture 1 — `[1,2,3,4,5,6,7,8,9,10]`

| p | pos | dif | result (double, hex bits) | float written |
|---|---|---|---|---|
| 5  | 0.55 (pos<1) | — | `1.0` `0x3ff0000000000000` | `1.0` |
| 50 | 5.5 | 0.5 | `5.5` `0x4016000000000000` | `5.5` |
| 95 | 10.45 (pos>=n) | — | `10.0` `0x4024000000000000` | `10.0` |
| 100| 11.0 (pos>=n) | — | `10.0` `0x4024000000000000` | `10.0` |

Same results for the shuffled array `[7,3,10,1,9,2,8,5,6,4]` (order-independent).

`[1..17]`: p=5 -> `1.0`; p=50 -> pos=9.0, dif=0.0, -> `9.0`; p=95 -> `17.0`.

### Fixture 2 — deterministic LCG, n=1000

```
seed = 12345
s = s*6364136223846793005 + 1442695040888963407   (i64 wrapping)
r1000[i] = ((s >>> 11) % 1000000) / 1000.0
first five = [168.104, 609.466, 744.273, 626.883, 434.187]
```

* p=5 : `pos = 5*1001/100 = 50.05`, `fpos = 50.0`,
  `dif = 0.04999999999999716`,
  `sorted[49] = 46.224`, `sorted[50] = 46.98`,
  result = `46.261799999999994` (`0x40472182a9930be0`),
  `(float) = 46.2618` (`0x42390c15`).
* p=95: `pos = 950.95`, `dif = 0.9500000000000455`,
  `sorted[949] = 938.997`, `sorted[950] = 942.432`,
  result = `942.2602500000002` (`0x408d7214fdf3b647`),
  `(float) = 942.26025` (`0x446b90a8`).

### Fixture 3 — float-like counts, n=10000 (the real shape)

```
seed = 999
t = t*6364136223846793005 + 1442695040888963407
r10000[i] = (float)((t >>> 13) % 5000)
```

* p=5 : `pos = 5*10001/100 = 500.05`, `dif = 0.05000000000001137`,
  `sorted[499] = 233.0`, `sorted[500] = 233.0`,
  result = `233.0` (`0x406d200000000000`), `(float) = 233.0`.
* p=95: `pos = 9500.95`, `dif = 0.9500000000007276`,
  `sorted[9499] = 4750.0`, `sorted[9500] = 4751.0`,
  result = `4750.950000000001` (`0x40b28ef333333334`),
  `(float) = 4750.95` (`0x4594779a`).

Note `dif` is never exactly 0.05 / 0.95: `p*(n+1)/100` rounds in binary64 and
`dif = pos - floor(pos)` must be computed exactly that way.

### Fixture 4 — NaN (real class, not sorted semantics)

| array | p | real result | sorted-array formula would give |
|---|---|---|---|
| `[1,2,NaN,4,5]` | 50 | `NaN` | `4.0` |
| `[1,2,NaN,4,5]` | 95 | `5.0` | `NaN` |
| `[NaN,1,2,3,4]` | 5  | `NaN` | `1.0` |
| `[NaN,1,2,3,4]` | 50 | `2.0` | `3.0` |
| `[5,4,3,2,NaN]` | 95 | `NaN` | `NaN` |
| `[1,NaN]` | 50 | `NaN` | `NaN` |
| `[1,2,NaN,4..18]` | 50 | `NaN` | `10.5` |

The exact-quickselect port in `PercentileProbe.java` matched all of these
bit-for-bit.

### Downsampling probe (RAND seeded via `((Random)RAND).setSeed(42)`)

Reference replication of the pseudocode consumed an independent `Random(42)`
and matched element-wise in every case:

```
window=10  maxSize=5     n=5     size=5    downsampled=0   isSampled=false matchRef=true
   toArray = [0,1,2,3,4]
window=10  maxSize=10    n=25    size=10   downsampled=15  isSampled=true  matchRef=true
   toArray = [0,17,13,3,4,20,16,19,12,9]
window=10  maxSize=10    n=1000  size=10   downsampled=990 isSampled=true  matchRef=true
   index maxSize-1 (9) still == 9? true    contains n-1 (999)? false
window=10000 maxSize=10000 n=10000 size=10000 downsampled=0 isSampled=false matchRef=true
   first 15 = [0..14]; slot 9999 still == 9999
```

The last row is the real-budget case: no sampling, all values retained in
insertion order. The `n=1000` row proves slot `maxSize-1` is never replaced.

---

## Java `Float.toString` / `Double.toString` (needed for `dump`)

Rust's `{}` does **not** reproduce Java's formatting, and `dump` prints every
value through it (`PrintWriter.print(float)` → `Float.toString`).

Measured against Java 8 on 51 values (`_fmtprobe/`):

| input | Java | Rust `{}` |
|---|---|---|
| `1.0f` | `1.0` | `1` |
| `-0.0f` | `-0.0` | `-0` |
| `1.0f/3` | `0.33333334` | `0.33333334` |
| `1e7f` | `1.0E7` | `10000000` |
| `1e-4f` | `1.0E-4` | `0.0001` |
| `1e20f` | `1.0E20` | `100000000000000000000` |
| NaN / inf | `NaN` / `Infinity` | `NaN` / `inf` |

The rules are:

* `NaN`, `±Infinity`, `0.0`, `-0.0` are special-cased.
* **Decimal form** when `10^-3 <= |v| < 10^7`, always with at least one digit
  after the point (`1.0`, `123456.0`, `9999999.0`, `0.001`).
* **Otherwise scientific** as `d.dddE±n` — and note the exponent carries **no
  `+` sign and no zero padding** (`1.0E7`, `1.0E-4`, `3.4E38`, `1.0E20`,
  `4.9E-324`).

Implementation: take Rust's shortest round-trip digits from `format!("{:e}", …)`
(which *is* the shortest representation, unlike Java's older `FloatingDecimal`),
split off the exponent, and re-punctuate according to the two rules above. Using
`format!("{:e}", f32)` for floats and `format!("{:e}", f64)` for doubles keeps the
digit count correct per type.

**Known limitation — subnormals only.** Java 8's `FloatingDecimal` sometimes
emits one digit more than the true shortest:

| value | Java 8 | this port |
|---|---|---|
| `Float.MIN_NORMAL` | `1.17549435E-38` | `1.1754944E-38` |
| `Double.MIN_VALUE` | `4.9E-324` | `5.0E-324` |

Both strings round-trip to the same bit pattern, so this is a display-only
difference. Contact counts, o/e ratios and normalization vectors never reach
that range; 49 of the 51 probe values match exactly. Verified on real dumps, not
by inspection.
