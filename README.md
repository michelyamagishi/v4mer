# v4mer

**v4mer** counts DNA k-mers in parallel using the Klein four-group (V₄).
It reads plain or gzip-compressed FASTA and FASTQ files and supports
**k from 1 to 127**.

[Build from source](#build-from-source) · [Quick start](#quick-start) ·
[Output modes](#reading-the-three-outputs) ·
[Benchmarks](#performance) · [Four-thread comparison](#complete-four-thread-comparison) ·
[Worker scaling](#worker-scaling) · [Verification](#verification)

| Choose this mode | When you want |
|---|---|
| `canonical` (default) | Jellyfish-compatible counts that combine each word with its reverse complement |
| `math-table` | Separate counts for each distinct word in a V₄ symmetry class |
| `spectrum` | The total and three signed contrasts for each class, from which you can recover the individual counts |

## Build from source

### 1. Install the build tools

On Linux, use a C++17 compiler, GNU Make and the zlib development headers.
On Ubuntu or Debian, install them with the following commands.

```bash
sudo apt-get update
sudo apt-get install g++ make zlib1g-dev
```

Python and Jellyfish are optional. See [Verification](#verification) for
the tests that use them.

### 2. Compile both programs

Open a terminal in the directory containing `Makefile`, `v4mer.cpp`,
`v4mer_core.hpp` and `v4mer_jf.cpp`. If you extracted `v4mer-github.zip`,
enter the extracted directory with `cd v4mer-github`.

```bash
make -j2
```

This creates `./v4mer` (the counter) and `./v4mer-jf` (the Jellyfish
database converter) in the current directory. Run them directly from
there. To build only the counter, use `make v4mer`.

The default build uses `-O3 -march=native -flto` to optimize for the local
CPU. To rebuild for other processors of the same architecture, omit the
CPU-specific flags by overriding `CXXFLAGS`.

```bash
make clean
make -j2 CXXFLAGS="-O3"
```

### Alternative build with g++

If GNU Make is unavailable, compile directly from the same source directory.

```bash
g++ -std=c++17 -O3 -march=native -flto v4mer.cpp -o v4mer -lz -pthread
g++ -std=c++17 -O3 -march=native -flto v4mer_jf.cpp -o v4mer-jf
```

## Quick start

After compiling, run this example in the build directory to check the counter.

```bash
printf '>example\nAANTTNTTNATNTANTANACNACNCANGT\n' > example.fa
./v4mer example.fa 2 counts.tsv
LC_ALL=C sort counts.tsv
```

Each `N` ends a run of valid bases. Here the ten two-base words produce
five canonical rows whose counts sum to ten.

```text
AA	3
AC	3
AT	1
CA	1
TA	2
```

`AC` occurs twice and its reverse complement `GT` occurs once. Together
they give `AC` a count of 3.

## Command line

```text
./v4mer INPUT K OUTPUT.tsv [--mode NAME] [--threads N] [--memory-budget-mb N]
```

| Option | Meaning | Default |
|---|---|---|
| `--mode NAME` | `canonical`, `math-table` or `spectrum` | `canonical` |
| `-t N`, `--threads N` | Use 1 to 256 worker threads | Up to 8 available hardware threads |
| `--memory-budget-mb N` | Reject the run if the initial memory estimate exceeds N MiB | `0` selects the automatic budget |

```bash
./v4mer genome.fa 21 genome.tsv --threads 8
./v4mer reads.fastq.gz 31 reads.tsv -t 4 --memory-budget-mb 4096
```

- **Input** — v4mer detects the format and gzip compression from file contents.
  It accepts lowercase bases, wrapped sequences and CRLF line endings.
  Ambiguous bases and record boundaries break the counting window.
- **Output** — v4mer writes a headerless, tab-separated file and sends
  diagnostics to standard error. The output order is deterministic across
  worker counts. Keys are sorted within each hash shard. Use `LC_ALL=C sort`
  for globally sorted output.
- **Memory** — counts stay in memory. The automatic budget uses half the
  detected physical RAM, with a 4 GiB fallback. The budget checks the initial
  plan. Table growth, overflow counters and buffers can raise peak usage
  above that estimate.

## Reading the three outputs

Let **R** reverse the word and **C** complement each base (A ↔ T, C ↔ G).
Together with the identity **I** and reverse complement **RC**, they form
V₄. The orbit of a word consists of all distinct strings these operations
produce. Its representative `g` is the smallest string in `A < C < G < T` order.

### Canonical counts

Each row contains `min(w, RCw)` and the combined count of the distinct words
in that pair. A word equal to its own reverse complement counts once per
observation. In the example, `AT` and `TA` each equal their own reverse
complement, so they keep separate rows.

### Math Table

Use the same `example.fa` to see how often each member of an orbit occurs.

```bash
./v4mer example.fa 2 members.tsv --mode math-table
LC_ALL=C sort members.tsv
```

| g | count(g) | count(RCg) | count(Cg) | count(Rg) |
|---|---:|---:|---:|---:|
| AA | 1 | - | 2 | - |
| AC | 2 | 1 | 0 | 1 |
| AT | 1 | - | 2 | - |

Each observed orbit gets one row. **Zero** means a distinct word was absent,
such as `TG` in the `AC` orbit. **A dash** marks a redundant column. When R or
RC fixes `g`, the orbit has just two members. Only the counts of `g` and `Cg`
are populated, following Definition 3.13 of
[*Mathematical Grammar of Biology*, chapter 3](https://link.springer.com/chapter/10.1007/978-3-319-62689-5_3).

### V₄ spectrum

```bash
./v4mer example.fa 2 contrasts.tsv --mode spectrum
LC_ALL=C sort contrasts.tsv
```

| g | Total | D_R | D_C | D_RC |
|---|---:|---:|---:|---:|
| AA | 3 | 0 | -1 | 0 |
| AC | 4 | 0 | 2 | 2 |
| AT | 3 | 0 | 0 | -1 |

The spectrum reports the total count and three signed differences. Together
they form the unnormalized Fourier transform of the orbit counts.
For a four-member orbit, write `a, b, c, d` for the four counts in Math Table
order.

```text
Total = a + b + c + d
D_R   = a - b + c - d
D_C   = a - b - c + d
D_RC  = a + b - c - d
```

For `AC`, the two canonical pair totals are 3 and 1, so `D_RC = 2`.
For two-member orbits, symmetry forces two contrasts to zero. The remaining
contrast is `count(g) - count(Cg)`. It appears in `D_C` when R fixes `g` and
in `D_RC` when RC fixes `g`. The [derivation and inverse formulas](docs/klein.md)
explain how to recover the original counts. These differences describe the
observed words. A nonzero difference alone does not establish statistical
significance.

## How V₄ reduces memory and work

Complement reverses lexicographic order. Since `g ≤ RCg`, applying C gives
`Rg ≤ Cg`. The two possible canonical keys are therefore **g and Rg**.
v4mer merges ties and skips keys with zero counts.

- Canonical mode stores two counters per orbit. For a four-member orbit,
  one counter combines `g` and `RCg`, and the other combines `Rg` and `Cg`.
  When R fixes `g`, both pairs coincide and v4mer writes one combined row.
- For k ≤ 32, using two counters reduces each hash slot from 12 to 10 bytes.
  The analysis modes keep all four counters. Counts above 255 use a separate
  overflow table.
- The exact number of possible V₄ orbits is $4^{k-1} + 2^{k-1}$. This bounds
  the initial estimate of distinct orbit keys. At k = 10, there are 262,656 orbits
  among 1,048,576 possible words.

On repetitive input, workers combine updates to the same orbit and channel
before locking the table. This works because summing the members of each
reverse-complement pair commutes with adding observations. For example,
`AC` and `GT` contribute to one canonical count while Math Table keeps both
observations distinct. See the [proof and implementation notes](docs/klein.md).

Each worker buffers up to 128 updates per shard and prefetches upcoming
hash slots. Large output shards are partitioned in place by their first
four or eight bases, then sorted by the full key within each group. The
output order is unchanged.

## Jellyfish database export

The build also produces `v4mer-jf`. It converts the two-column canonical TSV
to Jellyfish 2.3.1's `binary/sorted` format on little-endian systems.
The last two commands require Jellyfish.

```bash
./v4mer-jf counts.tsv counts.jf
jellyfish query counts.jf AC
jellyfish dump -c -t counts.jf | LC_ALL=C sort
```

The query returns `AC 3`. The converter infers k from the first row.
For an empty TSV, supply `--k K` after the output path. Keep the Math Table
or spectrum TSV if you need individual orbit member counts.

## Performance

We tested the optimized V₄ implementation (`cb13edc`) on 15 December 2026
using an Intel Core i7-10700 with eight physical cores. The comparisons
below cover canonical mode. Input, worker count and storage can affect
both time and memory.

### What changed in this optimization pass

Across the same 80 cases as the [previous V₄ run](docs/previous-medians.csv)
(`d4c1a6c`), the median end-to-end speedup was **1.62×**.
Elapsed time fell in all 80 cases, with a median reduction of **38.3%**.
Peak resident memory (RSS) rose in 77 cases. The median increase across
all cases was **2.25%**.
The two runs used the same host, inputs and protocol in separate sessions.
The [paired synthetic tests](#comparison-with-earlier-v4mer-versions)
compare both binaries in alternating order.

| Workers | Lower time | Total speedup | Counting speedup | Output speedup | RSS ratio |
|---|---:|---:|---:|---:|---:|
| 1 | 20/20 | 1.56× | 1.41× | 1.93× | 1.018 |
| 2 | 20/20 | 1.65× | 1.49× | 1.99× | 1.014 |
| 4 | 20/20 | 1.65× | 1.23× | 2.06× | 1.043 |
| 8 | 20/20 | 1.62× | 1.09× | 2.24× | 1.023 |
| All | 80/80 | 1.62× | 1.35× | 2.01× | 1.022 |

Each speedup divides the previous time by the optimized time. The RSS ratio
divides optimized peak resident memory by the previous value. The columns
show medians across cases. Counting and output timings come from the
program's internal timers.

### Overall results against Jellyfish

Both v4mer and Jellyfish 2.3.1 counted canonical k-mers and wrote full TSV
files to a RAM-backed filesystem. Jellyfish timings include `count -C` and
`dump -c -t`. Each case used two trials per tool, with the order reversed
for the second trial. Four input files cover three datasets. Plain and gzip
MT147 contain the same reads.

In **320 timed runs**, v4mer had a lower median time in **all 80 cases**
and lower peak RSS in 60. Speedup is
Jellyfish time divided by v4mer time. The RSS ratio is v4mer peak memory
divided by Jellyfish peak memory. Each case has equal weight.

| Workers | v4mer faster | Median speedup | Speedup range | v4mer lower RSS | RSS ratio range |
|---|---:|---:|---:|---:|---:|
| 1 | 20/20 | 3.75× | 3.00–4.92× | 16/20 | 0.31–1.52 |
| 2 | 20/20 | 4.12× | 2.94–5.14× | 16/20 | 0.32–1.57 |
| 4 | 20/20 | 4.18× | 2.81–5.79× | 14/20 | 0.34–1.68 |
| 8 | 20/20 | 4.05× | 2.31–5.85× | 14/20 | 0.34–1.67 |
| All | 80/80 | 4.01× | 2.31–5.85× | 60/80 | 0.31–1.68 |

[Method and reproduction commands](docs/real-benchmarks.md) ·
[All 80 cases](docs/real-medians.csv) · [Individual trials](docs/real-trials.csv)

### Complete four-thread comparison

At four workers, v4mer had a lower median time in **20 of 20 cases**.
The median speedup was **4.18×**. Peak memory was lower in 14 cases
and higher in 6. Every key and count matched in the first four-thread
trial for each input and k, covering **555,740,242 rows** in total.
We compared output byte lengths in the remaining trials.

| Input | k | v4mer (s) | Jellyfish (s) | Speedup | v4mer (MiB) | Jellyfish (MiB) | RSS ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| Arcopilus · FASTA | 21 | 1.129 | 5.891 | 5.22× | 442.1 | 265.0 | 1.67 |
| Arcopilus · FASTA | 31 | 1.160 | 6.566 | 5.66× | 441.4 | 428.1 | 1.03 |
| Arcopilus · FASTA | 33 | 1.395 | 6.739 | 4.83× | 747.3 | 461.8 | 1.62 |
| Arcopilus · FASTA | 57 | 1.487 | 7.735 | 5.20× | 814.0 | 855.3 | 0.95 |
| Arcopilus · FASTA | 101 | 2.143 | 9.676 | 4.52× | 1356.2 | 1572.1 | 0.86 |
| HuRef chr22 · FASTA | 21 | 0.950 | 5.237 | 5.51× | 445.9 | 265.1 | 1.68 |
| HuRef chr22 · FASTA | 31 | 1.080 | 6.252 | 5.79× | 452.5 | 428.0 | 1.06 |
| HuRef chr22 · FASTA | 33 | 1.519 | 6.816 | 4.49× | 775.7 | 461.4 | 1.68 |
| HuRef chr22 · FASTA | 57 | 1.799 | 8.814 | 4.90× | 833.0 | 855.2 | 0.97 |
| HuRef chr22 · FASTA | 101 | 2.981 | 11.853 | 3.98× | 1374.9 | 1572.2 | 0.87 |
| MT147 · FASTQ | 21 | 1.904 | 6.962 | 3.66× | 372.5 | 501.1 | 0.74 |
| MT147 · FASTQ | 31 | 2.025 | 8.171 | 4.03× | 380.7 | 827.5 | 0.46 |
| MT147 · FASTQ | 33 | 2.467 | 10.077 | 4.09× | 642.4 | 895.8 | 0.72 |
| MT147 · FASTQ | 57 | 2.491 | 10.629 | 4.27× | 673.6 | 1681.4 | 0.40 |
| MT147 · FASTQ | 101 | 2.486 | 9.820 | 3.95× | 1210.9 | 3110.8 | 0.39 |
| MT147 · FASTQ.gz | 21 | 2.258 | 6.651 | 2.95× | 331.2 | 501.1 | 0.66 |
| MT147 · FASTQ.gz | 31 | 2.172 | 7.029 | 3.24× | 342.5 | 827.4 | 0.41 |
| MT147 · FASTQ.gz | 33 | 2.528 | 7.111 | 2.81× | 575.2 | 895.8 | 0.64 |
| MT147 · FASTQ.gz | 57 | 2.710 | 7.907 | 2.92× | 608.4 | 1681.6 | 0.36 |
| MT147 · FASTQ.gz | 101 | 2.739 | 8.221 | 3.00× | 1070.7 | 3110.7 | 0.34 |

**Timing variability.** We kept the same two trials per tool in the main
tables. We ran [three more paired trials](docs/real-benchmarks.md#timing-variability)
for three cases. Using five trials for those cases gives a four-worker
median speedup of 4.45× and an overall median of 4.06×.

### Worker scaling

Going from one to four v4mer workers gave a median **2.51× speedup** for
the full run and **2.50×** for counting alone. Counting speedups ranged
from 1.89× to 3.85×. Eight workers reduced elapsed time in all 20 cases
compared with four in the main run. Using the extra four-worker trials
changes that result to 18 of 20. For plain MT147 at k = 21 and 101, the
five-trial four-worker medians were lower than the two-trial eight-worker
medians.

<details>
<summary>v4mer wall times for all 20 combinations of input and k</summary>

The last column shows the percentage change in time from four workers
to eight. Negative values indicate shorter runs.

| Input | k | 1 worker (s) | 2 workers (s) | 4 workers (s) | 8 workers (s) | 8 vs. 4 |
|---|---:|---:|---:|---:|---:|---:|
| Arcopilus · FASTA | 21 | 3.903 | 1.964 | 1.129 | 0.909 | −19.5% |
| Arcopilus · FASTA | 31 | 3.698 | 1.896 | 1.160 | 0.939 | −19.1% |
| Arcopilus · FASTA | 33 | 4.915 | 2.356 | 1.395 | 1.149 | −17.6% |
| Arcopilus · FASTA | 57 | 5.578 | 2.403 | 1.487 | 1.177 | −20.8% |
| Arcopilus · FASTA | 101 | 7.320 | 3.274 | 2.143 | 1.728 | −19.4% |
| HuRef chr22 · FASTA | 21 | 3.337 | 1.601 | 0.950 | 0.845 | −11.1% |
| HuRef chr22 · FASTA | 31 | 3.563 | 1.696 | 1.080 | 0.827 | −23.4% |
| HuRef chr22 · FASTA | 33 | 4.674 | 2.089 | 1.519 | 1.025 | −32.5% |
| HuRef chr22 · FASTA | 57 | 4.521 | 2.296 | 1.799 | 1.144 | −36.4% |
| HuRef chr22 · FASTA | 101 | 6.108 | 3.194 | 2.981 | 1.718 | −42.4% |
| MT147 · FASTQ | 21 | 4.448 | 2.440 | 1.904 | 1.454 | −23.6% |
| MT147 · FASTQ | 31 | 4.371 | 2.415 | 2.025 | 1.525 | −24.7% |
| MT147 · FASTQ | 33 | 5.209 | 2.902 | 2.467 | 1.548 | −37.2% |
| MT147 · FASTQ | 57 | 4.947 | 2.800 | 2.491 | 1.581 | −36.5% |
| MT147 · FASTQ | 101 | 4.497 | 2.533 | 2.486 | 1.799 | −27.6% |
| MT147 · FASTQ.gz | 21 | 5.205 | 3.058 | 2.258 | 1.894 | −16.1% |
| MT147 · FASTQ.gz | 31 | 5.424 | 3.072 | 2.172 | 2.049 | −5.7% |
| MT147 · FASTQ.gz | 33 | 6.390 | 3.644 | 2.528 | 2.045 | −19.1% |
| MT147 · FASTQ.gz | 57 | 6.213 | 3.587 | 2.710 | 2.123 | −21.7% |
| MT147 · FASTQ.gz | 101 | 5.064 | 3.080 | 2.739 | 2.174 | −20.6% |

</details>

### Comparison with earlier v4mer versions

We rebuilt both baselines and compared each directly with the optimized
binary on inputs of three million bases. Against the previous V₄ build,
speedups ranged from **1.25× to 1.64×** on uniform input. On periodic
input the optimized version took **3.5 ms longer** with one worker and
**0.9 ms longer** with four. It was faster than the July 2026 parallel
release in all ten cases. All 20 pairs of canonical TSV files matched
byte for byte before timing.

| Input | k | Workers | Speedup vs. previous V₄ | RSS change | Speedup vs. July | RSS change |
|---|---:|---:|---:|---:|---:|---:|
| Uniform | 10 | 1 | 1.37× | +0.4% | 1.78× | −44.5% |
| Uniform | 10 | 4 | 1.34× | +0.3% | 1.46× | −44.8% |
| Uniform | 21 | 1 | 1.59× | +2.6% | 2.13× | −8.6% |
| Uniform | 21 | 4 | 1.34× | +2.8% | 1.61× | −10.9% |
| Uniform | 33 | 1 | 1.46× | +0.1% | 2.06× | −6.4% |
| Uniform | 33 | 4 | 1.25× | +2.6% | 1.63× | −5.2% |
| Uniform | 101 | 1 | 1.64× | +0.1% | 2.90× | −4.6% |
| Uniform | 101 | 4 | 1.41× | +0.3% | 2.32× | −5.3% |
| Periodic | 21 | 1 | 0.91× | +1.3% | 1.09× | +6.9% |
| Periodic | 21 | 4 | 0.94× | +1.0% | 1.05× | +3.3% |

Each result uses five timed runs per binary. The timer includes counting, sorting
and TSV formatting with output sent to `/dev/null`. The RSS columns show
the percentage change from the respective baseline. Small differences on
the shortest runs are sensitive to scheduling.

[Method and times](docs/benchmarks.md) ·
[Previous V₄ comparison](docs/benchmark-before.csv) ·
[July comparison](docs/benchmark.csv)

## Verification

Run these checks from the source directory with Python 3.9 or later.
Only `make test-jellyfish` requires an installed copy of Jellyfish. The
published results can be checked without downloading the input files.

| Command | Coverage |
|---|---|
| `make test` | Independent string counts for all three modes at k = 1 through 127, exhaustive words through k = 7, overflow, worker consistency and packed-key sorting |
| `make test-sanitize` | The same checks under AddressSanitizer and UndefinedBehaviorSanitizer |
| `make test-jellyfish` | Canonical TSV and converted databases against Jellyfish at 13 k values, using an installed Jellyfish 2.3.1 |
| `make test-benchmarks` | Completeness of the real-data trials, published medians, malformed input checks and order-independent TSV comparison |

## License

MIT License. See [LICENSE](LICENSE).

## Citation

Yamagishi, Michel Eduardo Beleza. *Mathematical Grammar of Biology*.
SpringerBriefs in Mathematics. Springer, Cham, 2017.
[10.1007/978-3-319-62689-5](https://doi.org/10.1007/978-3-319-62689-5).
eBook ISBN: 978-3-319-62689-5. Softcover ISBN: 978-3-319-62688-8.

```bibtex
@book{yamagishi2017mathematical,
  author    = {Yamagishi, Michel Eduardo Beleza},
  title     = {Mathematical Grammar of Biology},
  series    = {SpringerBriefs in Mathematics},
  publisher = {Springer},
  address   = {Cham},
  year      = {2017},
  doi       = {10.1007/978-3-319-62689-5},
  isbn      = {978-3-319-62689-5}
}
```
