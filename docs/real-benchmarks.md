# Canonical counting on the four original inputs

The [README](../README.md#complete-four-thread-comparison) shows the four-thread
comparison. The [case medians](real-medians.csv) cover all four thread settings.
The [trial data](real-trials.csv) include wall time, peak resident memory,
v4mer phase timings, TSV byte lengths and the number of rows checked in each
full comparison.

## Implementations

We ran the V₄ implementation from commit `cb13edc` on 15 December 2026.
The executable was rebuilt from the sources in this distribution. The build
used GCC 15.2.0 on x86-64 Linux with `-std=c++17 -O3 -march=native -flto`,
zlib and pthreads. The other executable was Jellyfish 2.3.1. The test
host had an Intel Core i7-10700 with eight cores, 16 hardware threads
and approximately 31 GiB of physical memory.

| File | SHA-256 |
|---|---|
| `v4mer.cpp` | `24be6bab1326ec84d85f801c4de161e6fef2a4aa45f137391d268a6ea05dba19` |
| `v4mer_core.hpp` | `62da5137eba36d3478a427844801fcec4ce64a64a198c3533dfcd80641137c87` |
| Tested `v4mer` executable | `7240921418b346b6b2a7a99ec16122c747fed4709e8c2f8096f7c9fa1fe46ada` |

## Inputs

The four files contain three distinct sequence datasets. The decompressed
MT147 file matched the plain FASTQ byte for byte. The two MT147 runs show
how the input format affects timing. The source distribution includes
[input checksums](real-inputs.sha256) and excludes the sequence files.

| Label | Format | Sequence bases | File bytes | Jellyfish hash size requested |
|---|---|---:|---:|---:|
| Arcopilus | FASTA | 33,854,371 | 34,426,920 | 44,010,682 |
| HuRef chr22 | FASTA | 34,107,095 | 34,594,455 | 44,339,223 |
| MT147 | FASTQ | 98,839,170 | 242,728,802 | 128,490,921 |
| MT147 gzip | FASTQ.gz | 98,839,170 | 52,324,486 | 128,490,921 |

## What the timer covers

Each tool received the same input path, k and requested worker count. The
[runner](../tests/benchmark_real.py) ran one tool at a time. In the first
trial v4mer ran first. In the second trial Jellyfish ran first. The worker
settings ran in the order 4, 1, 2, 8. We used k = 21, 31, 33, 57 and 101.

* **v4mer** read the input, counted in default canonical mode and wrote
  two-column TSV. The program's internal timers measure counting and output
  separately. Startup and other work can make wall time longer than their sum.
* **Jellyfish** ran `count -C` and then `dump -c -t` to produce the same TSV
  fields. We requested a hash size of 1.30 times the number of input bases,
  rounded down. Jellyfish received compressed input through `gzip -dc` and
  a pipe. v4mer used its internal gzip reader. Decompression was timed.
* Both tools wrote complete files to the same RAM-backed temporary filesystem.
  The timed Jellyfish run included writing and rereading its intermediate
  database. File removal and correctness checks ran outside the timed region.
  The times measure the cost of obtaining text counts. They include different
  amounts of serialization work and do not predict physical disk performance.

A monotonic clock measured elapsed seconds. GNU time recorded peak RSS
in KiB. For Jellyfish the reported peak is the maximum for the timed command
and its child processes. Concurrent pipeline processes can collectively
use more memory than the reported peak. Temporary filesystem usage is
separate from process RSS.

## How to read the numbers

A case fixes the input file, k and requested worker count. Each time and RSS
value is the median of two trials, equivalent to their arithmetic mean. Ratios
use the medians before display rounding. A small difference between two
medians can reflect run-to-run variation.

| Metric | Calculation |
|---|---|
| Speedup | Jellyfish wall time divided by v4mer wall time |
| RSS ratio | v4mer peak RSS divided by Jellyfish peak RSS |
| Four-thread counting speedup | v4mer's one-thread count time divided by its four-thread count time |
| Eight vs. four | 100 × (eight-thread wall time / four-thread wall time − 1) for v4mer |

The main comparison includes 80 cases and 320 timed runs. We computed the
median of the case speedups, giving each combination of input, k and worker
count equal weight. v4mer was faster in 80 cases with a median speedup of
4.01×. It used less peak RSS in 60 cases.

## Comparing the two V₄ versions

The [previous medians](previous-medians.csv) came from the earlier
`d4c1a6c` run on the same host. The comparison matches on file, k and
worker count. The inputs, hash size, output filesystem and trial protocol
were the same. The runs took place in separate sessions, so machine load
and caching may contribute to differences. See the [paired comparisons
with earlier versions](benchmarks.md) for tests that alternate binaries.

| Workers | Lower time | Total speedup | Counting speedup | Output speedup | RSS ratio |
|---|---:|---:|---:|---:|---:|
| 1 | 20/20 | 1.56× | 1.41× | 1.93× | 1.018 |
| 2 | 20/20 | 1.65× | 1.49× | 1.99× | 1.014 |
| 4 | 20/20 | 1.65× | 1.23× | 2.06× | 1.043 |
| 8 | 20/20 | 1.62× | 1.09× | 2.24× | 1.023 |
| All | 80/80 | 1.62× | 1.35× | 2.01× | 1.022 |

For each case, total speedup is the previous v4mer wall time divided by the
new time. The other time columns use the same calculation on the internal
counting and output phases. The memory column divides the new peak RSS by
the previous peak RSS. Each column reports the median across cases.

Elapsed time fell in all 80 cases with a median reduction of 38.3%.
The counting phase alone took less time in 71 cases. The output phase
improved in all 80. Peak RSS rose in 77 cases, with a median increase of
2.25% across the 80 cases. The largest increase was 11.6% on HuRef chr22
at k = 57 and four workers. The initial memory estimate governs admission
and can differ from the observed peak RSS.

## Timing variability

We ran [three extra paired trials](real-extra.csv) on HuRef chr22 and plain
MT147 at k = 21 with four workers, the cases rechecked in the previous
benchmark. We also included every case where either program's slower
trial time exceeded its faster time by more than 25%. We chose this rule
before the new run. Trial numbers 3 through 5 continued the alternating
order. Each five-trial median includes the original two trials.

Plain MT147 at k = 101 and four workers was the only additional case
selected by the threshold. Jellyfish took 11.057 s and 8.583 s in the two
original trials. v4mer took 2.717 s and 2.255 s.

| Input | k | Workers | v4mer (2) | Jellyfish (2) | Speedup (2) | v4mer (5) | Jellyfish (5) | Speedup (5) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| HuRef chr22 · FASTA | 21 | 4 | 0.950 | 5.237 | 5.51× | 0.926 | 5.218 | 5.63× |
| MT147 · FASTQ | 21 | 4 | 1.904 | 6.962 | 3.66× | 1.399 | 6.172 | 4.41× |
| MT147 · FASTQ | 101 | 4 | 2.486 | 9.820 | 3.95× | 1.535 | 7.240 | 4.72× |

Times are in seconds. Numbers in parentheses are trials per tool. Using
the five-trial medians for these three cases gives a median four-worker
speedup of 4.45× over Jellyfish, compared with 4.18× in the main table.
Across all 80 cases the corresponding values are 4.06× and 4.01×.
The main comparison uses two trials per tool throughout.

These extra measurements also affect the comparison between four and eight
workers. On plain MT147 at k = 21 and 101, the five-trial four-worker
medians of 1.399 s and 1.535 s were below the eight-worker medians of
1.454 s and 1.799 s. We did not rerun the eight-worker timings.

## Correctness checks

For the first four-thread trial of each input and k, the
[TSV checker](../tests/check_tsv.cpp) compared every key and count. It
indexed the first file by hash and checked the actual key bytes on each
lookup, so collisions cannot turn different keys into a match. It rejected
duplicate keys, different counts and unmatched rows. The outputs can appear
in different orders. All 20 comparisons passed, covering 555,740,242 rows
including both copies of MT147.

The `checked_rows` column records each full comparison on both paired records
in the trial CSV. Count each pair once. Empty cells denote trials that only
had their output sizes compared. The summary also checks that the byte
length is consistent across all worker counts and trials for each input and k.

## Reproducing the comparison

Use a Linux host with the build dependencies in the [README](../README.md),
Python 3.9 or later, Bash, GNU time at `/usr/bin/time`, gzip and Jellyfish 2.3.1.
Set `data` to the directory containing the four original files. The temporary
filesystem must hold both TSVs and the intermediate Jellyfish database.
This run used a 16 GiB tmpfs. The two largest TSVs together took 6.54 GiB.

```bash
data=/path/to/original/inputs
manifest="$PWD/docs/real-inputs.sha256"
(cd "$data" && sha256sum -c "$manifest")
make -B v4mer check-tsv
python3 tests/benchmark_real.py "$data" trials.csv
python3 tests/summarize_real.py trials.csv > medians.csv
```

Use a fresh CSV path for a new run. The runner appends results after each
completed pair. To resume an interrupted run with the same inputs, executables
and options, repeat the benchmark command with `--resume`. Use
`--threads 4` to run only the four-thread comparison. The first worker setting
in the list receives the full output checks.

To repeat the variability check, use the same input directory. The flag
`--include-previous` includes the two cases rechecked in the previous
version. The time threshold can select additional cases on any run.

```bash
python3 tests/benchmark_real.py "$data" extra.csv --repeat-noisy trials.csv --trials 3 --include-previous
cat trials.csv > pooled.csv
tail -n +2 extra.csv >> pooled.csv
python3 tests/summarize_real.py pooled.csv > pooled-medians.csv
```

To check the published results without the input files, run
`make test-benchmarks` from the source directory. To inspect the five-trial
medians directly, use the following commands.

```bash
python3 tests/summarize_real.py docs/real-trials.csv | cmp - docs/real-medians.csv
combined=$(mktemp)
cat docs/real-trials.csv > "$combined"
tail -n +2 docs/real-extra.csv >> "$combined"
python3 tests/summarize_real.py "$combined" | awk -F, 'NR == 1 || $4 == 5'
rm "$combined"
```

For direct comparisons with the two earlier versions, see the
[synthetic benchmark](benchmarks.md).
