# Paired benchmarks against earlier v4mer versions

On 15 December 2026 we tested the optimized build (`cb13edc`) against
two earlier implementations. Each comparison alternates the two binaries
on the same synthetic inputs. See the [real-data report](real-benchmarks.md)
for the comparison against Jellyfish.

## Which sources were tested

| Version | Local revision | SHA-256 of the tested executable |
|---|---|---|
| Optimized V₄ | `cb13edc` | `7240921418b346b6b2a7a99ec16122c747fed4709e8c2f8096f7c9fa1fe46ada` |
| Previous V₄ | `d4c1a6c` | `6ea53a2814c61d259818fdb735ea65b9db56949a387c0f84e22df70203d31c0f` |
| July parallel package | `0fd660d` | `e14af88cc5681af77edcdd4a1631432eb4b8eda2975cf7f4016b805dc1359677` |

The previous V₄ baseline already includes the two-counter projection,
the orbit bound and the spectrum mode. Its rebuilt binary matched the one
used for the [previous real-data measurements](previous-medians.csv).

The July baseline is the local `v4mer-2026-07-16` package. Its README matched
the parallel version on [GitHub](https://github.com/michelyamagishi/v4mer).
The remote commit for that package could not be verified. The revision
labels above identify the local development history. A source-only upload
may have different commit IDs. Executable hashes depend on the build host
and toolchain.

### Source checksums for the baselines

```text
# Previous V4
c247f489f347e5b253fabf30738e361529be7847060df7b89ef7eb16f2c80a9e  v4mer.cpp
8085565ca7617dd656ecb66feb42c29178da990788d8566012c1bc96f55bad3a  v4mer_core.hpp

# July parallel package
61017ffecc8c87c599820b0ba4bf8a4050f8a2a7594be64d44bdffb5bd3920ac  v4mer.cpp
cfd930b903d83aa4af38b0c3e6d0224921510a4925455dc484ef4805e2617d49  v4mer_core.hpp
```

## Protocol

Each FASTA contains 3,000,000 synthetic bases wrapped at 80 characters.
The uniform sequence uses Python's random generator seeded with 144.
The periodic sequence repeats ACGTTGCA. Each test first writes and compares
complete files byte for byte. The subsequent runs alternate the order of the
two programs. Times are medians of five wall-clock measurements, including
program startup, counting, sorting, TSV formatting and writing to `/dev/null`.
The check excludes physical output storage from the timed trials. Peak RSS
is the median reported by GNU time for each executable.

We used an Intel Core i7-10700, Linux, GCC 15.2.0, C++17,
`-O3 -march=native -flto`, zlib, pthreads and Python 3.9.7. Timings cover
default canonical mode. The optimized executable ran separately for each
baseline. Its times can therefore differ between the two tables.

Each speedup divides the baseline time by the optimized time before
rounding. RSS changes are relative to that baseline. All 20 output
comparisons passed. On short runs, scheduling and process startup can
dominate small differences.

## Optimized vs. previous V₄

[Times in seconds and peak memory in KiB](benchmark-before.csv)

| Input | k | Workers | Previous (s) | Optimized (s) | Speedup | RSS change |
|---|---:|---:|---:|---:|---:|---:|
| Uniform | 10 | 1 | 0.1432 | 0.1047 | 1.37× | +0.4% |
| Uniform | 10 | 4 | 0.0523 | 0.0389 | 1.34× | +0.3% |
| Uniform | 21 | 1 | 0.4725 | 0.2978 | 1.59× | +2.6% |
| Uniform | 21 | 4 | 0.1675 | 0.1252 | 1.34× | +2.8% |
| Uniform | 33 | 1 | 0.5533 | 0.3779 | 1.46× | +0.1% |
| Uniform | 33 | 4 | 0.1886 | 0.1512 | 1.25× | +2.6% |
| Uniform | 101 | 1 | 0.7867 | 0.4783 | 1.64× | +0.1% |
| Uniform | 101 | 4 | 0.2508 | 0.1779 | 1.41× | +0.3% |
| Periodic | 21 | 1 | 0.0351 | 0.0386 | 0.91× | +1.3% |
| Periodic | 21 | 4 | 0.0126 | 0.0135 | 0.94× | +1.0% |

### Changes tested in this pass

* Workers now combine repetitive updates by orbit and output channel.
  Both analysis modes retain separate counts for each distinct member.
* Each worker buffers up to 128 updates per shard, removing the search
  for the largest pending batch. The initial memory estimate accounts for
  that bound once per shard. During a batch, the worker prefetches the home
  slot 12 updates ahead. At the home slot, the probe distance is zero,
  so the worker can skip computing the resident key's probe distance.
* The rolling window fills and advances with the same pair of shifts.
  Its high offset depends only on k.
* The sorter groups large shards by up to two leading bytes in place and
  orders each group by the entire packed key. The formatter decodes full
  32-base words and appends single-digit canonical rows in one operation.

## Optimized vs. July 2026

[Times in seconds and peak memory in KiB](benchmark.csv)

| Input | k | Workers | July (s) | Optimized (s) | Speedup | RSS change |
|---|---:|---:|---:|---:|---:|---:|
| Uniform | 10 | 1 | 0.1876 | 0.1054 | 1.78× | −44.5% |
| Uniform | 10 | 4 | 0.0572 | 0.0392 | 1.46× | −44.8% |
| Uniform | 21 | 1 | 0.6340 | 0.2973 | 2.13× | −8.6% |
| Uniform | 21 | 4 | 0.1977 | 0.1227 | 1.61× | −10.9% |
| Uniform | 33 | 1 | 0.7772 | 0.3772 | 2.06× | −6.4% |
| Uniform | 33 | 4 | 0.2435 | 0.1494 | 1.63× | −5.2% |
| Uniform | 101 | 1 | 1.3804 | 0.4765 | 2.90× | −4.6% |
| Uniform | 101 | 4 | 0.4051 | 0.1748 | 2.32× | −5.3% |
| Periodic | 21 | 1 | 0.0419 | 0.0386 | 1.09× | +6.9% |
| Periodic | 21 | 4 | 0.0141 | 0.0134 | 1.05× | +3.3% |

### Earlier V₄ changes also included in this comparison

* The group projection shrinks the default slots from 12/20/28/36 to
  10/18/26/34 bytes across the four key widths. The analysis modes use the
  original four counters. Byte copies keep 64-bit key accesses aligned.
* The exact orbit bound limits initial allocation for short words. When the
  estimate reaches that bound and the budget allows, extra slots reduce
  probe lengths. This trades part of the saving for faster lookups.
* The representative inequality avoids a comparison for each second key.
  Only positive rows get formatted. Packed keys sort by unsigned words and
  each lookup decodes four output bases.
* Robin Hood displacement uses the home bucket of each resident key.
  Input split points now retain valid bases across long FASTA comments.
  A failed output open or write releases workers safely.

The timings include all changes together. They do not isolate the cost or
benefit of any single optimization.

## Reproduction

Build the optimized executable with `make`. Supply a compiled baseline as
the first argument. The default settings reproduce the inputs, lengths,
worker counts and trial count. The script writes CSV to standard output.

```bash
make
python3 tests/benchmark.py /path/to/previous/v4mer ./v4mer > previous.csv
python3 tests/benchmark.py /path/to/july/v4mer ./v4mer > july.csv
```

With the original local Git history, the following commands build both
baselines in a temporary directory.

```bash
work=$(mktemp -d)
for revision in d4c1a6c 0fd660d
do
    mkdir "$work/$revision"
    git archive "$revision" | tar -xf - -C "$work/$revision"
    make -C "$work/$revision" v4mer
    python3 tests/benchmark.py "$work/$revision/v4mer" ./v4mer > "$work/$revision.csv"
done
```

See [verification](../README.md#verification) for the independent tests.
