# Reproducing the measurements

[T2Tiling](../README.md) · [中文测速说明](README_zh.md) · [Table 1 rows](paper-rows.tex) · [Table 2 rows](prior_rows.tex)

To check both archived tables and the indexing in Proposition 6.1, run the first command from the directory containing `tile.jl`. Use the second command for a fresh run of the full suite.

```sh
julia --startup-file=no --threads=4,0 reproduce.jl --check
julia --startup-file=no --threads=4,0 reproduce.jl new-run
```

For a fresh run, choose a directory that does not exist. To time one Table 1 workload, run `benchmark_large.jl my-run` or `benchmark_big.jl my-run` with the same Julia flags. Each refuses to replace its own CSVs. The short `benchmark.jl` example prints its results to standard output. `reproduce.jl --check` checks the enclosed files in a temporary directory without timing new calls.

## Table 1 · Measurement protocol

The recorded run used Apple M4, 16 GiB, 64-bit Julia 1.13.5 on Darwin, four default workers and zero interactive threads. Each benchmark ran separately. Serial means `parallel=false` within the same process. Auto lets the code select up to four workers. In particular, the 60-element inputs are processed serially in auto mode.

Each large or wide case starts with two untimed warm-ups per mode. Each measured round randomizes the order of the four combinations of sorted or pre-shuffled input and serial or auto scheduling. `time_ns` brackets the complete `check_tiling` call, including input copying, sorting if needed, merging equal entries, normalization, all stages reached and result construction. Ordinary GC within a call remains in the timing. Process startup, compilation warm-up, data generation, pre-shuffling, verification, I/O and complement enumeration are outside it.

The table reports medians of individual decision calls pooled within each mode and case. The separate membership measurements use batch averages. The nearest rank for quartile k is ceil(kn/4). For a fixed input repeated calls measure runtime variation. These samples are not independent draws from a population of all tiles.

## Machine integers

[Raw times](samples.csv) · [Summary](summary.csv) · [Run log](run.txt)

- `full` uses m·i + rᵢ for i from 0 to m−1 and a random permutation of residues modulo m.
- `random` samples each rᵢ independently with replacement. Every sampled set in this run failed T1.
- `gaps` uses every k-digit base-900 expansion with digits from 0 to 29 and m = 30^k.
- `bad` repeats the six-element set {0,1,2,4,5,6} at offsets 24j for 0 ≤ j < m/6. T1 holds, while the sum for order 24 equals 18(m/6)².

There are 20 cases, 80 timing groups and 3,808 calls. The script uses Xoshiro with seed 20261214 + 100m + 3i for instance i starting at 1. The next two seeds control shuffling and call order. Instances for deterministic families share the same sorted data. The sample file records seed, position, nanoseconds, stage and the worker IDs observed in the decision kernels.

## Wide integers

[Raw times](big_samples.csv) · [Summary](big_summary.csv) · [Run log](big_run.txt)

For H = 2^b with b in {100,500,1000,2000}, use [0,29] and its translate by cH. All 60 integers are distinct and the gcd is 1. The case c=15 tiles with period 30H. For c=1, T1 holds and the sum at order 6H equals 180. The paper labels b=2000 with `wide+` and `wide-`. Shuffle seed 20261215 + 100b + c is followed by the next seed for scheduling.

The four decision modes contribute 672 records. The other 252 records measure three operations only for c=15. `scan_p2` and `filter_p2` time the two searches at p=2 in isolation with reusable buffers. `membership` times 1,000 alternating calls on 15(H−2) and 15H with a precomputed result. Divide batch nanoseconds by batch size before converting to milliseconds. The paper reports the median batch average in microseconds per query. Each group has 21 timed repetitions. The timings illustrate these inputs and do not establish an asymptotic speedup.

For the isolated searches, both routines in `benchmark_big.jl` receive the same sorted `BigInt` input. The `filter_p2` measurements call `screened_levels!`, which uses `trailing_zeros` and the stopping rule. The `scan_p2` measurements call `scan_levels!`, which recomputes remainders level by level until the stopping rule applies. Neither measures the incremental scan in the paper's bit analysis. The decision timings in the table include the full `check_tiling` call.

### Reading the `wide+` measurements in Section 7.3

The input consists of two blocks of 30 integers separated by a translation of 15 × 2^2000. The CSV column `b` is the exponent called *h* in the paper. The five candidate levels for p = 2 are 1, 3, 4, 5 and 2001.

| CSV mode | What was timed | Median reported in the paper |
| --- | --- | ---: |
| `sorted_auto` | Complete decision on sorted input | 0.1536 ms |
| `filter_p2` | Search at p = 2 with candidate screening | 0.044 ms |
| `scan_p2` | Search at p = 2 with direct remainders at consecutive levels | 9.51 ms |
| `membership` | One query, averaged within each batch of 1,000 | 0.68 µs |

## Table 1 · Cross-checks

[Statistics and index audit](verification.txt) · [Paper rows](paper-rows.tex) · [Basic timings](basic_run.txt)

The small example uses m·i² + i with three warm-ups and 21 calls per mode. `verify_results.jl` independently recomputes every group count, stage and quartile from the two raw CSVs and emits the table body. `test/slots.jl` uses synthetic marked exponents 1,3,…,2e−1. It compares mixed-radix decoding against direct factor-by-factor expansion on 4,101 cardinalities. It checks the indexing rule of Proposition 6.1, independently of the program's scheduler.

## Table 2 · Serial comparison (Section 7.4)

[Raw calls](prior_samples.csv) · [Summary](prior_summary.csv) · [Table rows](prior_rows.tex) · [Run log](prior_run.txt)

From the repository root, the first command checks Table 2 and the second provides an independent cross-check. Both are included in `reproduce.jl --check`. The third command collects a new run in a fresh directory.

```sh
julia --startup-file=no --threads=1,0 benchmark_prior.jl --check
julia --startup-file=no --threads=1,0 audit_table.jl
julia --startup-file=no --threads=1,0 benchmark_prior.jl my-run
```

[The comparison script](../benchmark_prior.jl) specifies ten sorted sets. The `gaps` and `random` rows use the first inputs of sizes 900 and 27,000 from the original generators. The `wide+` rows use h = 12, 20 and 2000. These are separate measurements from Table 1, with one Julia computation thread, zero interactive threads and one BLAS thread. The machine and Julia version are the same.

Each row uses two warm-up rounds followed by 21 measured rounds. Each round shuffles the eligible methods with Xoshiro seeded once per row by 20261216 + 100i + m, where i starts at 1. Each timed call includes a private input copy, normalization, allocations and usual garbage collection. Input generation, scheduling, checks and file I/O are outside the interval.

| Method | Implementation | Per-array limit |
| --- | --- | --- |
| Window | Search the Section 7.2 graph from state zero, then in increasing order. Stop at the first cycle. | 2^26 timestamps of 32 bits each (256 MiB) |
| Division | Fold the mask and divide by the required monic cyclotomic polynomials using checked coefficient arithmetic. | 2^26 signed 64-bit coefficients (512 MiB) |
| Residues | Call `check_tiling(A; parallel=false)` and read the verdict. | Neither array is used |

Seven window searches and two divisions exceed the specified limits. A dash marks a skipped timing. It implies neither a negative verdict nor a timeout. The run log reports peak memory for the entire process separately.

The raw CSV contains 441 calls in chronological order. Times are integer nanoseconds. The summary records input hashes, outcomes, omission reasons and quartiles at ranks 6, 11 and 16. Divide each median by 1,000,000 and round to four decimal places for the table in milliseconds. The 21 medians describe repeated calls on fixed inputs.

The check verifies agreement on 4,096 small sets, checks call order and regenerates the summary and table. [The independent audit](../audit_table.jl) compares four inputs with the original generators and recorded seeds. It also checks the medians, the nine dashes and the two examples of diameter 26. It uses sorted residue multisets to verify the two omitted divisions.
