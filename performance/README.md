# Reproducing the measurements

From the folder containing `tile.jl` run

```sh
julia --startup-file=no --threads=4,0 reproduce.jl new-run
```

Choose a directory that does not exist. To time just one workload, run `benchmark_large.jl my-run` or `benchmark_big.jl my-run` with the same Julia flags. Each refuses to replace its own CSVs. The short `benchmark.jl` example prints its results to standard output. `reproduce.jl --check` checks the enclosed files in a temporary directory without timing new calls.

## Measurement protocol

The recorded run used Apple M4, 16 GiB, 64-bit Julia 1.13.5 on Darwin, four default workers and zero interactive threads. Each benchmark ran separately. Serial means `parallel=false` within the same process. Auto lets the code select up to four workers. In particular, the 60-element inputs are processed serially in auto mode.

Each large or wide case starts with two untimed warm-ups per mode. Each measured round randomizes the order of the four combinations of sorted or pre-shuffled input and serial or auto scheduling. `time_ns` brackets the complete `check_tiling` call, including input copying, sorting if needed, merging equal entries, normalization, all stages reached and result construction. Ordinary GC within a call remains in the timing. Process startup, compilation warm-up, data generation, pre-shuffling, verification, I/O and complement enumeration are outside it.

Every median in the paper is computed from individual calls pooled within a mode and case. The nearest rank for quartile k is ceil(kn/4). For a fixed input repeated calls measure runtime variation. These samples are not independent draws from a population of all tiles.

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

The four decision modes contribute 672 records. The other 252 records measure three operations only for c=15. `scan_p2` and `filter_p2` time the two searches at p=2 in isolation with reusable buffers. `membership` times 1,000 alternating calls on 15(H−2) and 15H with a precomputed result. Divide batch nanoseconds by batch size before converting to milliseconds. The manual gives per-query microseconds. Each group has 21 timed repetitions. The timings illustrate these inputs and do not establish an asymptotic speedup.

## Cross-checks

[Statistics and index audit](verification.txt) · [Paper rows](paper-rows.tex) · [Basic timings](basic_run.txt)

The small example uses m·i² + i with three warm-ups and 21 calls per mode. `verify_results.jl` independently recomputes every group count, stage and quartile from the two raw CSVs and emits the table body. `test/slots.jl` uses synthetic marked exponents 1,3,…,2e−1. It compares mixed-radix decoding against direct factor-by-factor expansion on 4,101 cardinalities. It checks the indexing rule of Proposition 7.1, independently of the program's scheduler.

