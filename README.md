# T2Tiling

Decide whether a finite nonempty set of integers tiles the integers by translation, or tiles a specified cyclic group. The program uses exact integer arithmetic. It accompanies *Testing integer tilings by counting residues*, revision 5.

[中文说明](README_zh.md) · [中文使用手册](docs/T2Tiling_使用手册_v4.pdf) · [Benchmark protocol](performance/README.md)

## Quick start

Use a 64-bit Julia installation. The measurements below used Julia 1.13.5. The decision code uses Julia Base and the tests and benchmarks use only standard libraries. Run the commands from the folder containing `tile.jl`.

```sh
julia --threads=4,0 tile.jl 0 1 2 12 13 14
julia --threads=4,0 tile.jl --complement 0 1 2 12 13 14
julia --threads=4,0 tile.jl --details 0 1 2 4 5 6
julia --threads=4,0 tile.jl --mod 36 --details --file examples/positive.txt
julia --threads=4,0 tile.jl --batch examples/batch.txt
```

The first call prints `YES`. The next three print

```text
YES | m=6 | S={3,8} | N=24 | B_size=4 | B={0,3,9,18}
NO | m=6 | S={3,8} | failed=T2 | d=24 | R=18
NO | m=6 | M=36 | S={3,8} | N=24 | failed=period
```

`T1` means that a required count of prime-power factors was missed. `T2` reports a failing mixed order `d` and its nonzero integer sum `R`. `period` means that the set of representatives tiles the integers but its least attainable period `N` does not divide the requested modulus.

### Input order and files

Increasing, decreasing and shuffled input are all supported. Repetitions count once. In cyclic mode the program reduces modulo `M` before merging equal residues. The Julia API works on a private copy. See [the unsorted example](examples/unsorted.txt) for the same positive input in a different order.

Use signed decimal integers separated by spaces or commas. Quote a surrounding pair of square brackets or braces in a shell. In files, `#` starts a comment. `--file` reads one set across lines, `--batch` reads one set per nonblank line and preserves the order of the results. Either accepts `-` for standard input. Decisions exit with status 0, including `NO`. Invalid input exits with status 2.

## Access a complement

```julia
include("tile.jl")
using .T2Tiling
A = [0, 1, 2, 12, 13, 14]
r = check_tiling(A)
@assert r.ok && r.period == 24
@assert !tiles(A; modulus=36)
@assert complement(r) == [0, 3, 9, 18]
@assert is_shift(r, -15)
@assert shift_at(r, 1) == 9
@assert shift_at(check_tiling(A; modulus=48), 5) == 33
```

Call the complement functions only on a successful result. `is_shift(r,t)` accepts any signed integer. `shift_at(r,k)` selects a single shift by a **zero-based CRT index**. The smallest prime varies fastest and each coordinate uses its free digits from low to high. The example has CRT order `0,9,18,3`. For a cyclic query the blocks follow in order of increasing multiples of `N`. The allowed index range starts at 0 and excludes `N/m`, or `M/m` in cyclic mode.

`complement(r)` lists shifts in numerical order. Its default size limit is 10,000 entries. The two direct queries need no list.

```sh
julia --threads=4,0 tile.jl --shift-at 1 --is-shift -15 0 1 2 12 13 14
# YES | shift[1]=9 | is_shift[-15]=true
```

On `NO` these options produce no query fields. On `YES` an out-of-range index is an input error. Batch queries apply to each positive row. Use `--help` for all options.

## Reproduce the paper

```sh
julia --startup-file=no --threads=4,0 reproduce.jl new-run
```

Choose a new directory. This runs the tests, the mixed-radix indexing audit, the three benchmarks and the raw-data checks in separate Julia processes. The two timing CSV pairs and `paper-rows.tex` are written under that directory. Times depend on hardware and load.

To check only the bundled CSVs, the printed table and the indexing rule, run `julia --startup-file=no --threads=4,0 reproduce.jl --check`. To run only the decision tests, use `julia --startup-file=no --threads=4,0 --check-bounds=yes test/runtests.jl`.

The [test log](test-results.txt) records 25,470 passing assertions. The shortest-cycle oracle found 211 tiles among 4,096 normalized integer sets. The cyclic exact-cover oracle found 520 among 8,178 nonempty subsets. [The indexing audit](performance/verification.txt) compares order, modulus and signed weight for 125,844 terms. These finite checks complement the proofs in the paper.

