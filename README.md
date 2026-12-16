# T2Tiling

T2Tiling decides whether a finite nonempty set tiles the integers or a specified cyclic group by translation. It uses exact integer arithmetic. For a tile, it computes the least attainable integer period and lets you query a complement without listing it.

This is the Julia implementation for *Testing integer tilings by counting residues* (manuscript v9).

[中文说明](README_zh.md) · [中文使用手册 (PDF)](docs/T2Tiling_zh.pdf) · [Benchmark protocol](performance/README.md) · [English supplementary archive](https://github.com/qingshu-app/T2Tiling/releases/download/v9/T2Tiling.zip)

## Try two sets with the same prime-power orders

Run the commands from the directory containing [`tile.jl`](tile.jl) with a 64-bit Julia installation. The tests and measurements used Julia 1.13.5. The decision routine uses Julia Base, and the tests and benchmarks require only standard libraries.

```sh
julia --threads=4,0 tile.jl --complement 0 1 2 12 13 14
julia --threads=4,0 tile.jl --details 0 1 2 4 5 6
julia --threads=4,0 tile.jl --mod 36 --details --file examples/positive.txt
```

```text
YES | m=6 | S={3,8} | N=24 | B_size=4 | B={0,3,9,18}
NO | m=6 | S={3,8} | failed=T2 | d=24 | R=18
NO | m=6 | M=36 | S={3,8} | N=24 | failed=period
```

The first two sets have the same prime-power orders, 3 and 8. The test at order 24 separates them. The first set tiles with period 24 and shifts 0, 3, 9 and 18. The second fails the mixed-order test (`T2`) with sum 18. The third command asks about the first set modulo 36. It fails because 24 does not divide 36 (`period`). A failure at `T1` means that a prime has too few successful levels.

## Input order and files

Omit the output options for just `YES` or `NO`. For several sets, try the [batch example](examples/batch.txt).

```sh
julia --threads=4,0 tile.jl --batch examples/batch.txt
julia --threads=4,0 tile.jl --help
```

Increasing, decreasing and shuffled input are all supported. Repetitions count once. In cyclic mode the program reduces modulo `M` before merging equal residues. The Julia API works on a private copy. See [the unsorted example](examples/unsorted.txt) for the same positive input in a different order.

Separate signed decimal integers by spaces or commas. Inputs may exceed 64 bits. Quote a surrounding pair of square brackets or braces in a shell. In files, `#` starts a comment. `--file` reads one set across lines, `--batch` reads one set per nonblank line and preserves the order of the results. Either accepts `-` for standard input. Decisions exit with status 0, including `NO`. Invalid input exits with status 2.

## Prime-power search (Section 7.1)

After translation and removal of the common factor, the program selects its search by the reduced diameter. For values that fit in a signed machine word it scans consecutive levels with direct remainders or a bit mask. For wider values it screens candidate levels using valuations, then checks the surviving levels by residue counts. Both searches use the stopping rule.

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

## A complement too large to enumerate

In the `wide+` example of Section 7.3 the input has just 60 elements, but the complement has 2^1999 shifts per period. In the same Julia session, query two shifts and retrieve the last one in index order.

```julia
H = big(2)^2000
A = vcat(big.(0:29), 15H .+ (0:29))
r = check_tiling(A)
@assert r.ok && r.period == 30H
@assert is_shift(r, 15*(H-2)) && !is_shift(r, 15H)
@assert is_shift(r, shift_at(r, div(H, 2)-1))
```

## Check the paper and reproduce the measurements

| Task | Command from the repository root |
| --- | --- |
| Verify Table 1 and the indexing in Proposition 6.1 using the archived data | `julia --startup-file=no --threads=4,0 reproduce.jl --check` |
| Run the decision and complement tests in Section 7.2 | `julia --startup-file=no --threads=4,0 --check-bounds=yes test/runtests.jl` |
| Run the tests and collect fresh measurements in a new directory | `julia --startup-file=no --threads=4,0 reproduce.jl new-run` |

The first command checks 3,808 [machine-integer records](performance/samples.csv) and 924 [wide-integer records](performance/big_samples.csv), regenerates the [12 table rows](performance/paper-rows.tex) and runs [the indexing check](test/slots.jl). It does no timing. The last command runs each workload in a fresh process. Choose a directory that does not yet exist. Times depend on hardware and load.

The [test log](test-results.txt) records 25,470 passing assertions. The shortest-cycle oracle found 211 tiles among 4,096 normalized integer sets. The cyclic exact-cover oracle found 520 among 8,178 nonempty subsets. [The indexing audit](performance/verification.txt) compares order, modulus and signed weight for 125,844 terms. These finite checks complement the proofs in the paper.

## Acknowledgement

As noted in the paper, ChatGPT assisted with the Julia implementation and computational checks.
