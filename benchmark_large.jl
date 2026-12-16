# julia --startup-file=no --threads=4,0 benchmark_large.jl [fresh-output-directory]
# Timed check_tiling calls. Family and stage checks are outside the timer.
include(joinpath(@__DIR__, "tile.jl"))
using .T2Tiling
using Random, Printf

const BASE_SEED = 20261214
const SIZES = (900, 9_000, 27_000, 90_000, 270_000, 810_000, 2_700_000)
const SPARSE_SIZES = (900, 27_000, 810_000)
const MODE_NAMES = ("sorted_serial", "sorted_auto", "shuffled_serial", "shuffled_auto")
const WARMUPS = 2

# One Int per residue block. Independently generated offsets permit
# collisions modulo m in :random but never duplicate elements.
function inputs(kind::Symbol, m::Int, seed::Int)
    rng = Xoshiro(seed)
    if kind == :full
        A = randperm(rng, m)
        for i in eachindex(A)
            A[i] = (i-1)*m + A[i]-1
        end
    elseif kind == :random
        A = [m*i + rand(rng, 0:m-1) for i in 0:m-1]
    elseif kind == :bad
        m % 6 == 0 || error("bad requires 6 | m")
        A = [a + 24k for k in 0:div(m,6)-1 for a in (0,1,2,4,5,6)]
    elseif kind == :gaps
        A = zeros(Int, m)
        step, block = 1, 1
        while block < m
            for digit in 1:29, i in 1:block
                A[digit*block+i] = digit*step + A[i]
            end
            block *= 30
            step *= 900
        end
    else
        error("Unknown input family")
    end
    # Identical permutations across families at a given size and instance.
    return A, shuffle!(Xoshiro(seed+1), copy(A))
end

function sampling(kind, m)
    if kind == :bad
        return (1, m == 27_000 ? 21 : m == 270_000 ? 11 : 7)
    elseif kind == :gaps
        return m == 900 ? (5,21) : m == 27_000 ? (5,7) : (1,7)
    end
    return m <= 27_000 ? (5,21) : m <= 90_000 ? (5,7) :
           m <= 270_000 ? (3,5) : m <= 810_000 ? (3,3) : (1,9)
end

# All input construction, permutation and recording are outside the timer.
@noinline function timed_call(A, threaded)
    t = time_ns()
    r = check_tiling(A; parallel=threaded)
    ns = Int(time_ns() - t)
    return ns, r.reason, r.workers
end

function trials!(raw, ns, workers, stages, kind, m, instance, rounds)
    seed = BASE_SEED + 100*m + 3*instance
    sorted, shuffled = inputs(kind, m, seed)
    rng = Xoshiro(seed+2)
    modes = collect(1:4)
    if instance == 1
        for _ in 1:WARMUPS, k in modes
            timed_call(k <= 2 ? sorted : shuffled, iseven(k))
        end
    end
    GC.gc()
    for round in 1:rounds
        shuffle!(rng, modes)
        for (pos,k) in enumerate(modes)
            elapsed, reason, ids = timed_call(k <= 2 ? sorted : shuffled, iseven(k))
            kind == :bad && @assert reason == :T2
            kind in (:full, :gaps) && @assert reason == :ok
            push!(ns[k], elapsed)
            union!(workers[k], ids)
            push!(stages[k], string(reason))
            if raw !== nothing
                println(raw, join((kind, m, instance, seed, round, pos, MODE_NAMES[k],
                                   elapsed, reason, join(ids, '+')), ','))
            end
        end
    end
    raw === nothing || flush(raw)
    return nothing
end

function measure(raw, summary, kind::Symbol, m::Int)
    instances, rounds = sampling(kind, m)
    ns = [Int[] for _ in 1:4]
    workers = [Set{Int}() for _ in 1:4]
    stages = [Set{String}() for _ in 1:4]
    for instance in 1:instances
        trials!(raw, ns, workers, stages, kind, m, instance, rounds)
    end
    median = zeros(4)
    for k in 1:4
        v = sort!(ns[k])
        n = length(v)
        median[k] = v[cld(n,2)] / 1e6
        if summary !== nothing
            println(summary, join((kind, m, MODE_NAMES[k], instances, rounds, n,
                v[cld(n,4)]/1e6, median[k], v[cld(3*n,4)]/1e6,
                join(sort!(collect(stages[k])), '+'), join(sort!(collect(workers[k])), '+')), ','))
        end
    end
    summary === nothing || flush(summary)
    @printf("%-7s %9d %5d %12.4f %12.4f %12.4f %12.4f %8.2fx   %-6s  %s\n",
        string(kind), m, instances*rounds, median[1], median[2], median[3], median[4],
        median[3]/median[4], join(sort!(collect(stages[4])), '+'),
        join(sort!(collect(workers[4])), '+'))
    flush(stdout)
end

function run_all(raw, summary)
    println("Julia ", VERSION, " | ", Sys.KERNEL, " ", Sys.ARCH, " | ", Sys.CPU_NAME)
    println("Default threads = ", Threads.nthreads(:default),
            ", interactive threads = ", Threads.nthreads(:interactive))
    println("check_tiling medians in milliseconds, ", WARMUPS,
            " untimed warm-ups per cell. Base seed = ", BASE_SEED, ".")
    println("Calls include copying, sorting if needed, deduplication and the reached decision stages.")
    println("Input construction, pre-shuffling, startup, JIT warm-up, I/O and complement listing excluded.")
    println("The last three columns concern shuffled data. n = repetitions per mode.")
    println("family          m     n   sorted_ser  sorted_auto  shuffle_ser shuffle_auto   speedup   stage   threads")
    raw === nothing || println(raw, "family,m,instance,seed,round,position,mode,ns,stage,thread_ids")
    summary === nothing || println(summary, "family,m,mode,instances,rounds,n,p25_ms,median_ms,p75_ms,stage,thread_ids")
    for m in SIZES
        for kind in (:full, :random)
            measure(raw, summary, kind, m)
        end
        m in SPARSE_SIZES && measure(raw, summary, :gaps, m)
        m in (27_000,270_000,2_700_000) && measure(raw, summary, :bad, m)
    end
    println("Peak process RSS (bytes): ", Sys.maxrss())
end

function main(args)
    Sys.WORD_SIZE == 64 || error("The largest data sets require 64-bit Julia.")
    isempty(args) && return run_all(nothing, nothing)
    length(args) == 1 || error("Supply at most one output directory.")
    dir = only(args)
    mkpath(dir)
    paths = [joinpath(dir, file) for file in ("samples.csv", "summary.csv")]
    any(ispath, paths) && error("CSV files already exist. Choose a new directory.")
    open(paths[1], "w") do raw
        open(paths[2], "w") do summary
            run_all(raw, summary)
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(ARGS)
end
