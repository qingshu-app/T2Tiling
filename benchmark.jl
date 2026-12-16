# Run from this folder: julia --startup-file=no --threads=4,0 benchmark.jl
include(joinpath(@__DIR__, "tile.jl"))
using .T2Tiling
using Printf

# All entries have distinct residues mod m, so every example must tile
# with least period m. Construction and process startup are not timed.
function sample(A, parallel)
    t = time_ns()
    r = check_tiling(A; parallel=parallel)
    elapsed = (time_ns() - t) / 1e6
    @assert r.ok && r.period == length(A)
    return elapsed, r.workers
end

function measure(m, rounds)
    A = [(m*i+1)*i for i in 0:m-1]
    for _ in 1:3, parallel in (false, true)
        sample(A, parallel)
    end
    GC.gc()
    serial, threaded, seen = Float64[], Float64[], Int[]
    for k in 1:rounds
        for parallel in (isodd(k) ? (true,false) : (false,true))
            ms, ids = sample(A, parallel)
            if parallel
                push!(threaded, ms)
                append!(seen, ids)
            else
                push!(serial, ms)
            end
        end
    end
    mid = (rounds+1) ÷ 2
    s, p = sort!(serial)[mid], sort!(threaded)[mid]
    @printf("%9d   %11.3f   %11.3f    %6.2fx   %s\n",
            m, s, p, s/p, string(sort!(unique!(seen))))
end

function main()
    rounds = 21
    println("Julia ", VERSION, " | ", Sys.CPU_NAME, " | ", Sys.KERNEL, " ", Sys.ARCH)
    println("Default threads = ", Threads.nthreads(:default),
            ", interactive threads = ", Threads.nthreads(:interactive))
    println("A = [m*i^2+i for i in 0:m-1]. Each trial checks YES and N = m.")
    println("Median of ", rounds, " calls per mode, after 3 warm-ups per mode.")
    println("Includes input copy, normalization, T1, T2 and period computation.")
    println("Excludes process startup, compilation, I/O, data generation and listing B.")
    println("        m     serial_ms   threaded_ms    speedup   observed thread IDs")
    for m in (30030, 55440, 262144)
        measure(m, rounds)
    end
    println("Peak process RSS (bytes): ", Sys.maxrss())
end
main()
