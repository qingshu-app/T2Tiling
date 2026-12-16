# julia --startup-file=no --threads=4,0 benchmark_big.jl my-run
# Exact, coprime, 60-element sets. Query latencies are separate from decisions.
include(joinpath(@__DIR__, "tile.jl"))
using .T2Tiling
using Printf, Random

const EXPONENTS = (100, 500, 1000, 2000)
const REPS = 21
const WARMUPS = 2
const SEED = 20261215
const MODES = (:sorted_serial, :sorted_auto, :shuffled_serial, :shuffled_auto)

# The endpoints of the two intervals differ by c*H.  For c=1 the mixed
# order 6H fails.  For c=15 the set tiles with period 30H.
function big_input(b, c)
    H = big(1) << b
    A = vcat(big.(0:29), c*H .+ (0:29))
    @assert length(A) == 60 && gcd(A) == 1
    A, shuffle(Xoshiro(SEED + 100b + c), A), H
end

@noinline function decision(A, parallel)
    start = time_ns()
    r = check_tiling(A; parallel)
    return Int(time_ns() - start), r
end

@noinline function queries(r, left, right, count)
    seen = 0
    start = time_ns()
    for i in 1:count
        seen += is_shift(r, isodd(i) ? left : right)
    end
    ns = Int(time_ns() - start)
    @assert seen == div(count, 2)
    return ns
end

# Compare the two level searches only, with the same inputs and buffers.
# Neither time is an end-to-end decision.
@noinline function kernel(x, buf, screened)
    start = time_ns()
    levels = screened ? T2Tiling.screened_levels!(buf, x, 1, 2, 2) :
        T2Tiling.scan_levels!(buf, x, 1, 2, 2, 1, Int[])
    return Int(time_ns()-start), levels.hits
end

function verify(r, c, H)
    @assert r.orders == [2,3,5,2H]
    if c == 15
        @assert r.ok && r.period == 30H
    else
        @assert r.reason == :T2 && r.failed_order == 6H && r.trace_value == 180
    end
end

function measure(raw, summary, b, c)
    A, perm, H = big_input(b, c)
    rng = Xoshiro(SEED + 100b + c + 1)
    modes = collect(MODES)
    modes_extra = c == 15 ? [:membership, :scan_p2, :filter_p2] : Symbol[]
    r = check_tiling(A)
    verify(r, c, H)
    yes, no = 15*(H-2), 15H
    if c == 15
        @assert is_shift(r,yes) && !is_shift(r,no)
    end
    bufs = (T2Tiling.Scratch(BigInt), T2Tiling.Scratch(BigInt))
    stats = Dict(mode => Int[] for mode in (modes...,modes_extra...))
    GC.gc()
    for j in (1-WARMUPS):REPS
        shuffle!(rng,modes)
        shuffle!(rng,modes_extra)
        for (i, mode) in enumerate((modes...,modes_extra...))
            batch = 1
            if mode === :membership
                batch = 1000
                ns = queries(r,yes,no,batch)
            elseif mode in (:scan_p2,:filter_p2)
                filter = mode === :filter_p2
                ns, hits = kernel(A,bufs[1+Int(filter)],filter)
                @assert hits == [1,b+1]
            else
                data = mode in (:sorted_auto,:sorted_serial) ? A : perm
                ns, test = decision(data, mode in (:sorted_auto,:shuffled_auto))
                verify(test,c,H)
            end
            j > 0 || continue
            push!(stats[mode],ns)
            println(raw, join((b,c,60,j,i,mode,ns,batch,r.reason),','))
        end
    end
    for mode in (MODES...,modes_extra...)
        T = sort!(stats[mode])
        batch = mode == :membership ? 1000 : 1
        n = length(T)
        qs = [T[cld(k*n,4)] / (batch * 1e6) for k in (1,2,3)]
        println(summary,join((b,c,60,mode,n,batch,qs...,r.reason),','))
        @printf("%4d %2d   %-17s  %10.6f ms    %s\n", b,c,mode,qs[2],r.reason)
    end
    flush(raw)
    flush(summary)
    flush(stdout)
end

function main(args)
    length(args) == 1 || error("Supply an output directory.")
    dir = only(args)
    mkpath(dir)
    paths = [joinpath(dir, name) for name in ("big_samples.csv","big_summary.csv")]
    any(ispath,paths) && error("Use a fresh directory. Data already exist.")
    println("Julia ", VERSION, " | ", Sys.CPU_NAME," | ",Sys.KERNEL, " ",Sys.ARCH,
            " | threads ", Threads.nthreads(:default), ",", Threads.nthreads(:interactive))
    println("m=60, gcd=1, H=2^b, A=[0,29] union (cH + [0,29]). Seed ", SEED)
    println("Two warm-ups. Median of 21 measurements. Membership batches alternate 1000 queries.")
    println("scan_p2 and filter_p2 are level-search timings only. Check complete decisions separately.")
    open(paths[1],"w") do raw
        open(paths[2],"w") do summary
            println(raw,"b,c,m,round,position,mode,ns,batch,stage")
            println(summary,"b,c,m,mode,n,batch,p25_ms,median_ms,p75_ms,stage")
            for b in EXPONENTS, c in (15,1)
                measure(raw,summary,b,c)
            end
        end
    end
    println("Peak process RSS (bytes): ", Sys.maxrss())
end
abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)

