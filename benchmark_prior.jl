# Companion to Table 2 of "Testing integer tilings by counting residues".
# From this directory: julia --startup-file=no --threads=1,0 benchmark_prior.jl new-run
#                       julia --startup-file=no --threads=1,0 benchmark_prior.jl --check
include(joinpath(@__DIR__, "tile.jl"))
using .T2Tiling
using Printf, Random, SHA, LinearAlgebra
using Base.Checked: checked_sub, checked_mul

const LIMIT = 1 << 26
const WARMUPS = 2
const REPS = 21
const SEED = 20261216
const METHODS = (:window, :division, :residues)
const SOURCE_SHA = "eca7f7585014eb8097be0e9e24b8bbe7167d15ceab2535a31c776bdf12bff5a6"

# All three calls include the same copy, sorting, deduplication, translation
# and gcd reduction. On the timed sets the common factor is always one.
# Return the number of states actually visited as well as the verdict.
function window(A)
    x, _ = T2Tiling.normalized(A, nothing)
    length(x) == 1 && return (true, 1)
    D = last(x)
    D <= 26 || error("window table exceeds cap")
    past = sum(1 << (Int(x[i])-1) for i in 2:length(x))
    n = 1 << Int(D)
    stamps = zeros(Int32, n)
    t = Int32(0)
    for initial in 0:n-1
        stamps[initial+1] == 0 || continue
        before, state = t, initial
        while stamps[state+1] == 0
            t += Int32(1)
            stamps[state+1] = t
            bit = 1 - count_ones(state & past)
            if bit < 0
                state = -1
                break
            end
            state = ((state << 1) | bit) & (n-1)
        end
        # The first repeated state must be on the current path.
        state >= 0 && stamps[state+1] > before && return (true, Int(t))
    end
    return (false, Int(t))
end

# The test below is a variant of the cyclotomic-divisor approach, not a
# transcript of an earlier implementation. Only benchmark inputs are intended.
# Phi_{rp}(x) = Phi_r(x^p)/Phi_r(x) for p prime and p not dividing r.
# Store the degree and lower nonzero coefficients of Phi_r, r squarefree.
struct Divisor
    degree::Int
    terms::Vector{Tuple{Int,Int}}
end
function radical_mask(primes)
    a = ones(Int, first(primes))
    for p in Iterators.drop(primes, 1)
        n = length(a)-1
        u = zeros(Int, p*n+1)
        u[1:p:end] .= a
        b = zeros(Int, (p-1)*n+1)
        for k in (p-1)*n:-1:0
            c = b[k+1] = u[k+n+1]
            iszero(c) && continue
            for i in 1:n
                u[k+i] = checked_sub(u[k+i], checked_mul(c, a[i]))
            end
        end
        @assert all(iszero, @view(u[1:n])) && last(b) == 1
        a = b
    end
    return Divisor(length(a)-1, [(i-1,a[i]) for i in 1:length(a)-1 if !iszero(a[i])])
end

# Fold at d before division. For r = rad(d), Q = d/r, divide by Phi_r(x^Q).
# The polynomial is monic. The leading coefficient is discarded at each
# step, so only lower nonzero terms need arithmetic. Coefficients are checked.
function divides!(buf, x, d::Int, Q::Int, phi::Divisor)
    len = min(last(x)+1, d)
    len <= LIMIT || error("folded vector exceeds cap")
    degree = checked_mul(Q, phi.degree)
    degree < len || return false
    resize!(buf, len)
    fill!(buf, 0)
    if d > last(x)
        for a in x
            buf[a+1] = 1  # x is distinct
        end
    else
        for a in x
            i = rem(a,d)+1
            buf[i] += 1   # bounded by length(x)
        end
    end
    for i in len:-1:degree+1
        lead = buf[i]
        iszero(lead) && continue
        for (k,c) in phi.terms
            j = i - degree + k*Q
            buf[j] = checked_sub(buf[j], checked_mul(lead,c))
        end
    end
    return all(iszero, @view(buf[1:degree]))
end

# The factor list is in ascending prime order. The coefficient buffer and
# cached squarefree polynomial masks are local to this call.
function division(A)
    x, _ = T2Tiling.normalized(A, nothing)
    m = length(x)
    m == 1 && return true
    D = last(x)
    D < LIMIT || error("large case requires the cap certificate below")
    factors = T2Tiling.factor_size(m)
    f = Int[]
    levels = Vector{Vector{Int}}()
    for (p,e) in factors
        phi = radical_mask((p,))
        hits = Int[]
        Q = 1
        while Q <= div(D,p-1)
            d = checked_mul(Q,p)
            if divides!(f,x,d,Q,phi)
                push!(hits,d)
                length(hits) == e && break
            end
            Q = d
        end
        length(hits) == e || return false
        push!(levels, [1; hits])
    end
    length(factors) == 1 && return true
    cache = Dict{Int,Divisor}()
    for powers in Iterators.product(levels...)
        count(>(1), powers) >= 2 || continue
        r, Q, degree = 1, 1, 1
        for i in eachindex(factors)
            powers[i] == 1 && continue
            p = first(factors[i])
            P = div(powers[i],p)
            degree = checked_mul(degree,checked_mul(p-1,P))
            degree > D && return false
            r = checked_mul(r,p)
            Q = checked_mul(Q,P)
        end
        phi = get!(cache, r) do
            radical_mask([p for (p,_) in factors if r%p == 0])
        end
        divides!(f,x,checked_mul(Q,r),Q,phi) || return false
    end
    return true
end

# For the two very large inputs, prove BEFORE timing that the first prime
# reaches d = 2^27. Reduction modulo Phi_{2^j} = x^(2^(j-1))+1 amounts to
# subtracting the upper half of the fold from the lower half. This untimed
# sparse check is not part of the dense implementation or a timed rejection.
function cap_certificate(x)
    m, D = length(x), last(x)
    @assert iseven(m) && D >= 2LIMIT-1
    hits = 0
    for j in 1:26
        Q = 1 << (j-1)
        z = Dict{Int,Int}()
        for a in x
            v = Int(mod(a,2Q))
            i = v % Q
            z[i] = get(z,i,0) + (v<Q ? 1 : -1)
        end
        hits += all(iszero, values(z))
    end
    @assert hits < trailing_zeros(m)
    return hits
end

function gaps(k)
    a = [0]
    for i in 0:k-1
        a = [u+900^i*v for v in 0:29 for u in a]
    end
    return a
end
function random_case(m)
    # Exactly the first instance in benchmark_large.jl, without shuffling.
    rng = Xoshiro(20261214 + 100m + 3)
    return [m*i + rand(rng,0:m-1) for i in 0:m-1]
end
function wide(h)
    H = h > 60 ? big(2)^h : 2^h
    return vcat(collect(0:29), 15H .+ (0:29))
end
cases() = [
    ("Aprime",   [0,1,2,12,13,14], :ok),
    ("Eplus",    [0,1,2,24,25,26], :ok),
    ("Eminus",   [0,1,4,5,6,26], :T2),
    ("gaps900",  gaps(2), :ok),
    ("gaps27k",  gaps(3), :ok),
    ("rand900",  random_case(900), :T1),
    ("rand27k",  random_case(27000), :T1),
    ("wide12",   wide(12), :ok),
    ("wide20",   wide(20), :ok),
    ("wide2000", wide(2000), :ok)
]
const TEX = [raw"$A'$", raw"$E_+$", raw"$E_-$",
             raw"\texttt{gaps}", raw"\texttt{gaps}",
             raw"\texttt{random}", raw"\texttt{random}",
             raw"\texttt{wide+} ($h=12$)", raw"\texttt{wide+} ($h=20$)",
             raw"\texttt{wide+} ($h=2000$)"]

function self_test()
    n = 0
    for u in 0:(1<<12)-1
        A = [0; [i for i in 1:12 if !iszero(u & (1<<(i-1)))]]
        answer = check_tiling(A; parallel=false).ok
        @assert first(window(A)) == division(A) == answer
        n += answer
    end
    @assert n == 211
    println("All 4096 normalized sets of diameter at most 12 agree (211 tiles).")
end

function prepare(i,A,stage)
    @assert issorted(A) && allunique(A)
    x,g = T2Tiling.normalized(A, nothing)
    @assert isone(g)
    D = last(x)
    @assert check_tiling(A; parallel=false).reason == stage
    methods = Symbol[]
    D <= 26 && push!(methods,:window)
    if D < LIMIT
        push!(methods,:division)
    else
        # A large D alone never licenses a dash. Prove the cap is crossed.
        @assert i in (7,10)
        cap_certificate(x)
    end
    push!(methods,:residues)
    return D, methods
end

const HEADER = "case,round,position,method,ns,verdict,visited"
const COLS = "case,m,D,stage,input_sha256,method,status,n,p25_ns,median_ns,p75_ns,visited"
input_hash(A) = bytes2hex(sha256(join(A,",")))
schedule_seed(i,m) = SEED + 100i + m
expected_visits(i) = (24,48,1<<26)[i]
residues(A) = (check_tiling(A; parallel=false).ok,0)
folded(A) = (division(A),0)

# Dispatch into a specialized timer before starting the clock. Keep normal
# allocations and GC inside the interval. Exclude generation, checks and I/O.
@noinline function timed(fn::F, A::Vector{T}) where {F,T}
    t = time_ns()
    ok, visited = fn(A)
    ns = Int(time_ns() - t)
    return ns,ok,visited
end
function timed_method(method,A)
    method === :window && return timed(window,A)
    method === :division && return timed(folded,A)
    method === :residues && return timed(residues,A)
    error("unknown method")
end
function measure_case(io,i,id,A,stage)
    D, methods = prepare(i,A,stage)
    rng = Xoshiro(schedule_seed(i,length(A)))
    checksum = input_hash(A)
    GC.gc()
    for round in (1-WARMUPS):REPS
        shuffle!(rng,methods)
        for (pos,method) in enumerate(methods)
            ns,ok,visits = timed_method(method,A)
            @assert ok == (stage == :ok) && ns > 0
            @assert visits == (method == :window ? expected_visits(i) : 0)
            round <= 0 && continue
            println(io, join((id,round,pos,method,ns,ok,visits),','))
        end
    end
    @assert input_hash(A) == checksum
    flush(io)
    println("Completed ",id," (",REPS*length(methods)," calls).")
    flush(stdout)
end

# Replay the order, check the verdict and visit count of every row, then
# recompute the nearest-rank quartiles and the exact LaTeX rows from disk.
grouped(n) = replace(string(n),r"(?<=\d)(?=(?:\d{3})+$)" => raw"\,")
math(s) = "\$"*s*"\$"
function summarize(dir; check)
    lines = readlines(joinpath(dir,"prior_samples.csv"))
    @assert lines[1] == HEADER
    line = 1
    summary,tex = IOBuffer(),IOBuffer()
    println(summary,COLS)
    groups = 0
    for (i,(id,A,stage)) in enumerate(cases())
        D,methods = prepare(i,A,stage)
        m = length(A)
        rng = Xoshiro(schedule_seed(i,m))
        times = Dict(k=>Int[] for k in methods)
        for round in (1-WARMUPS):REPS
            shuffle!(rng,methods)
            round <= 0 && continue
            for (pos,k) in enumerate(methods)
                line += 1
                fields = split(lines[line],',')
                @assert length(fields) == 7
                @assert fields[1:4] == [id,string(round),string(pos),string(k)]
                ns = parse(Int,fields[5])
                @assert ns>0 && fields[6] == string(stage == :ok)
                @assert parse(Int,fields[7]) == (k == :window ? expected_visits(i) : 0)
                push!(times[k],ns)
            end
        end
        diameter = i==10 ? raw"15\cdot2^{2000}+29" : grouped(D)
        @assert i!=10 || D == 15*big(2)^2000+29
        row = [TEX[i],math(grouped(m)),math(diameter),string(stage)]
        sig = input_hash(A)
        for k in METHODS
            fields = (id,m,D,stage,sig,k)
            if !haskey(times,k)
                cap = k==:window ? "state_cap" : "fold_cap"
                println(summary,join((fields...,cap,0,"","","",""),','))
                push!(row,"---")
                continue
            end
            t = sort!(times[k])
            @assert length(t)==REPS
            q = [t[cld(REPS*j,4)] for j in 1:3]
            v = k==:window ? string(expected_visits(i)) : ""
            println(summary,join((fields...,"measured",REPS,q...,v),','))
            push!(row,@sprintf("%.4f",q[2]/1e6))
            groups += 1
        end
        println(tex,join(row," & ")," \\\\")
    end
    @assert line == length(lines) && groups==21 && line==1+groups*REPS
    for (name,data) in (("prior_summary.csv",summary),("prior_rows.tex",tex))
        body = take!(data)
        path = joinpath(dir,name)
        if check
            @assert read(path)==body
        else
            write(path,body)
        end
    end
    println(check ? "Verified " : "Generated ",groups," medians from ",line-1,
            " recorded calls, 9 cap exclusions, 10 table rows.")
end

function main(args)
    length(args)==1 || error("Supply --check or a fresh output directory.")
    @assert Sys.WORD_SIZE == 64
    @assert bytes2hex(sha256(read(joinpath(@__DIR__,"tile.jl")))) == SOURCE_SHA
    @assert Threads.nthreads(:default) == 1 && Threads.nthreads(:interactive) == 0
    BLAS.set_num_threads(1)
    println("Julia ",VERSION," | ",Sys.CPU_NAME," | ",Sys.KERNEL," ",Sys.ARCH,
            " | Julia threads 1,0 | BLAS ",BLAS.get_num_threads())
    println(WARMUPS," warm-up and ",REPS," measured rounds, Xoshiro base ",SEED,
            ", state/array cap ",LIMIT)
    check = only(args)=="--check"
    dir = check ? joinpath(@__DIR__,"performance") : abspath(only(args))
    if !check
        startswith(only(args),"-") && error("unknown option")
        ispath(dir) && error("Choose a fresh output directory.")
        mkpath(dir)
    end
    self_test()
    if !check
        open(joinpath(dir,"prior_samples.csv"),"w") do io
            println(io,HEADER)
            for (i,(id,A,stage)) in enumerate(cases())
                measure_case(io,i,id,A,stage)
            end
        end
    end
    summarize(dir;check)
    println("Peak process RSS (bytes): ",Sys.maxrss())
end

abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS)
