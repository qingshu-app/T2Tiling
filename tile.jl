#!/usr/bin/env julia
"""
Exact translation tilings of the integers and finite cyclic groups.
Companion to "Testing integer tilings by counting residues" (revision 5).
Only Julia Base is needed. The command-line front end is at the end of this file.
"""
module T2Tiling

export tiles, check_tiling, TilingResult, complement, is_shift, shift_at, parse_set

struct PrimeLevels
    p::Int
    e::Int                       # valuation of the cardinality
    offset::Int                  # valuation of the common input scale
    hits::Vector{Int}            # successful levels on the reduced set
end

"""A verdict with prime-power orders, least attainable Z-period (if any),
a failure witness for T2 and the thread IDs observed in the test kernels."""
struct TilingResult
    ok::Bool
    reason::Symbol               # :ok, :T1, :T2, :period
    m::Int
    modulus::Union{Nothing,BigInt}
    orders::Vector{BigInt}
    period::Union{Nothing,BigInt}
    failed_order::Union{Nothing,BigInt}
    trace_value::Union{Nothing,BigInt}
    levels::Vector{PrimeLevels}
    workers::Vector{Int}
end

# Make a private, sorted, zero-based copy. The cyclic option denotes a set
# of residues, so reduction precedes de-duplication. Never subtract in Int
# before checking the span, even when both endpoints fit in Int.
function normalized(A, M)
    if eltype(A) === Int && (M === nothing || M <= typemax(Int))
        x = collect(Int, A)
        x isa Vector || (x = vec(x))
        M === nothing || (x .= mod.(x, Int(M)))
    else
        x = BigInt[]
        for a in A
            a isa Integer || throw(ArgumentError("every entry must be an integer"))
            push!(x, M === nothing ? BigInt(a) : mod(BigInt(a), M))
        end
    end
    isempty(x) && throw(ArgumentError("empty set"))
    issorted(x) || sort!(x)
    unique!(x)
    if x isa Vector{Int} && Int128(last(x)) - first(x) > typemax(Int)
        x = BigInt.(x)
    end
    lo = first(x)
    iszero(lo) || (x .-= lo)
    # If A = a0 + g*C, p^k for k <= v_p(g) cannot pass. Thereafter the
    # test at k is that of C at k-v_p(g). For each mixed-order term q
    # the original modulus is q*prod(p^v_p(g)) over the active primes.
    # Its residue classes on A coincide with those of q on C.
    g = one(eltype(x))
    if length(x) > 1
        g = x[2]
        for i in 3:length(x)
            isone(g) && break
            g = gcd(g, x[i])
        end
        isone(g) || (x .= div.(x, g))
    end
    if x isa Vector{BigInt} && last(x) <= typemax(Int)
        return Int.(x), g
    end
    return x, g
end

function factor_size(m::Int)
    factors = Tuple{Int,Int}[]
    p = 2
    while p <= div(m, p)
        e = 0
        while rem(m, p) == 0
            e += 1
            m = div(m, p)
        end
        e > 0 && push!(factors, (p, e))
        p = p == 2 ? 3 : p + 2
    end
    m > 1 && push!(factors, (m, 1))
    return factors
end

function valuation(g, p)
    p == 2 && return Int(trailing_zeros(g))
    v = 0
    while iszero(rem(g, p))
        g = div(g, p)
        v += 1
    end
    return v
end

# All arguments to valuation are strictly positive. For odd p use a
# doubling search only when the input is divisible by p.
function valuation(g::BigInt, p::Int)
    p == 2 && return Int(trailing_zeros(g))
    iszero(rem(g, p)) || return 0
    b, lo, hi = big(p), 1, 2
    while iszero(rem(g, b^hi))
        lo, hi = hi, 2hi
    end
    while hi - lo > 1
        mid = lo + ((hi - lo) >> 1)
        if iszero(rem(g, b^mid))
            lo = mid
        else
            hi = mid
        end
    end
    return lo
end

# Per-task storage. Tasks can migrate between OS threads, so buffers are
# passed explicitly and are never indexed by threadid().
struct Scratch{T}
    counts::Vector{Int}
    residues::Vector{T}
end
Scratch(::Type{T}) where T = Scratch(Int[], T[])

# Run a group of independent tests with bounded task count and private buffers.
function jobs!(f, ::Type{T}, n::Int, parallel::Bool, workers) where T
    n == 0 && return
    nt = parallel ? min(n, Threads.nthreads(:default)) : 1
    if nt == 1
        push!(workers, Threads.threadid())
        scratch = Scratch(T)
        for i in 1:n
            f(i, scratch)
        end
    else
        ids = zeros(Int, nt)
        cursor = Threads.Atomic{Int}(nt + 1)
        Threads.@threads :dynamic for k in 1:nt
            ids[k] = Threads.threadid()
            buf = Scratch(T)
            i = k
            while i <= n
                f(i, buf)
                i = Threads.atomic_add!(cursor, 1)
            end
        end
        append!(workers, ids)
    end
    return nothing
end

# V(q) = sum_r c_q(r)^2 <= m^2, which fits in Int128 for an Int length.
# Parameter p=0 requests only V, without a divisibility check.
function sum_counts(counts, p::Int)
    v = Int128(0)
    stop = false
    @inbounds for c in counts
        v += Int128(c) * c
        if p != 0 && !stop && !iszero(c)
            stop = !iszero(rem(c, p))
        end
    end
    return v, stop
end

@inline function histogram!(counts, x, q::Int, firstindex, lastindex)
    fill!(resize!(counts, q), 0)
    if eltype(x) === Int && ispow2(q)
        mask = q - 1
        @inbounds for i in firstindex:lastindex
            counts[(x[i] & mask) + 1] += 1
        end
    else
        @inbounds for i in firstindex:lastindex
            counts[Int(rem(x[i], q)) + 1] += 1
        end
    end
    return counts
end

function moment!(buf::Scratch{T}, x::Vector{T}, q::T, p::Int) where T
    m = length(x)
    q > last(x) && return Int128(m), true
    q == 1 && return Int128(m) * m, false
    # Dense histograms only for small moduli. Sparse storage for huge gaps.
    if q <= 2Int128(m)
        return sum_counts(histogram!(buf.counts, x, Int(q), 1, m), p)
    end
    r = resize!(buf.residues, m)
    @inbounds for i in 1:m
        r[i] = rem(x[i], q)
    end
    sort!(r)
    v, stop, start = Int128(0), false, 1
    @inbounds for i in 2:(m + 1)
        if i > m || r[i] != r[start]
            c = i - start
            v += Int128(c) * c
            if p != 0 && !stop
                stop = !iszero(rem(c, p))
            end
            start = i
        end
    end
    return v, stop
end

# A single prime has no independent prime jobs. On a large input, split
# its small histograms, keeping the total scratch space at most m counters.
function split_moment!(buffers, x, q, p, workers)
    m, nt = length(x), length(buffers)
    ids = zeros(Int, nt)
    Threads.@threads :dynamic for i in 1:nt
        ids[i] = Threads.threadid()
        lo = fld((i-1) * m, nt) + 1
        hi = fld(i * m, nt)
        histogram!(buffers[i], x, q, lo, hi)
    end
    append!(workers, ids)
    counts = buffers[1]
    for i in 2:nt
        other = buffers[i]
        @inbounds @simd for j in 1:q
            counts[j] += other[j]
        end
    end
    return sum_counts(counts, p)
end

function scan_levels!(buf, x::Vector{T}, g, p, e, nt, workers) where T
    m, D = length(x), last(x)
    buffers = nt > 1 ? [Int[] for _ in 1:nt] : Vector{Int}[]
    hits = Int[]
    P, j, previous = one(T), 0, Int128(m) * m
    while true
        j += 1
        # q>D makes every residue distinct. Compare before multiplying,
        # since the final prime power may exceed typemax(Int).
        if P > div(D, p)
            v, stop = Int128(m), true
        else
            q = P * p
            if nt > 1 && q <= div(m, nt)
                v, stop = split_moment!(buffers, x, Int(q), p, workers)
            else
                v, stop = moment!(buf, x, q, p)
            end
            P = q
        end
        # Within a parent residue, p*sum(c_i^2) - (sum c_i)^2
        # equals sum_{i<j}(c_i-c_j)^2. Test BEFORE applying the stop rule.
        if iszero(rem(previous, p)) && div(previous, p) == v
            push!(hits, j)
        end
        stop && break
        previous = v
    end
    return PrimeLevels(p, e, valuation(g, p), hits)
end

# With 0 in x, a successful level j must satisfy z[j-1] = p*z[j],
# where z[j] counts multiples of p^j. Only valuations of nonzero
# entries can mark a drop. The filter is necessary, never sufficient.
function screened_levels!(buf, x::Vector{BigInt}, g, p, e)
    m = length(x)
    vals = sort!([valuation(x[i], p) for i in 2:m])
    hits = Int[]
    b = big(p)
    i = 1
    while i < m
        v = vals[i]
        k = i + 1
        while k < m && vals[k] == v
            k += 1
        end
        # The point 0 contributes to both counts.
        parent, child = m - i + 1, m - k + 1
        if rem(parent, p) == 0 && div(parent, p) == child
            P = b^v
            previous, stop = moment!(buf, x, P, p)
            stop && break  # Already stopped at level j-1.
            current, stop = moment!(buf, x, P*b, p)
            if iszero(rem(previous, p)) && div(previous, p) == current
                push!(hits, v+1)
            end
            stop && break
        end
        i = k
    end
    return PrimeLevels(p, e, valuation(g, p), hits)
end

function prime_levels!(buf, x::Vector{T}, g, p, e, nt, workers) where T
    # normalized narrows to Int whenever the reduced span permits it.
    T === BigInt && return screened_levels!(buf, x, g, p, e)
    return scan_levels!(buf, x, g, p, e, nt, workers)
end

struct MixedTest
    order::BigInt
    terms::Vector{Tuple{Int,Int}}       # signed square-free weight, cache index
end

# Section 4. Expand prod_p (p E_p - 1) V(Q), E_p V(Q) = V(pQ).
# Each absolute weight divides m. Only the final weighted sums need BigInt.
function mixed_plan(levels)
    tests, moduli = MixedTest[], BigInt[]
    length(levels) <= 1 && return tests, moduli
    indices = Dict{BigInt,Int}()
    choices = [vcat(0, a.hits) for a in levels]
    for js in Iterators.product(choices...)
        count(!iszero, js) < 2 && continue
        order, Q = big(1), big(1)
        primes = Int[]
        for (j, a) in zip(js, levels)
            j == 0 && continue
            push!(primes, a.p)
            Q *= big(a.p)^(j-1)
            order *= big(a.p)^(j+a.offset)
        end
        terms = Tuple{Int,Int}[]
        for mask in 0:((1 << length(primes)) - 1)
            w, q = 1, Q
            for (b, p) in enumerate(primes)
                if iszero(mask & (1 << (b-1)))
                    w = -w
                else
                    w *= p
                    q *= p
                end
            end
            k = get!(indices, q) do
                push!(moduli, q)
                length(moduli)
            end
            push!(terms, (w, k))
        end
        push!(tests, MixedTest(order, terms))
    end
    return tests, moduli
end

function decide(x::Vector{T}, g, M, parallel::Bool) where T
    m = length(x)
    factors = factor_size(m)
    levels = Vector{PrimeLevels}(undef, length(factors))
    workers = Int[]
    nw = parallel && length(factors) == 1 && m >= 32768 ?
        min(Threads.nthreads(:default), div(m, 8192)) : 1
    jobs!(T, length(factors), parallel && m >= 1024, workers) do i, buf
        p, e = factors[i]
        levels[i] = prime_levels!(buf, x, g, p, e, nw, workers)
    end
    orders = BigInt[]
    for a in levels, j in a.hits
        push!(orders, big(a.p)^(j+a.offset))
    end
    sort!(orders)
    result(reason, N=nothing, d=nothing, R=nothing) =
        TilingResult(reason === :ok, reason, m, M, orders, N, d, R,
                     levels, sort!(unique!(workers)))
    all(a -> length(a.hits) == a.e, levels) || return result(:T1)

    tests, moduli = mixed_plan(levels)
    V = Vector{Int128}(undef, length(moduli))
    threaded = parallel && length(moduli) >= 2 && m >= cld(8192, length(moduli))
    jobs!(T, length(moduli), threaded, workers) do i, buf
        q = moduli[i]
        V[i] = q > last(x) ? Int128(m) : first(moment!(buf, x, T(q), 0))
    end
    for test in tests
        R = big(0)
        for (w, i) in test.terms
            R += BigInt(w) * V[i]
        end
        iszero(R) || return result(:T2, nothing, test.order, R)
    end
    N = big(1)
    for a in levels
        N *= big(a.p)^(last(a.hits) + a.offset)
    end
    M !== nothing && !iszero(rem(M, N)) && return result(:period, N)
    return result(:ok, N)
end

"""
    check_tiling(A; modulus=nothing, parallel=true) -> TilingResult

Decide exact translation tiling of Z, or of Z/MZ if modulus=M. In the latter
case A denotes a set of residues: congruent entries are merged. A must be a
nonempty finite collection of integers. The caller's collection is not changed.
"""
function check_tiling(A; modulus=nothing, parallel::Bool=true)
    if modulus !== nothing && !(modulus isa Integer && modulus > 0)
        throw(ArgumentError("modulus must be a positive integer"))
    end
    M = modulus === nothing ? nothing : BigInt(modulus)
    x, g = normalized(A, M)
    return decide(x, g, M, parallel)
end

"""Return just the Boolean verdict of check_tiling."""
tiles(A; kwargs...) = check_tiling(A; kwargs...).ok

function block_size(r::TilingResult)
    r.ok || throw(ArgumentError("no tiling complement for this verdict"))
    return r.modulus === nothing ? r.period::BigInt : r.modulus
end

"""Does t belong to the constructed periodic translation set? No enumeration."""
function is_shift(r::TilingResult, t::Integer)
    block_size(r)
    N = r.period::BigInt
    t = 0 <= t < N ? t : mod(t, N)
    for a in r.levels, j in a.hits
        q = big(a.p)^(j + a.offset)
        mod(t, q) < div(q, a.p) || return false
    end
    return true
end

"""
    shift_at(r, k) -> BigInt

Return translation number k (zero-based) without listing the complement.
Use increasing primes, least significant free digit first, then successive
periods for a cyclic query. This is CRT order, not necessarily numeric order.
"""
function shift_at(r::TilingResult, k::Integer)
    total = div(block_size(r), r.m)
    0 <= k < total || throw(ArgumentError("index must satisfy 0 <= k < $total"))
    N = r.period::BigInt
    block, index = divrem(BigInt(k), div(N, r.m))
    acc = big(0)
    for a in r.levels
        # Consume each run of free digits at once, including long gaps.
        p, prev = big(a.p), 0
        coord, place = big(0), big(1)
        for j in a.hits
            pos = j + a.offset
            width = pos - prev - 1
            if width > 0
                radix = p^width
                index, digits = divrem(index, radix)
                coord += place * digits
                place *= radix
            end
            place *= p
            prev = pos
        end
        if !iszero(coord)
            u = div(N, place)
            acc = mod(acc + u * invmod(u, place) * coord, N)
        end
    end
    return block*N + acc
end

"""
    complement(r; limit=10000)

Enumerate the CRT complement in [0,N) or, for a cyclic test, in [0,M).
The size check is made before allocating the list. Use is_shift for large sets.
"""
function complement(r::TilingResult; limit::Integer=10_000)
    period = block_size(r)
    sizeB = div(period, r.m)
    sizeB <= min(limit, typemax(Int)) ||
        throw(ArgumentError("complement has $sizeB entries; use is_shift or raise limit"))
    N = r.period::BigInt
    B = BigInt[0]
    sizehint!(B, Int(sizeB))
    for a in r.levels
        p = a.p
        h = a.offset + last(a.hits)
        q = big(p)^h
        u = div(N, q)
        step = u * invmod(u, q)
        for j in 1:h
            if !((j - a.offset) in a.hits)
                n = length(B)
                for d in 1:(p-1), i in 1:n
                    push!(B, mod(B[i] + d * step, N))
                end
            end
            step = mod(step * p, N)
        end
    end
    n = length(B)
    for b in 1:(Int(div(period, N))-1), i in 1:n
        push!(B, B[i] + b * N)
    end
    return sort!(B)
end

# CLI -----------------------------------------------------------------------
const HELP = """
T2Tiling | Exact translation tiling of the integers
  julia --threads=4,0 tile.jl [options] 0 1 2 12 13 14
  julia --threads=4,0 tile.jl [options] --file PATH
  julia --threads=4,0 tile.jl [options] --batch PATH

  --mod M         Test in Z/MZ (M > 0). Reduce and merge equal residues.
  --details       Show cardinality, prime powers and period or failure witness.
  --complement    Also list one complement (up to 10000 entries).
  --shift-at K    On YES, select shift K in CRT order (zero-based).
  --is-shift T    On YES, test T in the periodic translation set.
  --file PATH     Read one set over one or more lines. Use - for stdin.
  --batch PATH    One set per nonblank line, in order. Use - for stdin.
  -h, --help      Print this help.

Signed decimal integers, separated by spaces or commas, optionally enclosed
in { } or [ ]. Files allow # comments. Duplicates are removed.
YES and NO both exit with status 0. Invalid input exits with status 2.
"""

function decimal(s)
    occursin(r"\A[+-]?[0-9]+\z", s) ||
        throw(ArgumentError("expected a decimal integer, got $(repr(s))"))
    n = tryparse(Int, s; base=10)
    return n === nothing ? parse(BigInt, s; base=10) : n
end

"""Parse a single nonempty set of signed decimal integers, without evaluating code."""
function parse_set(text::AbstractString)
    s = strip(text)
    if !isempty(s) && first(s) in ('{', '[')
        last(s) == (first(s) == '{' ? '}' : ']') ||
            throw(ArgumentError("unmatched brackets"))
        s = strip(chop(s; head=1, tail=1))
    end
    isempty(s) && throw(ArgumentError("empty set"))
    (first(s) == ',' || last(s) == ',' || occursin(r",\s*,", s)) &&
        throw(ArgumentError("missing value at comma"))
    values = Int[]
    for word in eachsplit(s, r"[,\s]+"; keepempty=false)
        n = decimal(word)
        if n isa BigInt && values isa Vector{Int}
            values = BigInt.(values)
        end
        push!(values, n)
    end
    isempty(values) && throw(ArgumentError("empty set"))
    return values
end

function report(io, r::TilingResult, details, listB, at, query)
    picked = r.ok && at !== nothing ? shift_at(r, at) : nothing
    print(io, r.ok ? "YES" : "NO")
    if details || listB
        print(io, " | m=", r.m)
        r.modulus === nothing || print(io, " | M=", r.modulus)
        print(io, " | S={", join(r.orders, ","), "}")
        r.period === nothing || print(io, " | N=", r.period)
        if !r.ok
            print(io, " | failed=", r.reason)
            r.reason === :T2 && print(io, " | d=", r.failed_order, " | R=", r.trace_value)
        else
            n = div(block_size(r), r.m)
            print(io, " | B_size=", n)
            if listB
                if n <= 10_000
                    print(io, " | B={", join(complement(r), ","), "}")
                else
                    print(io, " | B=omitted (limit=10000, use is_shift)")
                end
            end
        end
    end
    picked === nothing || print(io, " | shift[", at, "]=", picked)
    if r.ok && query !== nothing
        print(io, " | is_shift[", query, "]=", is_shift(r, query))
    end
    println(io)
end

uncomment(line) = strip(first(split(line, '#'; limit=2)))

function batch!(out, stream, M, details, listB, at, query)
    # Parse before entering threaded work. Each chunk has ordered output
    # and bounded storage. Avoid nested thread pools for multiple inputs.
    chunk = Union{Vector{Int},Vector{BigInt}}[]
    function flush_chunk!()
        isempty(chunk) && return
        results = Vector{TilingResult}(undef, length(chunk))
        if length(chunk) == 1
            results[1] = check_tiling(chunk[1]; modulus=M)
        else
            Threads.@threads :dynamic for i in eachindex(chunk)
                results[i] = check_tiling(chunk[i]; modulus=M, parallel=false)
            end
        end
        for r in results
            report(out, r, details, listB, at, query)
        end
        empty!(chunk)
    end
    seen, entries = false, 0
    for (lineno, line) in enumerate(eachline(stream))
        s = uncomment(line)
        isempty(s) && continue
        values = try
            parse_set(s)
        catch e
            e isa ArgumentError || rethrow()
            throw(ArgumentError("line $lineno: $(e.msg)"))
        end
        seen = true
        push!(chunk, values)
        entries += length(values)
        if length(chunk) >= 512 || entries >= 262144
            flush_chunk!()
            entries = 0
        end
    end
    seen || throw(ArgumentError("no sets in batch"))
    flush_chunk!()
    return nothing
end

function run_cli(args, input, out)
    details = listB = batch = false
    path = M = at = query = nothing
    words = String[]
    i = 1
    while i <= length(args)
        arg = args[i]
        if arg in ("--help", "-h")
            print(out, HELP)
            return
        elseif arg == "--details"
            details = true
        elseif arg == "--complement"
            listB = true
        elseif arg in ("--file", "--batch", "--mod", "--shift-at", "--is-shift")
            i += 1
            i <= length(args) || throw(ArgumentError("missing value for $arg"))
            if arg == "--shift-at"
                at === nothing || throw(ArgumentError("duplicate --shift-at"))
                at = decimal(args[i])
                at >= 0 || throw(ArgumentError("index must be nonnegative"))
            elseif arg == "--is-shift"
                query === nothing || throw(ArgumentError("duplicate --is-shift"))
                query = decimal(args[i])
            elseif arg == "--mod"
                M === nothing || throw(ArgumentError("duplicate --mod"))
                M = decimal(args[i])
                M > 0 || throw(ArgumentError("modulus must be positive"))
            else
                path === nothing || throw(ArgumentError("choose only one input file"))
                path, batch = args[i], arg == "--batch"
            end
        elseif startswith(arg, "--")
            throw(ArgumentError("unknown option $arg"))
        else
            push!(words, arg)
        end
        i += 1
    end
    if path === nothing
        isempty(words) && throw(ArgumentError("supply a set, --file or --batch"))
        r = check_tiling(parse_set(join(words, ' ')); modulus=M)
        report(out, r, details, listB, at, query)
    else
        isempty(words) || throw(ArgumentError("cannot mix a file and inline values"))
        function process(stream)
            if batch
                batch!(out, stream, M, details, listB, at, query)
            else
                s = join((uncomment(line) for line in eachline(stream)), ' ')
                report(out, check_tiling(parse_set(s); modulus=M), details, listB, at, query)
            end
        end
        path == "-" ? process(input) : open(process, path, "r")
    end
    return nothing
end

function main(args=ARGS; input=stdin, out=stdout, err=stderr)
    try
        run_cli(args, input, out)
        return 0
    catch e
        if e isa ArgumentError || e isa SystemError || e isa Base.IOError
            print(err, "ERROR: ")
            showerror(err, e)
            println(err, "\nUse --help for input syntax.")
            return 2
        end
        rethrow()
    end
end

end # module T2Tiling

if abspath(PROGRAM_FILE) == @__FILE__
    exit(T2Tiling.main())
end
