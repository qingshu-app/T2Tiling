using Test
include(joinpath(@__DIR__, "..", "tile.jl"))
using .T2Tiling

const ROOT = dirname(@__DIR__)
const GOOD = [0, 1, 2, 12, 13, 14]
const BAD = [0, 1, 2, 4, 5, 6]

# Independent oracle on Z. A contains 0 and has diameter D.
# State bit k-1 stores whether the translate starting k positions ago
# is present. The requirement of exactly one cover forces the next bit.
# A directed cycle is exactly a periodic tiling. Scan the entire graph,
# including disconnected components, for its shortest cycle.
function shortest_cycle(A)
    D = maximum(A)
    mask = (1 << D) - 1
    past = sum((1 << (a-1) for a in A if a > 0); init=0)
    visited = zeros(Int, mask + 1)
    t, best = 0, typemax(Int)
    for initial in 0:mask
        visited[initial+1] != 0 && continue
        start_time, state = t, initial
        while visited[state+1] == 0
            t += 1
            visited[state+1] = t
            bit = 1 - count_ones(state & past)
            if bit < 0
                state = -1
                break
            end
            state = ((state << 1) | bit) & mask
        end
        if state >= 0 && visited[state+1] > start_time
            best = min(best, t + 1 - visited[state+1])
        end
    end
    return best == typemax(Int) ? nothing : best
end

# Independent oracle on Z/MZ. Try pairwise disjoint rotations, always
# covering the first uncovered position. By symmetry, one shift can be 0.
function exact_cover(mask::Int, M::Int)
    M % count_ones(mask) == 0 || return false
    allbits = (1 << M) - 1
    rotations = [((mask << k) | (mask >> (M-k))) & allbits for k in 0:(M-1)]
    function search(occupied)
        occupied == allbits && return true
        bit = 1 << trailing_zeros(occupied ⊻ allbits)
        for block in rotations
            if (block & bit != 0) && (block & occupied == 0)
                search(occupied | block) && return true
            end
        end
        return false
    end
    return search(mask)
end

# Direct digit counts with no early stopping or common-scale reduction.
function explicit_orders(A)
    m, D = length(A), maximum(A) - minimum(A)
    orders = Int[]
    for p in 2:m
        m % p == 0 && all(p % j != 0 for j in 2:(p-1)) || continue
        P = 1
        while P <= D
            q = p*P
            counts = zeros(Int, q)
            for a in A
                counts[mod(a, q)+1] += 1
            end
            all(counts[i] == counts[i-P] for i in P+1:q) && push!(orders, q)
            P = q
        end
    end
    return sort!(orders)
end

function verifies_cover(A, r)
    M = Int(r.modulus === nothing ? r.period : r.modulus)
    B = complement(r)
    counts = zeros(Int, M)
    for a in A, b in B
        counts[Int(mod(a+b, M))+1] += 1
    end
    by_index = [shift_at(r, j) for j in 0:length(B)-1]
    return sort!(by_index) == B && all(==(1), counts) &&
        all(is_shift(r, j) == (j in B) for j in 0:(M-1))
end

function cli(args, data="")
    out, err = IOBuffer(), IOBuffer()
    code = T2Tiling.main(args; input=IOBuffer(data), out=out, err=err)
    return code, String(take!(out)), String(take!(err))
end

function signature(r)
    return (r.ok, r.reason, r.m, r.modulus, r.orders, r.period, r.failed_order, r.trace_value)
end

function run_tests()
    println("Julia ", VERSION, " | ", Sys.KERNEL, " ", Sys.ARCH, " | ", Sys.CPU_NAME)
    println("Default threads = ", Threads.nthreads(:default),
            ", interactive threads = ", Threads.nthreads(:interactive))
    @testset "T2Tiling" begin
        @testset "paper examples" begin
            r = check_tiling(GOOD)
            @test r.ok && r.orders == [3,8] && r.period == 24
            @test complement(r) == [0,3,9,18]
            @test verifies_cover(GOOD, r)
            no = check_tiling(BAD)
            @test !no.ok && no.reason == :T2 && no.orders == r.orders
            @test no.period === nothing && no.failed_order == 24 && no.trace_value == 18
            @test_throws ArgumentError complement(no)
            @test_throws ArgumentError is_shift(no, 0)
            t1 = check_tiling([0,1,4,7])
            @test !t1.ok && t1.reason == :T1 && t1.orders == [2]
            sparse = check_tiling([0,1,9,100104])
            @test sparse.ok && sparse.period == 16 && sparse.orders == [2,16]
            @test complement(sparse) == [0,2,4,6]
            yes48 = check_tiling(GOOD; modulus=48)
            @test yes48.ok && verifies_cover(GOOD, yes48)
            @test complement(yes48) == [0,3,9,18,24,27,33,42]
            no36 = check_tiling(GOOD; modulus=36)
            @test !no36.ok && no36.reason == :period && no36.period == 24
            @test tiles(0:5) && !tiles(BAD)
        end

        @testset "integers and input boundaries" begin
            @test_throws ArgumentError tiles(Int[])
            @test_throws ArgumentError tiles([1.0,2.0])
            @test_throws ArgumentError tiles([5,6]; modulus=0)
            @test_throws ArgumentError tiles([0]; modulus=1.5)
            @test complement(check_tiling([9,9])) == [0]
            @test complement(check_tiling([-2,1,5]; modulus=1)) == [0]
            @test complement(check_tiling([-1,2,5]; modulus=3)) == [0,1,2]
            @test tiles(Set(GOOD)) && tiles(Tuple(GOOD))
            copyA = [-3,-5,-3]
            @test complement(check_tiling(copyA)) == [0,1]
            @test copyA == [-3,-5,-3]
            @test check_tiling([typemin(Int),typemax(Int)]).period == 2
            @test check_tiling([typemin(Int),0]).period == big(2)^64
            @test check_tiling(UInt128[0,UInt128(2)^90]).period == big(2)^91
            @test check_tiling([typemax(Int),typemax(Int)-1]).period == 2
            @test check_tiling([0,1,2^62,2^62+1]).period == big(2)^63
            huge = big(2)^1024
            @test signature(check_tiling(huge .- GOOD)) == signature(check_tiling(GOOD))
            r = check_tiling([0,huge])
            @test r.ok && r.period == 2huge
            @test is_shift(r,huge-1) && !is_shift(r,huge) && !is_shift(r,-1)
            @test_throws ArgumentError complement(r)
            cyclic = check_tiling(GOOD; modulus=huge*24)
            @test cyclic.ok && is_shift(cyclic, -6) && !is_shift(cyclic, -1)
            @test_throws ArgumentError complement(cyclic)
            @test_throws ArgumentError complement(check_tiling(GOOD); limit=3)
            for s in (2,3,5,6,12,30,72)
                good = check_tiling(GOOD .* s)
                @test good.orders == explicit_orders(GOOD .* s)
                @test good.ok && verifies_cover(GOOD .* s, good)
                bad = check_tiling(BAD .* s)
                @test !bad.ok && bad.reason == :T2 && bad.trace_value == 18
                @test bad.failed_order == prod(explicit_orders(BAD .* s))
            end
            # Widely separated clusters force the sparse BigInt path.
            H = big(2)^150
            # The shift 3H is a multiple of 3. H alone fails at order 6H.
            separated = check_tiling([0,1,2,3H,3H+1,3H+2])
            @test separated.ok && separated.orders == [3,2H] && separated.period == 6H
            @test is_shift(separated,3) && !is_shift(separated,H)
            mixed = check_tiling([0,1,2,H,H+1,H+2])
            @test !mixed.ok && mixed.reason == :T2 && mixed.failed_order == 6H && mixed.trace_value == 18
        end

        @testset "zero-class filter and random access" begin
            r = check_tiling(GOOD)
            @test [shift_at(r,k) for k in 0:3] == [0,9,18,3]
            @test_throws ArgumentError shift_at(r,-1)
            @test_throws ArgumentError shift_at(r,4)
            @test_throws ArgumentError shift_at(check_tiling(BAD),0)
            @test shift_at(check_tiling(GOOD; modulus=48),5) == 33
            @test is_shift(r,-15) && is_shift(r,24*big(2)^3000+3)
            @test shift_at(check_tiling([1]; modulus=big(2)^2001), big(2)^2000) == big(2)^2000
            for b in (100,500,1000,2000)
                H = big(1) << b
                for c in (1,15)
                    a = vcat(big.(0:29), c*H .+ (0:29))
                    z = check_tiling(a)
                    @test gcd(a) == 1 && z.orders == [2,3,5,2H]
                    if c == 1
                        @test z.reason == :T2 && z.failed_order == 6H && z.trace_value == 180
                    else
                        @test z.ok && z.period == 30H
                        @test is_shift(z,15*(H-2)) && !is_shift(z,15H)
                        @test is_shift(z,shift_at(z,div(H,2)-1))
                        @test_throws ArgumentError shift_at(z,div(H,2))
                    end
                end
            end
            for p in (2,3,5,7)
                H = big(p)^150
                a = [i+big(j)*p*H for j in 0:p-1 for i in 0:p-1]
                @test check_tiling(a).orders == [p,p^2*H]
                @test T2Tiling.valuation(big(p)^1024*11,p) == 1024
            end
            z = check_tiling([a+24k for k in 0:4499 for a in BAD])
            @test z.reason == :T2 && z.failed_order == 24 && z.trace_value == 18*4500^2
            @test signature(check_tiling([14,1,12,0,13,2,1])) == signature(r)
            @test signature(check_tiling(reverse(GOOD))) == signature(r)
            @test signature(check_tiling([48,-47,2,12,13,14,1]; modulus=48)) ==
                signature(check_tiling(GOOD; modulus=48))
        end

        @testset "Z: independent transition graph, diameter <= 12" begin
            n = yes = 0
            for u in 0:((1 << 12)-1)
                A = vcat(0, [i for i in 1:12 if !iszero(u & (1 << (i-1)))])
                want = shortest_cycle(A)
                r = check_tiling(A)
                @test r.ok == (want !== nothing)
                @test r.period == want
                # Force the large-span kernel even when A fits in Int.
                z = T2Tiling.decide(big.(A),big(1),nothing,false)
                @test signature(z) == signature(r)
                @test r.orders == explicit_orders(A)
                if r.ok
                    @test verifies_cover(A, r)
                    yes += 1
                end
                n += 1
            end
            println("Z: $n normalized sets, $yes tiles. Checked shortest periods and orders.")
        end

        @testset "Z/MZ: independent exact cover, M=1:12" begin
            n = yes = 0
            for M in 1:12, mask in 1:((1<<M)-1)
                A = [i for i in 0:M-1 if !iszero(mask & (1 << i))]
                r = check_tiling(A; modulus=M)
                @test r.ok == exact_cover(mask, M)
                if r.ok
                    @test verifies_cover(A, r)
                    yes += 1
                end
                n += 1
            end
            println("Z/MZ: $n nonempty sets, $yes tiles. Checked complements by direct addition.")
        end

        @testset "threaded kernels, reentrancy and ordering" begin
            data = [collect(0:30029), collect(0:32767),
                    [a+24*k for k in 0:1023 for a in BAD],
                    [i+i^2*55440 for i in 0:55439]]
            seen = Int[]
            for (i, A) in enumerate(data)
                s = check_tiling(A; parallel=false)
                @test s.ok == (i != 3)
                @test i != 3 || s.reason == :T2
                for _ in 1:4
                    par = check_tiling(A)
                    @test signature(par) == signature(s)
                    append!(seen, par.workers)
                end
            end
            ids = sort!(unique!(seen))
            println("Observed test-kernel thread IDs: ", ids)
            @test length(ids) >= min(2, Threads.nthreads(:default))
            if Threads.nthreads(:default) == 4
                @test length(ids) == 4
            end
            answers = Vector{Bool}(undef, 80)
            Threads.@threads :dynamic for i in eachindex(answers)
                answers[i] = tiles(isodd(i) ? data[1] : data[3])
            end
            @test answers == isodd.(1:80)
        end

        @testset "command line and files" begin
            @test cli(["0","1","2","12","13","14"]) == (0, "YES\n", "")
            @test cli(["--file",joinpath(ROOT,"examples","positive.txt")]) == (0,"YES\n","")
            @test cli(["--batch",joinpath(ROOT,"examples","batch.txt")]) ==
                (0,"YES\nNO\nYES\nNO\nYES\n","")
            @test cli(["--file","-"],"{-1,+0,\n 1} # set\n") == (0,"YES\n","")
            @test cli(["--batch","-"], repeat("0 1 2\n0 1 4 7\n",600)) ==
                (0,repeat("YES\nNO\n",600),"")
            @test cli(["--details","0,1,2,4,5,6"])[2] ==
                "NO | m=6 | S={3,8} | failed=T2 | d=24 | R=18\n"
            @test cli(["--complement","[0, 1, 2, 12, 13, 14]"])[2] ==
                "YES | m=6 | S={3,8} | N=24 | B_size=4 | B={0,3,9,18}\n"
            @test cli(["--mod","36","--file","-"],join(GOOD,' '))[2] == "NO\n"
            @test cli(["--mod","48","--file","-"],join(GOOD,' '))[2] == "YES\n"
            @test occursin("B=omitted",cli(["--complement","0",string(big(2)^90)])[2])
            @test parse_set("+4, -7, 0, 9223372036854775808") == [4,-7,0,big(2)^63]
            @test occursin("line 3",cli(["--batch","-"],"0 2\n\nbad\n")[3])
            @test cli(["--shift-at","1","--is-shift","-15","--file",joinpath(ROOT,"examples","positive.txt")]) ==
                (0,"YES | shift[1]=9 | is_shift[-15]=true\n","")
            @test cli(["--shift-at","1","--batch","-"],"0 2\n0 1 4 7\n") ==
                (0,"YES | shift[1]=1\nNO\n","")
            @test cli(["--is-shift","6","0 1 2 12 13 14"])[2] == "YES | is_shift[6]=false\n"
            @test cli(["--shift-at","1","0"])[1] == 2
            @test cli(["--shift-at","-1","0"])[1] == 2
            @test cli(["--is-shift","1","--is-shift","1","0"])[1] == 2
            @test cli(["--file",joinpath(ROOT,"examples","unsorted.txt")]) == (0,"YES\n","")
            @test cli(["--help"])[1] == 0
            for args in (String[], ["{}"], ["[1,2"], ["7,,2"], ["1.5"], ["0x10"],
                         ["--what"], ["1:9"], ["1", "--file", "-"], ["--mod","0","1"],
                         ["--mod"], ["--file"], ["--file","-"], ["--batch","-"],
                         ["--batch","-","--file","-"], ["--file",joinpath(ROOT,".absent")])
                status, out, err = cli(args)
                @test status == 2 && isempty(out) && occursin("ERROR", err)
            end
        end
    end
    println("Peak process RSS (bytes): ", Sys.maxrss())
end
run_tests()
