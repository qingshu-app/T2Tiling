# Check the mixed-radix indexing used in Proposition 6.1.
# This is a serial audit of the indexing, not a circuit implementation.
# It uses no functions from the decision code.
function factor_by_trial(m::Int)
    f = Tuple{Int,Int}[]
    k = 2
    while m > 1
        e = 0
        while m%k == 0
            e += 1
            m = div(m,k)
        end
        e > 0 && push!(f,(k,e))
        k += 1
    end
    f
end

# Give every p the artificial list of marked levels [1,3,...,2*e-1].
# The two possible factors in the modulus then have exponents 2i-2,2i-1.
function audit(m)
    f = factor_by_trial(m)
    U = prod(1+2*e for (p,e) in f)
    @assert 2U <= 3m
    slots = Dict{Int,Dict{Int,Int}}()
    for t in 1:(U-1)
        prefix,d,q,w = 1,1,1,1
        for (p,e) in f
            digit = mod(div(t,prefix),1+2*e)
            prefix *= 1+2*e
            if digit > 0
                j = 2*cld(digit,2)-1
                d *= p^j
                q *= p^(j-Int(isodd(digit)))
                w *= isodd(digit) ? -1 : p
            end
        end
        terms = get!(slots,d,Dict{Int,Int}())
        @assert !haskey(terms,q)
        terms[q] = w
    end
    # Independently expand one polynomial factor at a time, without
    # decoding any integer slot or enumerating any bit masks.
    ref = Dict(1 => Dict(1 => 1))
    for (p,e) in f
        earlier = collect(ref)
        for j in 1:2:(2*e-1), (d,poly) in earlier
            newpoly = Dict{Int,Int}()
            for (q,w) in poly
                newpoly[q*p^(j-1)] = -w
                newpoly[q*p^j] = p*w
            end
            ref[d*p^j] = newpoly
        end
    end
    delete!(ref,1)
    @assert slots == ref
    return U-1
end

function run_audit()
    Sys.WORD_SIZE == 64 || error("The largest synthetic exponents require 64-bit Julia.")
    cases = vcat(2:4096, [27_000,30_030,55_440,270_000,810_000,2_700_000])
    terms = sum(audit,cases)
    println("Mixed-radix slot audit: ", length(cases), " cardinalities, ",terms,
            " nonempty slots. All orders, moduli and signed weights agree.")
end
run_audit()

