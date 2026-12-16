# Independent checks of archived inputs and numeric Table 2 cells.
# Use the Table 1 generators and seed records in this checkout by default.
using Printf
length(ARGS) <= 1 || error("Optional argument: directory containing benchmark_large.jl.")
const root = @__DIR__
const prior = isempty(ARGS) ? root : abspath(only(ARGS))
include(joinpath(root,"benchmark_prior.jl"))
module OriginalMeasurements
using ..Main: prior
include(joinpath(prior,"benchmark_large.jl"))
end
function audit()
    data = joinpath(root,"performance")
    raw = split.(readlines(joinpath(data,"prior_samples.csv"))[2:end],',')
    summary = split.(readlines(joinpath(data,"prior_summary.csv"))[2:end],',')
    rows = readlines(joinpath(data,"prior_rows.tex"))
    @assert length(rows)==10 && length(raw)==441
    pooled=Dict{Tuple{String,String},Vector{Int}}()
    for r in raw
        push!(get!(pooled,(r[1],r[4]),Int[]),parse(Int,r[5]))
    end
    z = readlines(joinpath(prior,"performance","samples.csv"))
    @assert length(pooled)==21
    missing=0
    for (i,(id,A,st)) in enumerate(cases())
        m=length(A)
        if i in 4:7
            family=i<=5 ? :gaps : :random
            matching=only(unique([parse(Int,split(v,',')[4]) for v in z if startswith(v,"$family,$m,1,")]))
            @assert matching==20261217+100m
            @assert A==first(OriginalMeasurements.inputs(family,m,matching))
        end
        fields = strip.(split(replace(rows[i],raw"\\"=>""),'&'))
        @assert fields[4]==string(st)
        for (j,k) in enumerate(("window","division","residues"))
            vals=get(pooled,(id,k),Int[])
            r=only([v for v in summary if v[1]==id && v[6]==k])
            @assert parse(BigInt,r[3])==maximum(A)-minimum(A)
            if isempty(vals)
                missing+=1
                @assert fields[4+j]=="---" && parse(Int,r[8])==0
                if k=="window"
                    @assert maximum(A)-minimum(A)>26
                else
                    @assert k=="division" && i in (7,10)
                    C=A .- first(A)
                    wins=Int[]
                    for l in 1:26
                        # Compare sorted residue multisets with their half-period shifts.
                        q=2^l
                        original=sort(mod.(C,q))
                        sort(mod.(original .+ div(q,2),q))==original && push!(wins,l)
                    end
                    @assert wins==(i==7 ? Int[] : [1]) && maximum(C)>2^27
                end
            else
                @assert length(vals)==21 && r[7]=="measured"
                v=partialsort!(copy(vals),11)
                @assert parse(Int,r[10])==v
                @assert fields[4+j]==@sprintf("%.4f",v/1e6)
            end
        end
    end
    @assert missing==9
    @assert sort([a+3i for a in cases()[2][2] for i in 0:7])==collect(0:47)
    bad=cases()[3][2]
    @assert sort(mod.(bad,24))==[0,1,2,4,5,6]
    @assert check_tiling(bad;parallel=false).trace_value==18
    println("Independent checks passed: exact agreement with four inputs regenerated from the archived generators and seeds, both dense-array exclusions, 21 medians, 9 dashes, E+ tiling and E- trace.")
    println("Total time in measured intervals (nanoseconds): ",sum(parse(Int,r[5]) for r in raw))
end
audit()
