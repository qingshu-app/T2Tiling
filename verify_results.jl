# Recompute nearest-rank quartiles and emit the paper's twelve table rows.
using Printf
function csvrows(path)
    lines = readlines(path)
    isempty(lines) && error("Empty CSV: $path")
    names = Symbol.(split(lines[1], ','))
    [NamedTuple{Tuple(names)}(Tuple(split(line, ','))) for line in lines[2:end]]
end

key(r, large) = large ? (r.family, r.m, r.mode) : (r.b, r.c, r.mode)
function summarize(dir,large)
    stem = large ? "" : "big_"
    raw = csvrows(joinpath(dir, stem*"samples.csv"))
    stats = csvrows(joinpath(dir, stem*"summary.csv"))
    data = Dict()
    trials = Set()
    for r in raw
        k = key(r, large)
        id = (k,large ? r.instance : "1",r.round)
        @assert !(id in trials)
        push!(trials,id)
        push!(get!(data,k,Any[]),r)
    end
    @assert length(raw) == (large ? 3808 : 924)
    @assert length(stats) == length(data) == (large ? 80 : 44)
    tab = Dict()
    for r in stats
        k = key(r, large)
        @assert !haskey(tab,k)
        rows = data[k]
        n = parse(Int,r.n)
        @assert length(rows)==n
        if large
            @assert n == parse(Int,r.instances)*parse(Int,r.rounds)
        end
        @assert join(sort!(unique([x.stage for x in rows])),'+') == r.stage
        batch = large ? 1 : parse(Int,r.batch)
        @assert large || all(x -> parse(Int,x.batch)==batch, rows)
        vals = sort!([parse(Int,x.ns) for x in rows])
        @assert first(vals)>0
        for (j,field) in enumerate((:p25_ms,:median_ms,:p75_ms))
            @assert vals[cld(n*j,4)] / (batch * 1e6) == parse(Float64,r[field])
        end
        tab[k] = (n,parse(Float64,r.median_ms),r.stage)
    end
    @assert all((k[1],k[2],mode) in keys(tab) for k in keys(tab)
        for mode in ("sorted_serial","sorted_auto","shuffled_serial","shuffled_auto"))
    println(stem*"samples.csv: $(length(raw)) timed records, $(length(tab)) groups verified.")
    return tab
end

function paper_rows(io,large,bigdata)
    for (family,cases) in [("full", [900,27000,270000,2700000]),
                           ("gaps",[900,27000,810000]), ("random",[27000,2700000]),
                           ("bad",[2700000]), ("wide+",[60]), ("wide-",[60])]
        for m in cases
            tab = startswith(family,"wide") ? bigdata : large
            a,b = tab===bigdata ? ("2000",family=="wide+" ? "15" : "1") : (family,string(m))
            n,s,why = tab[(a,b,"sorted_serial")]
            _,p,why2 = tab[(a,b,"sorted_auto")]
            _,u,why3 = tab[(a,b,"shuffled_auto")]
            @assert why==why2==why3
            size = replace(string(m),r"(?<=\d)(?=(?:\d{3})+$)"=>raw"\,")
            @printf(io,"\\texttt{%s} & \$%s\$ & %s & %d & %.4f & %.4f & %.4f \\\\\n",
                    family,size,why,n,s,p,u)
        end
    end
end

function verify_results(dir)
    large = summarize(dir,true)
    wide = summarize(dir,false)
    open(joinpath(dir,"paper-rows.tex"),"w") do io
        paper_rows(io,large,wide)
    end
end
if abspath(PROGRAM_FILE) == @__FILE__
    verify_results(only(ARGS))
end

