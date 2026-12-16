# Run each workload in a fresh Julia process. Only standard libraries are used.
function execute(log,script,args...; bounds=false, threads="4,0")
    cmd = Base.julia_cmd()
    file = joinpath(@__DIR__, script)
    options = bounds ? ["--check-bounds=yes"] : String[]
    call = addenv(`$(cmd) --startup-file=no --history-file=no --threads=$threads $options $file $args`,
                  "OPENBLAS_NUM_THREADS"=>"1")
    println("Running ",script)
    flush(stdout)
    open(log,"w") do io
        run(pipeline(call; stdout=io))
    end
    print(read(log,String))
end

function main(args)
    length(args) == 1 || error("Supply one new output directory or --check.")
    arg = only(args)
    if arg == "--check"
        mktempdir() do dir
            for name in ("samples.csv","summary.csv","big_samples.csv","big_summary.csv")
                cp(joinpath(@__DIR__, "performance",name),joinpath(dir,name))
            end
            execute(joinpath(dir,"verify.txt"),"verify_results.jl",dir)
            @assert read(joinpath(dir,"paper-rows.tex")) ==
                read(joinpath(@__DIR__,"performance","paper-rows.tex"))
            execute(joinpath(dir,"slots.txt"),"test/slots.jl")
            execute(joinpath(dir,"comparison.txt"),"benchmark_prior.jl","--check"; threads="1,0")
            execute(joinpath(dir,"audit.txt"),"audit_table.jl"; threads="1,0")
            println("Verified the archived data and LaTeX rows for Tables 1 and 2.")
        end
        return
    end
    startswith(arg,"-") && error("Unknown option. Supply a new directory or --check.")
    dir = abspath(arg)
    ispath(dir) && error("Output directory already exists. Choose a new path.")
    mkpath(dir)
    execute(joinpath(dir,"test-results.txt"),"test/runtests.jl"; bounds=true)
    execute(joinpath(dir,"slot-check.txt"),"test/slots.jl")
    execute(joinpath(dir,"basic_run.txt"),"benchmark.jl")
    execute(joinpath(dir,"run.txt"),"benchmark_large.jl",dir)
    execute(joinpath(dir,"big_run.txt"),"benchmark_big.jl",dir)
    execute(joinpath(dir,"verification.txt"),"verify_results.jl",dir)
    execute(joinpath(dir,"prior_run.txt"),"benchmark_prior.jl",joinpath(dir,"comparison"); threads="1,0")
    println("Results written to ",dir)
end
main(ARGS)

