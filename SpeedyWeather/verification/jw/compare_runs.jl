#=
Compare two runs of `run.jl` field by field, e.g. a rerun of the same variant (run-to-run
reproducibility) or the same variant with another number of threads. Prints, per field, the number
of snapshots that are bitwise identical and the largest absolute difference over all snapshots.

    julia --project=SpeedyWeather/benchmark SpeedyWeather/verification/jw/compare_runs.jl A.json B.json
=#

using SpeedyWeather, Printf
include(joinpath(@__DIR__, "..", "common.jl"))

length(ARGS) == 2 || error("Usage: compare_runs.jl A.json B.json")
meta_a, data_a = read_run(ARGS[1])
meta_b, data_b = read_run(ARGS[2])
size(data_a, 1) == size(data_b, 1) || error("Different grids: $(size(data_a, 1)) vs $(size(data_b, 1)) points.")
n = min(size(data_a, 3), size(data_b, 3))
println("A: $(ARGS[1]) ($(meta_a["device"]), $(meta_a["environment"]["julia_threads"]) threads, job $(meta_a["environment"]["slurm_job_id"]))")
println("B: $(ARGS[2]) ($(meta_b["device"]), $(meta_b["environment"]["julia_threads"]) threads, job $(meta_b["environment"]["slurm_job_id"]))")
identical_overall = true
for (i, field) in enumerate(meta_a["fields"])
    identical = count(k -> data_a[:, i, k] == data_b[:, i, k], 1:n)
    largest = maximum(maximum(abs, Float64.(data_a[:, i, k]) .- Float64.(data_b[:, i, k])) for k in 1:n)
    global identical_overall &= identical == n
    @printf("  %-12s bitwise identical in %d of %d snapshots, largest difference %.3e (stored units)\n", field["name"], identical, n, largest)
end
println(identical_overall ? "IDENTICAL" : "DIFFERENT")
