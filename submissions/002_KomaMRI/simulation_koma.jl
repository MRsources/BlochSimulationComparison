# KomaMRI simulation for the submitted signals.
#
#   julia --project=<koma-project> --threads=12 \
#       submissions/002_KomaMRI/simulation_koma.jl [fid|gre|tse|epi]
#
# NTHREADS is set below. Start Julia with --threads equal to that count.
# No argument writes every supported case. One argument writes that case.
# Case 4 is the EPI sequence on a T2' phantom. Koma decays with T2, so it is
# not written.
#
# The phantom is challenge-brain-5mm at 100 spins per voxel, density cutoff
# 1e-6. Output is caseN.h5 next to this file, with signal_real and signal_imag.

const NTHREADS = 12

using KomaMRI, HDF5

here = @__DIR__
root = dirname(dirname(here))
out_dir = here
phantom_file = joinpath(root, "koma_scripts", "challenge-brain-5mm-100iso.phantom")

const CASES = [
    (0, "fid", "case0_fid.seq"),
    (1, "gre", "case1_gre.seq"),
    (2, "tse", "case2_tse.seq"),
    (3, "epi", "case3_epi.seq"),
]

selected = if isempty(ARGS)
    CASES
else
    name = lowercase(ARGS[1])
    found = filter(row -> row[2] == name, CASES)
    isempty(found) && error("case must be fid, gre, tse or epi, got $(ARGS[1])")
    found
end

isfile(phantom_file) || error("missing $phantom_file — translate the 5 mm phantom first")
for (_, _, file) in selected
    path = joinpath(root, "sequences", file)
    isfile(path) || error("missing $path")
end

obj = read_phantom(phantom_file)
println("phantom $phantom_file  spins $(length(obj.x))  threads $NTHREADS")

# Challenge scanner (Koma's Scanner() default is 1.5 T / 60 mT/m / 500 T/m/s).
sys = Scanner(limits=HardwareLimits(
    B0=3.0,
    Gmax=28e-3,
    Smax=130.0,
    RF_dead_time=100e-6,
    RF_ring_down_time=100e-6,
    ADC_dead_time=10e-6,
))
sim_params = Dict{String,Any}(
    "gpu" => false,
    "Nthreads" => NTHREADS,
    "return_type" => "mat",
)

# One spin, so the timed runs below do not include compilation.
warmup_seq = read_seq(joinpath(root, "sequences", selected[1][3]))
warmup_s = @elapsed simulate(obj[1:1], warmup_seq, sys; sim_params, verbose=false)
println("warmup_s $(round(warmup_s; digits=3))")

mkpath(out_dir)
for (idx, name, file) in selected
    seq = read_seq(joinpath(root, "sequences", file))
    signal = nothing
    elapsed = @elapsed signal = vec(simulate(obj, seq, sys; sim_params, verbose=false))
    out_file = joinpath(out_dir, "case$(idx).h5")
    h5open(out_file, "w") do fid
        write(fid, "signal_real", real.(signal))
        write(fid, "signal_imag", imag.(signal))
    end
    runtime = round(elapsed; digits=3)
    println("case $idx $name  $(length(signal)) samples  $(runtime) s  $out_file")
end
