# CampaignSummary.jl (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------
# Aggregates the HDF5 outputs of the sliced-diagnostics campaign into
# cross-case summary tables. Usage:
#   julia --project=.. CampaignSummary.jl [campaign_dir]
#
# Reading guide:
# - Rows named "MC replica..." are noise-floor replicas (independent random
#   draws of the Monte-Carlo noise); the floor is reported as a range over
#   them, and methods scoring below the floor's lower edge are simply lucky
#   relative to that draw.
# - A method that died mid-run shows "[died @step k/n]"; its time averages
#   cover only its live steps, so dead methods must not be ranked against
#   survivors.

using HDF5
using Statistics

dir = length(ARGS) >= 1 ? ARGS[1] : "sliced_campaign"
files = sort(filter(endswith(".h5"), readdir(dir; join = true)))

isempty(files) && error("no .h5 files in $dir")

# metric rows: sw1, mshift, covrel, skew, kurt, p_med, p_bonf, tv
COLS = ["sw1", "mshift", "covrel", "skew", "kurt", "p_med", "p_bonf", "tv"]

fmtv(v) = v === nothing ? "dead" : string(round(v; sigdigits = 3))

for f in files
    local metrics, methods, dead_names, dead_reasons
    dead_names = String[]
    dead_reasons = String[]
    h5open(f, "r") do h
        metrics = read(h, "metrics")
        methods = attrs(h)["methods"]
        if haskey(attrs(h), "dead_names")
            dead_names = attrs(h)["dead_names"]
            dead_names = dead_names isa HDF5.Attribute ? read(dead_names) : dead_names
            dead_reasons = attrs(h)["dead_reasons"]
            dead_reasons = dead_reasons isa HDF5.Attribute ? read(dead_reasons) : dead_reasons
        end
    end
    name = split(basename(f), ".")[1]
    nsteps = size(metrics, 3)

    floor_idx = [i for (i, m) in enumerate(methods) if startswith(String(m), "MC replica")]
    method_idx = [i for (i, m) in enumerate(methods) if !startswith(String(m), "MC replica")]

    death(i) = findfirst(s -> all(isnan, view(metrics, i, :, s)), 1:nsteps)
    live_avg(i, k) = begin
        v = mean(filter(isfinite, metrics[i, k, :]))
        isfinite(v) ? v : nothing
    end

    function print_row(label, i)
        row = [rpad(fmtv(live_avg(i, k)), 13) for k in 1:8]
        d = death(i)
        tag = d === nothing ? "" : " [died @step $d/$nsteps]"
        println(rpad(label, 26), join(row, ""), tag)
    end

    println("\n=== $name (steps: $nsteps) ===")
    any(death(i) !== nothing for i in method_idx) && println(
        "NOTE: time averages cover live steps only; do not rank dead methods against survivors.")
    println(rpad("method", 26), join(rpad.(COLS, 13), ""))
    for i in method_idx
        print_row(rpad(String(methods[i]), 26), i)
    end

    # Noise floor as a distribution over replicas (per metric, time-averaged).
    if !isempty(floor_idx)
        for k in (1, 2, 3)   # sw1, mshift, covrel: the headline floor metrics
            vals = [live_avg(i, k) for i in floor_idx]
            vv = filter(x -> x !== nothing, vals)
            isempty(vv) && continue
            lo, hi = extrema(vv)
            println("noise floor ($(COLS[k])): min/mean/max over $(length(vv)) replica(s) = ",
                round(lo; sigdigits = 3), " / ", round(mean(vv); sigdigits = 3), " / ",
                round(hi; sigdigits = 3))
        end
    end
end
