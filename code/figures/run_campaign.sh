#!/bin/bash
# Sliced-diagnostics comparison campaign (c) tatjam 2026
# SPDX-License-Identifier: GPL-3.0-or-later
# ---------------------------------------------
# Full grid: 3 orbits x 3 covariances in J2-only, plus the drag scenario on the
# three large-covariance cases. Resumable: runs with an existing output file are
# skipped, so the script can be stopped and restarted.
#
# Recipe (~12 h on 12 cores with 4 floor replicas):
#   cd code/figures && ./run_campaign.sh
# Then summarise:
#   julia --project=. CampaignSummary.jl sliced_campaign
#
# Defaults set below (overridable via environment):
#   SLICED_UT_ALPHA = 0.1   fair α for the Euclidean UT (was 1e-3, which
#                           amplifies ODE solver noise into tens of metres
#                           per step and broke UT even at small covariance)
#   SLICED_NREPLICA = 4     independent noise-floor replicas: the floor is
#                           reported as a range, not one random draw
#
# Knobs (environment):
#   CAMPAIGN_NSAMPLES   truth/replica sample count (default 3000)
#   CAMPAIGN_HOURS      horizon per run (default 48)
#   CAMPAIGN_STEP       step size in hours (default 2)
#   CAMPAIGN_HEARTBEAT  seconds between progress lines (default 60, 0 = off)
#   SLICED_MAX_COV_TRACE  trace(P) at which a method is killed (default 1e20)
#   SLICED_METHOD_TIMEOUT per-method wall-clock budget in seconds (default 900)

set -u
cd "$(dirname "$0")"
export SLICED_UT_ALPHA=${SLICED_UT_ALPHA:-0.1}
export SLICED_NREPLICA=${SLICED_NREPLICA:-4}
OUTDIR=${CAMPAIGN_OUTDIR:-sliced_campaign}
mkdir -p "$OUTDIR"

NS=${CAMPAIGN_NSAMPLES:-3000}
H=${CAMPAIGN_HOURS:-48}
ST=${CAMPAIGN_STEP:-2}
HEARTBEAT=${CAMPAIGN_HEARTBEAT:-60}

ts() { date '+%Y-%m-%d %H:%M:%S'; }

fmt_dur() { # seconds -> 1h02m03s
    local s=$1
    printf '%dh%02dm%02ds' $((s / 3600)) $(((s % 3600) / 60)) $((s % 60))
}

run() { # case cov drag
    local case=$1 cov=$2 drag=$3
    local name="case${case}_cov${cov}"
    [ "$drag" = "1" ] && name="${name}_drag"
    local out="$OUTDIR/${name}.h5"
    local log="$OUTDIR/${name}.log"
    if [ -f "$out" ]; then
        echo "[$(ts)] [skip] $out exists"
        return
    fi
    echo "[$(ts)] [run ] $out (nsamples=$NS hours=$H step=$ST)"
    local t0=$SECONDS
    SLICED_CASE=$case SLICED_COV=$cov SLICED_DRAG=$drag \
        SLICED_HOURS=$H SLICED_STEP=$ST SLICED_NSAMPLES=$NS SLICED_OUT="$out.tmp" \
        julia -t auto --project=. SlicedComparison.jl > "$log" 2>&1 &
    local pid=$!
    # If the wrapper is interrupted, take the Julia child down with it so a
    # restart cannot race with an orphan writing the same .tmp file, and save
    # the per-step results as .partial BEFORE exiting — otherwise a Ctrl-C
    # would exit through the trap and a restart would overwrite the saved
    # steps. (The locals are visible to the trap while run() is executing.)
    trap 'kill "$pid" 2>/dev/null; [ -f "$out.tmp" ] && mv "$out.tmp" "$out.partial"; exit 130' INT TERM

    # Heartbeat: print elapsed time, log size and the last log line periodically
    # so a long run looks alive instead of silent.
    local last=$SECONDS
    while kill -0 "$pid" 2>/dev/null; do
        sleep 1
        if [ "$HEARTBEAT" -gt 0 ] && [ $((SECONDS - last)) -ge "$HEARTBEAT" ]; then
            last=$SECONDS
            local bytes lastline
            bytes=$(wc -c < "$log" 2>/dev/null || echo 0)
            lastline=$(tail -n 1 "$log" 2>/dev/null)
            [ -z "$lastline" ] && lastline="(no output yet)"
            echo "[$(ts)] [....] $name $(fmt_dur $((SECONDS - t0))) elapsed, log ${bytes}B: $lastline"
        fi
    done
    wait "$pid"
    local rc=$?

    if [ $rc -eq 0 ] && [ -f "$out.tmp" ]; then
        mv "$out.tmp" "$out"
        echo "[$(ts)] [done] $out in $(fmt_dur $((SECONDS - t0)))"
    else
        # keep partial results: SlicedComparison writes metrics after every
        # step, so a .partial file still holds all completed steps
        if [ -f "$out.tmp" ]; then
            mv "$out.tmp" "$out.partial"
            echo "[$(ts)] [FAIL] $out rc=$rc after $(fmt_dur $((SECONDS - t0))) (partial kept as $out.partial, see $log)"
        else
            echo "[$(ts)] [FAIL] $out rc=$rc after $(fmt_dur $((SECONDS - t0))) (see $log)"
        fi
    fi
}

echo "[$(ts)] campaign start: nsamples=$NS hours=$H step=$ST heartbeat=${HEARTBEAT}s"
CAMPAIGN_T0=$SECONDS

# J2-only grid: 3 orbits x 3 covariances
for c in 1 2 3; do
    for v in 1 2 3; do
        run "$c" "$v" 0
    done
done

# Drag scenario on the large-covariance cases (where methods separate)
for c in 1 2 3; do
    run "$c" 3 1
done

echo "[$(ts)] campaign complete: $OUTDIR (total $(fmt_dur $((SECONDS - CAMPAIGN_T0))))"
