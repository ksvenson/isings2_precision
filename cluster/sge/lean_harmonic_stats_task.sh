#!/usr/bin/env bash
# One array task = one (n_refine, shard_index) point of the
# lean_harmonic_stats ladder (bin/lean_harmonic_stats -- online |S_lm|^2 +
# magnetization-moment accumulation, no raw configs / no full M_l matrix,
# see src/lean_harmonic_stats.cc's header). N_SHARDS independent-seed
# shards per ladder point, matching production_shard_task.sh's task-index
# layout/parallelism convention -- more shards means more concurrent SGE
# tasks (spread across more compute nodes) AND more total statistics, at
# the same per-shard n_traj. Shards for the same n_refine are pooled at
# analysis time (scripts/analyze_lean_harmonic_stats.py's combine() -- and
# scripts/plot_lean_ladder.py's ladder driver -- already accept multiple
# files per point, no separate combining step needed).
#
# Task-index layout:
#   global_idx = SGE_TASK_ID - 1
#   shard_idx  = global_idx % N_SHARDS
#   l_idx      = global_idx / N_SHARDS
#   n_refine   = LADDER[l_idx]
#
# Required environment (set by the submit script via `qsub -v`):
#   ROOT LADDER_CSV N_SHARDS OUT_ROOT L_MAX COUPLING_RULE N_THERM N_TRAJ
#   N_SKIP N_WOLFF N_METROPOLIS JACK_BLOCK_SIZE SEED_BASE
# Optional: MESH_MODE (default naive), EQUAL_AREA_ITERS, EQUAL_AREA_STEP,
#   MESH_CACHE_DIR -- added 2026-08-27 once lean_harmonic_stats.cc gained
#   --mesh_mode support (see its header comment); unset MESH_MODE keeps
#   this task script's existing naive-only behavior unchanged.
set -euo pipefail
MESH_MODE="${MESH_MODE:-naive}"

: "${SGE_TASK_ID:?must run as an SGE array task (qsub -t)}"
GLOBAL_IDX=$((SGE_TASK_ID - 1))
SHARD_IDX=$((GLOBAL_IDX % N_SHARDS))
L_IDX=$((GLOBAL_IDX / N_SHARDS))
IFS=':' read -r -a LADDER <<<"$LADDER_CSV"
NREFINE="${LADDER[$L_IDX]}"
SEED=$((SEED_BASE + GLOBAL_IDX))

EXE="$ROOT/bin/lean_harmonic_stats"
test -x "$EXE"

mkdir -p "$OUT_ROOT"

echo "task=$SGE_TASK_ID n_refine=$NREFINE shard=$SHARD_IDX seed=$SEED out_root=$OUT_ROOT"

EXTRA_ARGS=(--mesh_mode "$MESH_MODE")
if [[ "$MESH_MODE" != "naive" ]]; then
  EXTRA_ARGS+=(--equal_area_iters "${EQUAL_AREA_ITERS:-20000}" --equal_area_step "${EQUAL_AREA_STEP:-0.3}")
  if [[ -n "${MESH_CACHE_DIR:-}" ]]; then
    EXTRA_ARGS+=(--mesh_cache_dir "$MESH_CACHE_DIR")
  fi
fi

# REQUIRE_MESH_CACHE=1 (opt-in, added 2026-12-04): refuse to run unless the
# prewarmed mesh cache for this ladder point is present and byte-complete.
#
# Without this, a missing or truncated cache is a silent cache MISS: the
# driver relaxes the mesh itself -- hours at large n_refine -- and every
# shard of the point does so at once, racing to rewrite the same cache
# file. That is the failure the prewarm stage exists to prevent. Submit
# scripts that start production with `-hold_jid <prewarm>` (rather than
# blocking on `qsub -sync y`) set this, because `-hold_jid` releases this
# task when the prewarm job ENDS, whether or not it succeeded. With the
# check, a failed prewarm costs seconds per task and a clear log line,
# instead of hours of duplicated relaxation.
#
# Expected size: S2.h WritePositions writes an int32 n_sites header plus
# n_sites * 3 doubles; for q=5, n_sites = 10*n^2 + 2, so the file is
# 4 + 24*(10*n^2 + 2) = 240*n^2 + 52 bytes (verified 2026-10-04).
if [[ "${REQUIRE_MESH_CACHE:-0}" == "1" && "$MESH_MODE" != "naive" ]]; then
  case "$MESH_MODE" in
    equal_area) SUFFIX=_eqarea ;;
    equal_rp)   SUFFIX=_eqrp ;;
    *) echo "ERROR: REQUIRE_MESH_CACHE set for unknown mesh_mode $MESH_MODE" >&2; exit 1 ;;
  esac
  : "${MESH_CACHE_DIR:?REQUIRE_MESH_CACHE=1 needs MESH_CACHE_DIR}"
  CACHE="$MESH_CACHE_DIR/q5k${NREFINE}${SUFFIX}_step$(printf '%.3f' "${EQUAL_AREA_STEP:-0.3}").dat"
  WANT=$((240 * NREFINE * NREFINE + 52))
  GOT=$(stat -c%s "$CACHE" 2>/dev/null || echo 0)
  if [[ "$GOT" != "$WANT" ]]; then
    echo "ERROR: mesh cache for n_refine=$NREFINE is missing or incomplete" >&2
    echo "       $CACHE: $GOT bytes, expected $WANT" >&2
    echo "       The prewarm job for this point failed or was killed. Not relaxing" >&2
    echo "       the mesh here (every shard would do it at once). Re-run the prewarm" >&2
    echo "       for this point, then resubmit this point's production." >&2
    exit 1
  fi
  echo "mesh cache verified: $CACHE ($GOT bytes)"
fi

"$EXE" --q 5 --n_refine "$NREFINE" --l_max "$L_MAX" \
  --coupling_rule "$COUPLING_RULE" --data_dir "$OUT_ROOT" \
  --n_therm "$N_THERM" --n_traj "$N_TRAJ" --n_skip "$N_SKIP" \
  --n_wolff "$N_WOLFF" --n_metropolis "$N_METROPOLIS" --seed "$SEED" \
  --jack_block_size "$JACK_BLOCK_SIZE" "${EXTRA_ARGS[@]}"
