#!/usr/bin/env bash
# HIGHER-STATISTICS naive-vs-equal_area kappa2_r ladder up to n_refine=512.
# Copied from submit_lean_ladder_768.sh per CLAUDE.md's "copy, don't edit
# in place" convention.
#
# Purpose: shrink the error bars -- and, more importantly, the statistical
# BIAS floor -- on kappa2_r. journal.md 2026-12-04 shows the raw kappa2_r
# estimator carries an upward bias of ~(2l+2)/N (N = pooled measurements
# per ladder point), independent of n_refine. That floor is the same order
# as equal_area's reported l>=3 "plateau" at every statistics level this
# campaign has run. Error bars shrink as 1/sqrt(N); the floor shrinks as
# 1/N, so more statistics attacks it twice as fast.
#
# WHAT IS CHANGED vs the 768 push, and why:
#   N_SHARDS     32 -> 96 (overridable). Shards are THE statistics lever:
#                they add measurements without lengthening any task, so
#                per-task walltime and walltime-kill exposure are unchanged.
#   ladder       stops at 512 (768 dropped).
#   H_RT_LONG    120h -> 48h. Top rung is now 512 (~24-30h/shard measured
#                on the 512 push); a shorter limit queues faster.
#   PE_LONG      4 -> 2. 512 needs ~5.1 GB (1.96 kB/site measured), which
#                the 512 push ran without any reservation; 2 slots is margin.
#   seeds        disjoint from every earlier push (see SEED_* below).
#   submission   FULLY DETACHED (2026-12-04): every job is submitted in
#                one pass with `-hold_jid` dependencies and the script
#                exits in about a second -- no `qsub -sync y`, no nohup,
#                safe to log out immediately. See "Submission" below.
#
# WHAT IS DELIBERATELY *NOT* CHANGED: every physics and per-shard
# statistics parameter (l_max, coupling rule, n_therm, n_traj, n_skip,
# n_wolff, n_metropolis, jack_block_size, mesh relaxation). That makes this
# push's shards POOLABLE with the 768 push's shards at every n_refine<=512:
# same estimator, equal-size jackknife blocks (which the bias correction
# assumes), just more of them. 96 new + 32 existing = 128 shards = 4x the
# measurements: error bars halve, bias floor quarters. Pooling is a
# symlink, see the epilogue this script prints.
#
# n_skip and n_wolff/n_metropolis were checked, not assumed (journal
# 2026-12-04): integrated autocorrelation of the kappa2 inputs is ~0.5-0.6
# sweeps (i.e. already near-independent), and a measurement costs about as
# much as an update sweep. n_skip=1 would buy ~25% efficiency at most, not
# worth breaking poolability.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

# Split ladder: cheap rungs vs expensive rungs. Overridable from the
# environment to run a subset (e.g. LADDER_SHORT="" LADDER_LONG="512").
LADDER_SHORT="${LADDER_SHORT-4:6:8:12:16:24:32:48:64:96:128}"
LADDER_LONG="${LADDER_LONG-192:256:384:512}"
LADDER_ALL="$(echo "${LADDER_SHORT:+$LADDER_SHORT:}${LADDER_LONG}" | sed 's/^://; s/:$//')"

# Which mesh modes to submit (default both). A recovery that only needs to
# redo equal_area -- the only mode that depends on a prewarm -- should set
# MODES=equal_area, so the already-successful naive shards are not
# duplicated.
MODES="${MODES:-naive equal_area}"
want_mode() { [[ " $MODES " == *" $1 "* ]]; }

IFS=':' read -r -a LADDER <<<"$LADDER_ALL"
N_POINTS=${#LADDER[@]}

N_SHARDS=${N_SHARDS:-96}
L_MAX=8
COUPLING_RULE=exact_sinh
N_THERM=2000
N_TRAJ=70000
N_SKIP=2
N_WOLFF=5
N_METROPOLIS=4
# n_traj/n_skip = 35000 measurements/shard; /1000 = 35 native blocks/shard,
# x96 shards = 3360 pooled blocks/point (4480 once pooled with the 768
# push), far past PLAN.md step 5's gate of 10*(2*l_max+1) = 170. Recomputed
# per directive.md; it lands on the 768 push's value because n_traj is
# unchanged -- and MUST, since the jackknife bias correction assumes
# equal-size blocks across everything that gets pooled.
JACK_BLOCK_SIZE=1000
EQUAL_AREA_ITERS=20000
EQUAL_AREA_STEP=0.3


H_RT_SHORT=12:00:00
H_RT_LONG=48:00:00
H_RT_PREWARM=12:00:00
H_RT_PREWARM_SHORT=2:00:00
PE_LONG=2

# Output directory. A NEW run is stamped with today's date; a SKIP_PREWARM
# recovery run instead adopts the most recent existing run directory.
#
# That asymmetry is deliberate. This ladder's prewarm runs for hours, so a
# recovery is typically attempted the NEXT day -- and a plain date stamp
# would then invent a fresh directory, find an empty mesh_cache, and
# refuse, for no reason other than the clock. Resolving the latest
# existing directory instead means neither path ever needs a filepath
# passed in by hand. OUT_ROOT_BASE still overrides both, for the case of
# several runs on disk and a specific older one to resume.
if [[ -n "${OUT_ROOT_BASE:-}" ]]; then
  : # caller chose explicitly; respect it
elif [[ "${SKIP_PREWARM:-0}" == "1" ]]; then
  # newest first; -maxdepth/-mindepth keep this to the run dirs themselves
  # Match <name>_YYYY-MM-DD exactly: a looser '<name>_*' also matches the
  # sibling <run>_naive_logs / _eqarea_logs dirs, which running tasks write
  # into later and so are usually the NEWEST -- recovery would then pick a
  # log directory (found and fixed 2026-12-11).
  OUT_ROOT_BASE=$(find "$ROOT/campaign_runs" -mindepth 1 -maxdepth 1 -type d \
                    -regextype posix-extended -regex '.*/lean_ladder_512_histats_[0-9]{4}-[0-9]{2}-[0-9]{2}' \
                    -printf '%T@ %p\n' 2>/dev/null \
                  | sort -rn | head -1 | cut -d' ' -f2-)
  if [[ -z "$OUT_ROOT_BASE" ]]; then
    echo "ERROR: SKIP_PREWARM=1 but no campaign_runs/lean_ladder_512_histats_* dir exists." >&2
    echo "       Nothing to resume -- run without SKIP_PREWARM to start fresh." >&2
    exit 1
  fi
  echo "SKIP_PREWARM: resuming most recent run dir $OUT_ROOT_BASE"
else
  OUT_ROOT_BASE="$ROOT/campaign_runs/lean_ladder_512_histats_$(date +%F)"
fi
OUT_ROOT_NAIVE="$OUT_ROOT_BASE/naive"
OUT_ROOT_EQAREA="$OUT_ROOT_BASE/eqarea"
MESH_CACHE_DIR="$OUT_ROOT_BASE/mesh_cache"
# SGE's -o log directory must exist before qsub runs or every task fails
# immediately (Eqw, "can't open output file ... Is a directory").
mkdir -p "$OUT_ROOT_NAIVE" "$OUT_ROOT_EQAREA" "$MESH_CACHE_DIR" \
         "${OUT_ROOT_BASE}_naive_logs" "${OUT_ROOT_BASE}_eqarea_logs"

# Seeds. Every task's seed is SEED_BASE + its 0-based task index, and each
# arm restarts its index at 0, so arms must be spaced by at least their
# task count. With N_SHARDS overridable, compute the spacing instead of
# hard-coding it (the 768 script's fixed +1000 spacing would collide at
# 96 shards: its short arm alone is 11*96 = 1056 tasks).
#
# A rerun INTO AN EXISTING campaign directory (e.g. one failed mesh size,
# resubmitted with OUT_ROOT_BASE=<that dir>) must not reuse the first
# submission's seeds. Each submission records its seed range in jobs.txt;
# a later one starts where the last recorded range ended.
#
# Then assert no range overlaps an earlier push: 768 push used
# [920000,921352) [921000,921160) [930000,930352) [931000,931160);
# 512 push [900000,900480) [910000,910480).
JOBS_FILE="$OUT_ROOT_BASE/jobs.txt"
IFS=':' read -r -a _S <<<"$LADDER_SHORT"; IFS=':' read -r -a _L <<<"$LADDER_LONG"
[[ -z "$LADDER_SHORT" ]] && _S=(); [[ -z "$LADDER_LONG" ]] && _L=()
N_SHORT_TASKS=$(( ${#_S[@]} * N_SHARDS )); N_LONG_TASKS=$(( ${#_L[@]} * N_SHARDS ))
SEED_START=940000
if [[ -f "$JOBS_FILE" ]]; then
  PRIOR_END=$(sed -nE 's/^# .*seeds \[[0-9]+,([0-9]+)\).*/\1/p' "$JOBS_FILE" | sort -n | tail -1)
  if [[ -n "$PRIOR_END" ]]; then
    SEED_START=$PRIOR_END
    echo "existing campaign dir: seeds continue from $SEED_START (after earlier submissions)"
  fi
fi
SEED_NAIVE_SHORT=$SEED_START
SEED_NAIVE_LONG=$(( SEED_NAIVE_SHORT + N_SHORT_TASKS ))
SEED_EQAREA_SHORT=$(( SEED_NAIVE_LONG + N_LONG_TASKS ))
SEED_EQAREA_LONG=$(( SEED_EQAREA_SHORT + N_SHORT_TASKS ))
SEED_END=$(( SEED_EQAREA_LONG + N_LONG_TASKS ))
if (( SEED_NAIVE_SHORT < 931160 || SEED_END > 2**31 )); then
  echo "ERROR: seed ranges overlap an earlier push or overflow" >&2; exit 1
fi

SIM_SHA=$(sha256sum "$ROOT/bin/lean_harmonic_stats" | cut -d' ' -f1)
# A recovery re-run must not overwrite the original manifest -- that file is
# this push's provenance record, and the rerun's timestamp/sha would silently
# replace the ones that actually produced the prewarmed meshes.
MANIFEST="$OUT_ROOT_BASE/manifest.json"
if [[ -f "$MANIFEST" ]]; then
  echo "keeping existing $MANIFEST (not overwriting on a re-run)"
  MANIFEST=/dev/null
fi
cat > "$MANIFEST" <<EOF
{
  "campaign_id": "ising_s2_precision_lean_harmonic_stats",
  "stage": "$(basename "$OUT_ROOT_BASE")",
  "ladder": [$(IFS=,; echo "${LADDER[*]}")],
  "ladder_short": "$LADDER_SHORT", "ladder_long": "$LADDER_LONG",
  "n_shards": $N_SHARDS, "l_max": $L_MAX, "coupling_rule": "$COUPLING_RULE",
  "n_therm": $N_THERM, "n_traj": $N_TRAJ, "n_skip": $N_SKIP,
  "n_wolff": $N_WOLFF, "n_metropolis": $N_METROPOLIS,
  "jack_block_size": $JACK_BLOCK_SIZE,
  "mesh_modes_compared": ["naive", "equal_area"],
  "equal_area_iters": $EQUAL_AREA_ITERS, "equal_area_step": $EQUAL_AREA_STEP,
  "seed_base_naive": $SEED_NAIVE_SHORT, "seed_base_eqarea": $SEED_EQAREA_SHORT,
  "h_rt_short": "$H_RT_SHORT", "h_rt_long": "$H_RT_LONG", "pe_long": $PE_LONG,
  "simulator_sha256": "$SIM_SHA",
  "note": "higher-statistics ladder to n_refine=512; per-shard params identical to lean_ladder_768 so shards pool with it at n_refine<=512"
}
EOF
[[ "$MANIFEST" == /dev/null ]] || echo "wrote $MANIFEST"

test -x "$ROOT/bin/lean_harmonic_stats" || { echo "ERROR: build bin/lean_harmonic_stats first" >&2; exit 1; }
test -x "$ROOT/bin/ising_s2_crit"       || { echo "ERROR: run cluster/build.sh first" >&2; exit 1; }

# ---------------------------------------------------------------
# Submission. EVERYTHING goes to the scheduler in one pass and this script
# exits within seconds -- no `qsub -sync y`, no waiting, nothing to keep
# alive in the background. Once it returns you can log out: every job
# belongs to SGE, not to your shell.
#
# Ordering is expressed to SGE instead of enforced by this script:
#
#   prewarm_short (n<=128)  --hold-->  eqarea_short production
#   prewarm_long  (n>=192)  --hold-->  eqarea_long  production
#   naive_short, naive_long           (no mesh cache needed: start at once)
#
# Two prewarm arrays instead of one so the cheap rungs' equal_area
# production is not held for hours behind the n=512 relaxation.
#
# Why this is safe now when it was avoided before: `-hold_jid` releases a
# held job when the job it waits on ENDS, even if that job FAILED. So the
# equal_area arms run with REQUIRE_MESH_CACHE=1, which makes each task
# check its ladder point's cache is byte-complete and exit in milliseconds
# if not (lean_harmonic_stats_task.sh), and the prewarm task verifies its
# own output so a failure shows up as a nonzero exit_status in qacct
# (prewarm_mesh_cache_task.sh). A failed prewarm therefore costs a few
# seconds of failed tasks and a clear log line, never hours of shards
# racing to relax the same mesh.
#
# Recovery if a prewarm point fails: fix the cause, then redo just that
# point's equal_area work in the SAME campaign directory, e.g. for n=512:
#   MODES=equal_area LADDER_SHORT="" LADDER_LONG=512 \
#   OUT_ROOT_BASE=campaign_runs/lean_ladder_512_histats_<date> \
#   bash cluster/sge/submit_lean_ladder_512_histats.sh
# MODES=equal_area leaves the (successful) naive shards alone; seeds
# automatically continue past the earlier submission (see Seeds above).
#
# SKIP_PREWARM=1 still means "the caches already exist; submit production
# only": no prewarm jobs, no holds, and the caches are verified here first.
# ---------------------------------------------------------------
STEP_FMT=$(printf '%.3f' "$EQUAL_AREA_STEP")
SUBMITTED=()

# If any qsub after the first one fails, the jobs already submitted keep
# running. Say exactly which ones, so they can be qdel'd before retrying.
ERR_REPORTED=0
on_error() {
  # set -E (below) makes this fire inside functions and $(...) too, so it
  # can trigger at several nesting levels for one failure. Report once,
  # from the top-level shell, which is where SUBMITTED is authoritative.
  (( BASH_SUBSHELL == 0 && ERR_REPORTED == 0 )) || return 0
  ERR_REPORTED=1
  echo >&2
  echo "ERROR: submission failed partway." >&2
  if ((${#SUBMITTED[@]})); then
    echo "       Already submitted (qdel these before retrying): ${SUBMITTED[*]}" >&2
  else
    echo "       No job ids were recorded. (If the error above is an unparseable" >&2
    echo "       qsub output, that one job may exist anyway: qstat -u \$USER.)" >&2
  fi
}
set -E   # without errtrace, the ERR trap never fires inside functions or \$(...)
trap on_error ERR

# qsub -terse prints "1234567" (single job) or "1234567.1-16:1" (array);
# keep only the numeric job id, and refuse anything else.
qsub_id() {
  local out id
  out=$(qsub -terse "$@")
  id="${out%%.*}"
  if [[ ! "$id" =~ ^[0-9]+$ ]]; then
    echo "ERROR: could not parse a job id from qsub output: '$out'" >&2
    echo "       qsub may still have created that job -- check: qstat -u \$USER" >&2
    return 1
  fi
  echo "$id"
}

record() {  # name id  -> remember for jobs.txt and for on_error
  SUBMITTED+=("$2")
  printf '%-34s %s\n' "$1" "$2" >> "$JOBS_FILE"
}

cache_complete() {  # n -> success iff the equal_area cache is byte-complete
  local f="$MESH_CACHE_DIR/q5k${1}_eqarea_step${STEP_FMT}.dat"
  [[ "$(stat -c%s "$f" 2>/dev/null || echo 0)" == "$((240 * $1 * $1 + 52))" ]]
}

submit_prewarm() {  # name ladder_csv h_rt pe  -> echoes job id ("" if ladder empty)
  local name=$1 ladder_csv=$2 h_rt=$3 pe=$4
  [[ -z "$ladder_csv" ]] && return 0
  local n; IFS=':' read -r -a arr <<<"$ladder_csv"; n=${#arr[@]}
  local pe_args=(); [[ -n "$pe" ]] && pe_args=(-pe omp "$pe")
  qsub_id -P qfe -N "$name" -j y -o "$OUT_ROOT_BASE/" \
    -t "1-$n" -l h_rt="$h_rt" "${pe_args[@]}" \
    -v ROOT="$ROOT",LADDER_CSV="$ladder_csv",L_MAX="$L_MAX",EQUAL_AREA_ITERS="$EQUAL_AREA_ITERS",EQUAL_AREA_STEP="$EQUAL_AREA_STEP",MESH_CACHE_DIR="$MESH_CACHE_DIR",MESH_MODE=equal_area \
    "$ROOT/cluster/sge/prewarm_mesh_cache_task.sh"
}

submit_arm() {  # name ladder out logdir h_rt pe seed_base mesh_mode hold_jid
  local name=$1 ladder_csv=$2 out_root=$3 logdir=$4 h_rt=$5 pe=$6 seed_base=$7 mesh_mode=$8 hold=${9:-}
  [[ -z "$ladder_csv" ]] && { echo "  skipping $name (empty ladder)"; return 0; }
  local n_points n_tasks
  IFS=':' read -r -a arr <<<"$ladder_csv"
  n_points=${#arr[@]}
  n_tasks=$((n_points * N_SHARDS))

  local extra=()
  [[ -n "$pe" ]] && extra+=(-pe omp "$pe")
  [[ -n "$hold" ]] && extra+=(-hold_jid "$hold")

  local vars="ROOT=$ROOT,LADDER_CSV=$ladder_csv,N_SHARDS=$N_SHARDS,OUT_ROOT=$out_root"
  vars+=",L_MAX=$L_MAX,COUPLING_RULE=$COUPLING_RULE,N_THERM=$N_THERM,N_TRAJ=$N_TRAJ"
  vars+=",N_SKIP=$N_SKIP,N_WOLFF=$N_WOLFF,N_METROPOLIS=$N_METROPOLIS"
  vars+=",JACK_BLOCK_SIZE=$JACK_BLOCK_SIZE,SEED_BASE=$seed_base,MESH_MODE=$mesh_mode"
  if [[ "$mesh_mode" != naive ]]; then
    vars+=",EQUAL_AREA_ITERS=$EQUAL_AREA_ITERS,EQUAL_AREA_STEP=$EQUAL_AREA_STEP"
    vars+=",MESH_CACHE_DIR=$MESH_CACHE_DIR,REQUIRE_MESH_CACHE=1"
  fi

  local id
  id=$(qsub_id -P qfe -N "$name" -j y -o "$logdir/" \
    -t "1-$n_tasks" -l h_rt="$h_rt" "${extra[@]}" \
    -v "$vars" \
    "$ROOT/cluster/sge/lean_harmonic_stats_task.sh")
  record "$name" "$id"
  printf '  %-34s job %-9s %4d pts x %d shards = %5d tasks  h_rt=%s%s%s\n' \
    "$name" "$id" "$n_points" "$N_SHARDS" "$n_tasks" "$h_rt" \
    "${pe:+  -pe omp $pe}" "${hold:+  (held until job $hold ends)}"
}

# Append, never truncate: a rerun into this directory must keep the
# earlier submissions' job ids (and the seed ranges read above).
printf '# %s  modes=[%s] short=[%s] long=[%s] shards=%s  seeds [%s,%s)\n' \
  "$(date '+%F %T')" "$MODES" "$LADDER_SHORT" "$LADDER_LONG" "$N_SHARDS" \
  "$SEED_START" "$SEED_END" >> "$JOBS_FILE" 2>/dev/null || JOBS_FILE=/dev/null
HOLD_SHORT=""; HOLD_LONG=""

if [[ "${SKIP_PREWARM:-0}" == "1" ]] && want_mode equal_area; then
  echo "=== prewarm: SKIPPED (SKIP_PREWARM=1) -- verifying existing caches ==="
  MISSING=()
  for n in "${LADDER[@]}"; do cache_complete "$n" || MISSING+=("$n"); done
  if ((${#MISSING[@]})); then
    echo "ERROR: mesh cache missing or incomplete for n_refine: ${MISSING[*]}" >&2
    echo "       (in $MESH_CACHE_DIR). Nothing submitted." >&2
    trap - ERR; exit 1
  fi
  echo "  all $N_POINTS caches verified byte-complete"
elif ! want_mode equal_area; then
  echo "=== prewarm: not needed (MODES=$MODES has no equal_area) ==="
else
  echo "=== submitting prewarm (equal_area mesh relaxation) ==="
  HOLD_SHORT=$(submit_prewarm s2prec_ladder512hs_prewarm_short "$LADDER_SHORT" "$H_RT_PREWARM_SHORT" "")
  [[ -n "$HOLD_SHORT" ]] && { record s2prec_ladder512hs_prewarm_short "$HOLD_SHORT"; echo "  prewarm_short (n<=128)  job $HOLD_SHORT"; }
  HOLD_LONG=$(submit_prewarm s2prec_ladder512hs_prewarm_long "$LADDER_LONG" "$H_RT_PREWARM" "$PE_LONG")
  [[ -n "$HOLD_LONG" ]] && { record s2prec_ladder512hs_prewarm_long "$HOLD_LONG"; echo "  prewarm_long  (n>=192)  job $HOLD_LONG"; }
fi

echo "=== submitting production ==="
# An arm whose mode is not in MODES gets an empty ladder, which submit_arm skips.
LADDER_SHORT_N=""; LADDER_LONG_N=""; LADDER_SHORT_E=""; LADDER_LONG_E=""
if want_mode naive;      then LADDER_SHORT_N=$LADDER_SHORT; LADDER_LONG_N=$LADDER_LONG; fi
if want_mode equal_area; then LADDER_SHORT_E=$LADDER_SHORT; LADDER_LONG_E=$LADDER_LONG; fi
submit_arm s2prec_ladder512hs_naive_short  "$LADDER_SHORT_N" "$OUT_ROOT_NAIVE"  "${OUT_ROOT_BASE}_naive_logs"  "$H_RT_SHORT" ""        $SEED_NAIVE_SHORT  naive
submit_arm s2prec_ladder512hs_naive_long   "$LADDER_LONG_N"  "$OUT_ROOT_NAIVE"  "${OUT_ROOT_BASE}_naive_logs"  "$H_RT_LONG"  "$PE_LONG" $SEED_NAIVE_LONG   naive
submit_arm s2prec_ladder512hs_eqarea_short "$LADDER_SHORT_E" "$OUT_ROOT_EQAREA" "${OUT_ROOT_BASE}_eqarea_logs" "$H_RT_SHORT" ""        $SEED_EQAREA_SHORT equal_area "$HOLD_SHORT"
submit_arm s2prec_ladder512hs_eqarea_long  "$LADDER_LONG_E"  "$OUT_ROOT_EQAREA" "${OUT_ROOT_BASE}_eqarea_logs" "$H_RT_LONG"  "$PE_LONG" $SEED_EQAREA_LONG  equal_area "$HOLD_LONG"
trap - ERR

cat <<EOF

All jobs are with the scheduler. You can log out now; nothing depends on
this shell. Job ids are saved in $JOBS_FILE

track with:
  bash cluster/sge/job_progress.sh $OUT_ROOT_BASE $N_SHARDS
  qstat -u \$USER -g d                          # every task, with its state
  qacct -j <jobid> | grep -c 'exit_status  0'   # after an array finishes
cancel everything from this push:
  qdel \$(awk '!/^#/{print \$2}' $JOBS_FILE)

once complete:
  # 1. sanity-check shard counts (expect $N_SHARDS files per rung per mode, before pooling)
  for d in "$OUT_ROOT_NAIVE" "$OUT_ROOT_EQAREA"; do
    echo "\$d"; ls "\$d" | sed 's/_lean_.*//' | sort | uniq -c
  done
  # 2. OPTIONAL: pool with the 768 push's shards at n_refine<=512 (same
  #    per-shard params, disjoint seeds, so filenames cannot collide).
  #    Symlinks keep each file's provenance in its original run dir.
  #    Do NOT pool the 768 push's q5k768 files -- that rung is not in this ladder.
  #    R768=campaign_runs/lean_ladder_768_<date>
  #    for m in naive eqarea; do for f in "\$R768/\$m"/q5k*_lean_*.dat; do
  #      n=\$(basename "\$f" | sed -E 's/^q5k([0-9]+).*/\\1/'); [ "\$n" -le 512 ] || continue
  #      ln -s "\$(readlink -f "\$f")" "$OUT_ROOT_BASE/\$m/"; done; done
  # 3. the target figure, plus the bias-corrected version
  .venv_plot/bin/python scripts/plot_mesh_compare_full.py \\
      "$OUT_ROOT_NAIVE" "$OUT_ROOT_EQAREA" --l_max $L_MAX --bias_corrected \\
      -o "$OUT_ROOT_BASE/plots"
  # -> $OUT_ROOT_BASE/plots/mesh_compare_kappa2_r_vs_invL.png
  # 4. the per-mode numeric tables behind it
  .venv_plot/bin/python scripts/symmetry_check_lean_kappa2.py "$OUT_ROOT_NAIVE"  --l_max $L_MAX
  .venv_plot/bin/python scripts/symmetry_check_lean_kappa2.py "$OUT_ROOT_EQAREA" --l_max $L_MAX
EOF
