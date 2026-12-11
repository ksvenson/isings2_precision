#!/usr/bin/env bash
# ======================================================================
#  TEMPLATE: submit a lean_harmonic_stats mesh-size ladder to SGE.
#
#  Start a new campaign:
#    cp cluster/sge/TEMPLATE_submit_lean_ladder.sh cluster/sge/submit_<name>.sh
#    edit the CONFIG block below (at least CAMPAIGN_NAME)
#    DRY_RUN=1 bash cluster/sge/submit_<name>.sh   # preview: plan, cost, commands
#    bash cluster/sge/submit_<name>.sh             # submit; returns in ~1 second
#
#  Once it returns you can log out. Every job belongs to the scheduler,
#  and the dependencies between them (prewarm before production) are
#  expressed to SGE with -hold_jid, not enforced by this script waiting.
#
#  The CONFIG block DEFINES the campaign, so change settings by editing
#  this file, not from the command line: the file is what git records.
#  The runtime switches below only choose WHICH PART of an already-defined
#  campaign to submit (dry runs, recovery); they never change what it is.
#
#  Runtime switches (environment variables):
#    DRY_RUN=1                 print everything, submit nothing, write nothing
#    RESUME=1                  add to this campaign's newest existing directory
#                              instead of starting a new dated one
#    SKIP_PREWARM=1            meshes are already cached; production only
#                              (implies RESUME=1)
#    ONLY_MODES="equal_area"   submit only these modes   (must be in MODES)
#    ONLY_RUNGS="512"          submit only these sizes   (must be in LADDER)
#    OUT_ROOT_BASE=<dir>       use exactly this campaign directory
#
#  Typical recovery, after one mesh size's prewarm failed and the cause is
#  fixed:  RESUME=1 ONLY_MODES=equal_area ONLY_RUNGS=512 bash <this file>
#
#  Full procedure: WORKFLOW.md.
# ======================================================================
set -euo pipefail

# ======================================================================
# CONFIG -- edit this block
# ======================================================================

# --- identity -------------------------------------------------------
# Short name, no spaces. Output goes to campaign_runs/<name>_<YYYY-MM-DD>/
# and job names start with s2_<name>_.
CAMPAIGN_NAME=CHANGE_ME

# --- what to simulate (physics) -------------------------------------
# Changing anything in this section makes the results a different
# experiment: they can't be pooled with, and may not be comparable to,
# campaigns that used other values.
MODES="naive equal_area"   # mesh types, any of: naive equal_area equal_rp
LADDER="4 6 8 12 16 24 32 48 64 96 128 192 256 384 512"   # mesh sizes (n_refine)
L_MAX=8                    # highest harmonic level measured
COUPLING_RULE=exact_sinh   # exact_sinh (production) | duality | owen_dual
EQUAL_AREA_ITERS=20000     # mesh-smoothing iteration cap (equal_area, equal_rp)
EQUAL_AREA_STEP=0.3        # mesh-smoothing initial step   (equal_area, equal_rp)

# --- how much statistics --------------------------------------------
# Per-point measurements = N_SHARDS * N_TRAJ / N_SKIP. Error bars shrink
# as 1/sqrt(that). Change N_SHARDS for precision: it adds independent jobs
# without making any job longer. The other values were measured to be
# near-optimal (journal.md 2026-12-04); campaigns can only be pooled if
# every value here except N_SHARDS matches.
N_SHARDS=32                # independent runs per (mode, mesh size)
N_THERM=2000               # sweeps discarded at the start of each run
N_TRAJ=70000               # sweeps after thermalization
N_SKIP=2                   # measure every N_SKIP-th sweep
N_WOLFF=5                  # cluster updates per sweep
N_METROPOLIS=4             # single-spin update passes per sweep
JACK_BLOCK_SIZE=1000       # measurements per jackknife block; must divide N_TRAJ/N_SKIP

# --- cluster resources ----------------------------------------------
# Mesh sizes >= LONG_FROM go to separate "long" job arrays, so cheap sizes
# don't queue under a long time limit. A DRY_RUN prints estimated run time
# and memory per size and warns if a limit below looks too tight.
LONG_FROM=192
H_RT_SHORT=12:00:00        # per-task wall-time limit, sizes <  LONG_FROM
H_RT_LONG=48:00:00         # per-task wall-time limit, sizes >= LONG_FROM
H_RT_PREWARM_SHORT=2:00:00 # mesh-smoothing jobs, sizes <  LONG_FROM
H_RT_PREWARM_LONG=12:00:00 # mesh-smoothing jobs, sizes >= LONG_FROM
PE_LONG=2                  # CPU slots per long task, requested only for the
                           # memory that comes with them (programs are
                           # single-threaded). "" = no request.
SGE_PROJECT=qfe

# --- random seeds ---------------------------------------------------
# "auto" starts after the highest seed recorded by ANY campaign under
# campaign_runs/ (each records its range in jobs.txt), so seeds never
# repeat. Set a number only to reproduce a specific earlier campaign.
SEED_START=auto

# ======================================================================
# END OF CONFIG -- nothing below needs editing for a normal campaign
# ======================================================================

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
TEMPLATE_VERSION=1
DRY_RUN="${DRY_RUN:-0}"
RESUME="${RESUME:-0}"
SKIP_PREWARM="${SKIP_PREWARM:-0}"
[[ "$SKIP_PREWARM" == 1 ]] && RESUME=1

# Seeds below this were used by campaigns that predate jobs.txt and are
# only recorded in journal.md (the highest: 943072, submit_lean_ladder_
# 512_histats.sh). auto-seeding never goes below it.
LEGACY_SEED_FLOOR=950000

die()  { echo "ERROR: $*" >&2; exit 1; }
warn() { echo "WARNING: $*" >&2; }
is_uint() { [[ "$1" =~ ^[0-9]+$ ]]; }
fcalc() { awk "BEGIN { printf \"%.6g\", $* }"; }        # floating-point arithmetic
hms_to_h() { awk -F: '{ printf "%.4g", $1 + $2/60 + $3/3600 }' <<<"$1"; }
in_list() { local x=$1; shift; for y in "$@"; do [[ "$x" == "$y" ]] && return 0; done; return 1; }

mode_dir()    { case $1 in naive) echo naive;; equal_area) echo eqarea;; equal_rp) echo eqrp;; esac; }
mode_suffix() { case $1 in naive) echo "";;    equal_area) echo _eqarea;; equal_rp) echo _eqrp;; esac; }

# ----------------------------------------------------------------------
# validate CONFIG
# ----------------------------------------------------------------------
[[ "$CAMPAIGN_NAME" != CHANGE_ME ]] || die "set CAMPAIGN_NAME in the CONFIG block first"
[[ "$CAMPAIGN_NAME" =~ ^[A-Za-z][A-Za-z0-9_.-]*$ ]] \
  || die "CAMPAIGN_NAME must start with a letter and use only letters, digits, _ . -"
read -r -a ALL_MODES <<<"$MODES"
read -r -a ALL_RUNGS <<<"$LADDER"
((${#ALL_MODES[@]})) || die "MODES is empty"
((${#ALL_RUNGS[@]})) || die "LADDER is empty"
for m in "${ALL_MODES[@]}"; do
  in_list "$m" naive equal_area equal_rp || die "unknown mode '$m' (use naive, equal_area, equal_rp)"
done
for n in "${ALL_RUNGS[@]}"; do is_uint "$n" && (( n >= 1 )) || die "bad mesh size '$n' in LADDER"; done
for v in L_MAX N_SHARDS N_THERM N_TRAJ N_SKIP N_WOLFF N_METROPOLIS JACK_BLOCK_SIZE LONG_FROM EQUAL_AREA_ITERS; do
  is_uint "${!v}" || die "$v must be a non-negative integer (is '${!v}')"
done
(( N_SHARDS >= 2 )) || die "N_SHARDS must be >= 2 (the analysis needs several independent runs)"
(( N_SKIP >= 1 && JACK_BLOCK_SIZE >= 1 && N_TRAJ >= 1 )) || die "N_SKIP, JACK_BLOCK_SIZE, N_TRAJ must be >= 1"
for h in H_RT_SHORT H_RT_LONG H_RT_PREWARM_SHORT H_RT_PREWARM_LONG; do
  [[ "${!h}" =~ ^[0-9]+:[0-5][0-9]:[0-5][0-9]$ ]] || die "$h must look like HH:MM:SS (is '${!h}')"
done
[[ -z "$PE_LONG" ]] || is_uint "$PE_LONG" || die "PE_LONG must be a number or empty"

# The driver measures on sweeps n_therm <= n < n_therm+n_traj with
# n % n_skip == 0, so the count is exactly N_TRAJ/N_SKIP only if both
# divide evenly. It also writes a SHORTER final block when the count isn't
# a multiple of JACK_BLOCK_SIZE, and the jackknife bias correction assumes
# equal-size blocks -- so these are errors, not warnings.
(( N_THERM % N_SKIP == 0 )) || die "N_THERM ($N_THERM) must be a multiple of N_SKIP ($N_SKIP)"
(( N_TRAJ  % N_SKIP == 0 )) || die "N_TRAJ ($N_TRAJ) must be a multiple of N_SKIP ($N_SKIP)"
N_MEAS=$(( N_TRAJ / N_SKIP ))
(( N_MEAS % JACK_BLOCK_SIZE == 0 )) \
  || die "measurements per run (N_TRAJ/N_SKIP = $N_MEAS) must be a multiple of JACK_BLOCK_SIZE ($JACK_BLOCK_SIZE); otherwise each run ends with a shorter block, which the bias correction does not handle"
BLOCKS_PER_SHARD=$(( N_MEAS / JACK_BLOCK_SIZE ))
POOLED_BLOCKS=$(( BLOCKS_PER_SHARD * N_SHARDS ))
GATE=$(( 10 * (2 * L_MAX + 1) ))
(( POOLED_BLOCKS >= GATE )) \
  || warn "only $POOLED_BLOCKS jackknife blocks per mesh size; PLAN.md's statistics gate asks for >= $GATE at L_MAX=$L_MAX"
(( BLOCKS_PER_SHARD <= 500 )) \
  || warn "$BLOCKS_PER_SHARD blocks per run is a lot (files get large, analysis slow); consider a larger JACK_BLOCK_SIZE"

# ----------------------------------------------------------------------
# what THIS submission covers (runtime switches)
# ----------------------------------------------------------------------
if [[ -n "${ONLY_MODES:-}" ]]; then
  read -r -a SUB_MODES <<<"$ONLY_MODES"
  for m in "${SUB_MODES[@]}"; do in_list "$m" "${ALL_MODES[@]}" || die "ONLY_MODES: '$m' is not in MODES ($MODES)"; done
else
  SUB_MODES=("${ALL_MODES[@]}")
fi
if [[ -n "${ONLY_RUNGS:-}" ]]; then
  read -r -a SUB_RUNGS <<<"$ONLY_RUNGS"
  for n in "${SUB_RUNGS[@]}"; do in_list "$n" "${ALL_RUNGS[@]}" || die "ONLY_RUNGS: '$n' is not in LADDER ($LADDER)"; done
else
  SUB_RUNGS=("${ALL_RUNGS[@]}")
fi
SHORT=(); LONG=()
for n in "${SUB_RUNGS[@]}"; do if (( n < LONG_FROM )); then SHORT+=("$n"); else LONG+=("$n"); fi; done
csv() { local IFS=:; echo "$*"; }
SHORT_CSV=$(csv "${SHORT[@]+"${SHORT[@]}"}")
LONG_CSV=$(csv "${LONG[@]+"${LONG[@]}"}")

# ----------------------------------------------------------------------
# campaign directory
# ----------------------------------------------------------------------
DATE_RE='[0-9]{4}-[0-9]{2}-[0-9]{2}'
newest_campaign_dir() {
  # <name>_YYYY-MM-DD exactly: a looser glob would also match the sibling
  # <run>_<mode>_logs directories, which are usually the most recently written.
  find "$ROOT/campaign_runs" -mindepth 1 -maxdepth 1 -type d -regextype posix-extended \
       -regex ".*/${CAMPAIGN_NAME}_${DATE_RE}" -printf '%T@ %p\n' 2>/dev/null \
    | sort -rn | head -1 | cut -d' ' -f2-
}
if [[ -n "${OUT_ROOT_BASE:-}" ]]; then
  OUT_ROOT_BASE="${OUT_ROOT_BASE%/}"
  [[ "$OUT_ROOT_BASE" = /* ]] || OUT_ROOT_BASE="$ROOT/$OUT_ROOT_BASE"
  if [[ "$RESUME" == 1 ]]; then [[ -d "$OUT_ROOT_BASE" ]] || die "OUT_ROOT_BASE does not exist: $OUT_ROOT_BASE"; fi
elif [[ "$RESUME" == 1 ]]; then
  OUT_ROOT_BASE=$(newest_campaign_dir)
  [[ -n "$OUT_ROOT_BASE" ]] || die "RESUME/SKIP_PREWARM: no existing campaign_runs/${CAMPAIGN_NAME}_<date> directory to add to"
else
  OUT_ROOT_BASE="$ROOT/campaign_runs/${CAMPAIGN_NAME}_$(date +%F)"
  # Submitting a whole campaign twice into one directory would silently
  # double its data. Adding to an existing campaign must be deliberate.
  [[ ! -e "$OUT_ROOT_BASE" ]] \
    || die "$OUT_ROOT_BASE already exists. To add to it use RESUME=1 (with ONLY_MODES/ONLY_RUNGS for a partial rerun); for a new campaign change CAMPAIGN_NAME."
fi
MESH_CACHE_DIR="$OUT_ROOT_BASE/mesh_cache"
JOBS_FILE="$OUT_ROOT_BASE/jobs.txt"
STEP_FMT=$(printf '%.3f' "$EQUAL_AREA_STEP")
cache_complete() {   # mode n: is that mode's cached mesh for size n byte-complete?
  # WritePositions: int32 header + n_sites * 3 doubles = 4 + 24*(10n^2+2) bytes for q=5
  local f="$MESH_CACHE_DIR/q5k${2}$(mode_suffix "$1")_step${STEP_FMT}.dat"
  [[ "$(stat -c%s "$f" 2>/dev/null || echo 0)" == "$(( 240 * $2 * $2 + 52 ))" ]]
}

# ----------------------------------------------------------------------
# seeds: every task's seed = its array's base + its 0-based task index
# ----------------------------------------------------------------------
# Ranges already used, from every campaign's jobs.txt ("# ... seeds [a,b)").
USED_RANGES=$(sed -nE 's/^# .*seeds \[([0-9]+),([0-9]+)\).*/\1 \2/p' \
                "$ROOT"/campaign_runs/*/jobs.txt 2>/dev/null || true)
N_ARMS_TASKS=0
for m in "${SUB_MODES[@]}"; do N_ARMS_TASKS=$(( N_ARMS_TASKS + (${#SHORT[@]} + ${#LONG[@]}) * N_SHARDS )); done
if [[ "$SEED_START" == auto ]]; then
  SEED_START=$LEGACY_SEED_FLOOR
  while read -r a b; do [[ -n "$b" ]] && (( b > SEED_START )) && SEED_START=$b; done <<<"$USED_RANGES"
else
  is_uint "$SEED_START" || die "SEED_START must be 'auto' or a number"
  (( SEED_START >= LEGACY_SEED_FLOOR )) \
    || die "SEED_START $SEED_START is below $LEGACY_SEED_FLOOR, a range used by earlier campaigns (journal.md)"
fi
SEED_END=$(( SEED_START + N_ARMS_TASKS ))
(( SEED_END < 2**31 )) || die "seed range overflows 2^31"
while read -r a b; do
  [[ -n "$b" ]] || continue
  (( SEED_END <= a || SEED_START >= b )) || die "seeds [$SEED_START,$SEED_END) overlap an earlier submission's [$a,$b)"
done <<<"$USED_RANGES"

# ----------------------------------------------------------------------
# cost estimates (printed; used only for warnings)
# ----------------------------------------------------------------------
# Calibrated on SCC: the n=512 push (4 Metropolis + 5 Wolff per sweep,
# L_MAX=8) predicted ~24 h/task and ran 24-30 h. Per site: ~0.30 us per
# sweep (scaled by the number of updates) + ~0.31 us per measurement
# (scaled by the number of harmonics). Rough: expect +-30%.
n_sites() { echo $(( 10 * $1 * $1 + 2 )); }
est_hours() {
  fcalc "$(n_sites "$1") * ( ($N_THERM + $N_TRAJ) * 0.30e-6 * ($N_WOLFF + $N_METROPOLIS) / 9 + $N_MEAS * 0.31e-6 * ($L_MAX + 1)^2 / 81 ) / 3600"
}
est_mem_gb() { fcalc "$(n_sites "$1") * 1.96e3 / 1e9"; }       # measured 1.96 kB/site
est_prewarm_h() {   # equal_area only; capped-iteration regime, measured 2026-10-04
  fcalc "(($1 < 64) ? 0.04 : 600 * ($1 / 128.0)^2 / 3600) * $EQUAL_AREA_ITERS / 20000"
}
N_LM=$(( (L_MAX + 1) * (L_MAX + 1) ))
N_OFF=0; for ((l = 1; l <= L_MAX; l++)); do N_OFF=$(( N_OFF + l * (2 * l + 1) )); done
SHARD_MB=$(fcalc "($BLOCKS_PER_SHARD + 3) * (6 + $N_LM + 2 * $N_OFF) * 23.5 / 1e6")

print_plan() {
  echo "Campaign  : $CAMPAIGN_NAME"
  echo "Directory : $OUT_ROOT_BASE$([[ "$RESUME" == 1 ]] && echo '   (adding to existing)')"
  echo "This submission: modes [${SUB_MODES[*]}]  sizes [${SUB_RUNGS[*]}]  x $N_SHARDS runs each"
  echo "Per run   : $N_MEAS measurements in $BLOCKS_PER_SHARD blocks;  per mesh size: $(( N_MEAS * N_SHARDS )) measurements, $POOLED_BLOCKS blocks"
  echo "Seeds     : [$SEED_START, $SEED_END)"
  echo
  printf '  %6s %10s %12s %10s %8s  %s\n' size sites "hours/run" "memory" arm "time limit"
  local cpu_h=0 slot_h=0 warned=0 n h lim arm pe
  for n in "${SUB_RUNGS[@]}"; do
    h=$(est_hours "$n")
    if (( n < LONG_FROM )); then arm=short; lim=$H_RT_SHORT; pe=1; else arm=long; lim=$H_RT_LONG; pe=${PE_LONG:-1}; fi
    printf '  %6s %10s %12.3g %8.2g GB %8s  %s' "$n" "$(n_sites "$n")" "$h" "$(est_mem_gb "$n")" "$arm" "$lim"
    if awk "BEGIN{exit !($h * 1.3 > $(hms_to_h "$lim"))}"; then printf '   <-- TOO SHORT?'; warned=1; fi
    echo
    cpu_h=$(fcalc "$cpu_h + $h * $N_SHARDS * ${#SUB_MODES[@]}")
    slot_h=$(fcalc "$slot_h + $h * $N_SHARDS * ${#SUB_MODES[@]} * $pe")
  done
  echo
  echo "  total compute : ~$(printf '%.0f' "$cpu_h") CPU-hours (~$(printf '%.0f' "$slot_h") slot-hours charged, counting PE_LONG slots)"
  echo "  output on disk: ~$(printf '%.2g' "$(fcalc "$SHARD_MB * $N_SHARDS * ${#SUB_RUNGS[@]} * ${#SUB_MODES[@]} / 1000")") GB ($(printf '%.2g' "$SHARD_MB") MB per run file)"
  local m
  for m in "${SUB_MODES[@]}"; do
    [[ "$m" == naive || "$SKIP_PREWARM" == 1 ]] && continue
    if [[ "$m" == equal_area ]]; then
      local top=0; for n in "${SUB_RUNGS[@]}"; do (( n > top )) && top=$n; done
      echo "  equal_area mesh smoothing: ~$(printf '%.2g' "$(est_prewarm_h "$top")") h for the largest size (limits: short $H_RT_PREWARM_SHORT, long $H_RT_PREWARM_LONG)"
    else
      echo "  equal_rp mesh smoothing: run time not yet measured at large sizes -- check the first prewarm logs"
    fi
  done
  (( warned == 0 )) || warn "an estimated run time x1.3 exceeds its time limit; raise H_RT_SHORT/H_RT_LONG or split the ladder (LONG_FROM)"
  local arr_max=$(( (${#SHORT[@]} > ${#LONG[@]} ? ${#SHORT[@]} : ${#LONG[@]}) * N_SHARDS ))
  (( arr_max <= 75000 )) \
    || warn "an array of $arr_max tasks exceeds SGE's default max_aj_tasks (75000); check 'qconf -sconf | grep max_aj'"
  echo
}

# ----------------------------------------------------------------------
# preflight
# ----------------------------------------------------------------------
test -x "$ROOT/bin/lean_harmonic_stats" || die "bin/lean_harmonic_stats missing: run cluster/build.sh"
test -x "$ROOT/bin/ising_s2_crit"       || die "bin/ising_s2_crit missing: run cluster/build.sh"
[[ "$DRY_RUN" == 1 ]] || command -v qsub >/dev/null || die "qsub not found: run this on an SCC login node"

# Adding to an existing campaign: its manifest.json records the settings
# that produced the data already there. Data made with different physics or
# per-run statistics must not land in the same directory, so refuse on any
# mismatch (a different N_SHARDS only changes how many runs exist, so that
# is allowed, with a warning).
manifest_get() { sed -nE "s/.*\"$1\": *\"?([^\",}]*)\"?.*/\1/p" "$OUT_ROOT_BASE/manifest.json" | head -1; }
if [[ -f "$OUT_ROOT_BASE/manifest.json" ]]; then
  mismatch=()
  for kv in l_max:L_MAX coupling_rule:COUPLING_RULE equal_area_iters:EQUAL_AREA_ITERS \
            equal_area_step:EQUAL_AREA_STEP n_therm:N_THERM n_traj:N_TRAJ n_skip:N_SKIP \
            n_wolff:N_WOLFF n_metropolis:N_METROPOLIS jack_block_size:JACK_BLOCK_SIZE; do
    key=${kv%%:*}; var=${kv#*:}; old_v=$(manifest_get "$key")
    [[ -z "$old_v" ]] && continue                      # older manifests lack some keys
    if [[ "$old_v" =~ ^[0-9.]+$ && "${!var}" =~ ^[0-9.]+$ ]]; then
      awk "BEGIN{exit !($old_v == ${!var})}" || mismatch+=("$var: campaign has $old_v, CONFIG says ${!var}")
    else
      [[ "$old_v" == "${!var}" ]] || mismatch+=("$var: campaign has $old_v, CONFIG says ${!var}")
    fi
  done
  if ((${#mismatch[@]})); then
    printf '  %s\n' "${mismatch[@]}" >&2
    die "CONFIG no longer matches the campaign in $OUT_ROOT_BASE (above). Restore those values, or start a new campaign."
  fi
  old_shards=$(manifest_get n_shards)
  [[ -z "$old_shards" || "$old_shards" == "$N_SHARDS" ]] \
    || warn "campaign was created with N_SHARDS=$old_shards, CONFIG now says $N_SHARDS"
fi

if [[ "$SKIP_PREWARM" == 1 ]]; then
  missing=()
  for m in "${SUB_MODES[@]}"; do
    [[ "$m" == naive ]] && continue
    for n in "${SUB_RUNGS[@]}"; do cache_complete "$m" "$n" || missing+=("$m:$n"); done
  done
  ((${#missing[@]} == 0)) || die "SKIP_PREWARM: cached mesh missing or incomplete for (mode:size) ${missing[*]} in $MESH_CACHE_DIR"
fi

if [[ "$DRY_RUN" == 1 ]]; then echo "===== DRY RUN: nothing will be submitted or written ====="; fi
print_plan

# ----------------------------------------------------------------------
# submission machinery
# ----------------------------------------------------------------------
SUBMITTED=()
FAKE_ID=9000000
ERR_REPORTED=0
on_error() {
  # set -E makes this fire inside functions and $(...) too; report once,
  # from the top-level shell, where SUBMITTED is authoritative.
  (( BASH_SUBSHELL == 0 && ERR_REPORTED == 0 )) || return 0
  ERR_REPORTED=1
  echo >&2; echo "ERROR: submission failed partway." >&2
  if ((${#SUBMITTED[@]})); then
    echo "       Already submitted (qdel these before retrying): ${SUBMITTED[*]}" >&2
  else
    echo "       No job ids were recorded. (If the error above is an unparseable" >&2
    echo "       qsub output, that one job may exist anyway: qstat -u \$USER.)" >&2
  fi
}
set -E
trap on_error ERR

# Sets JOB_ID. Deliberately not used as $(qsub_id ...): a command
# substitution is a subshell, so state set inside it (the dry-run id
# counter) would be lost.
qsub_id() {   # runs qsub -terse; JOB_ID = numeric job id ("1234" from "1234.1-16:1")
  if [[ "$DRY_RUN" == 1 ]]; then
    FAKE_ID=$(( FAKE_ID + 1 )); JOB_ID=$FAKE_ID; echo "    qsub $*"; return 0
  fi
  local out
  out=$(qsub -terse "$@")
  JOB_ID="${out%%.*}"
  if [[ ! "$JOB_ID" =~ ^[0-9]+$ ]]; then
    echo "ERROR: could not parse a job id from qsub output: '$out'" >&2
    echo "       qsub may still have created that job -- check: qstat -u \$USER" >&2
    return 1
  fi
}
record() {    # name id
  SUBMITTED+=("$2")
  [[ "$DRY_RUN" == 1 ]] || printf '%-40s %s\n' "$1" "$2" >> "$JOBS_FILE"
}

submit_prewarm() {   # mode arm csv h_rt pe -> sets JOB_ID
  local mode=$1 arm=$2 csv=$3 h_rt=$4 pe=$5 n; IFS=':' read -r -a arr <<<"$csv"; n=${#arr[@]}
  local extra=(); [[ -n "$pe" && "$pe" != 1 ]] && extra=(-pe omp "$pe")
  qsub_id -P "$SGE_PROJECT" -N "s2_${CAMPAIGN_NAME}_prewarm_$(mode_dir "$mode")_$arm" -j y \
    -o "${OUT_ROOT_BASE}_prewarm_logs/" -t "1-$n" -l h_rt="$h_rt" "${extra[@]+"${extra[@]}"}" \
    -v ROOT="$ROOT",LADDER_CSV="$csv",L_MAX="$L_MAX",EQUAL_AREA_ITERS="$EQUAL_AREA_ITERS",EQUAL_AREA_STEP="$EQUAL_AREA_STEP",MESH_CACHE_DIR="$MESH_CACHE_DIR",MESH_MODE="$mode" \
    "$ROOT/cluster/sge/prewarm_mesh_cache_task.sh"
}

submit_production() {   # mode arm csv h_rt pe seed_base hold
  local mode=$1 arm=$2 csv=$3 h_rt=$4 pe=$5 seed=$6 hold=$7 dir; dir=$(mode_dir "$mode")
  local n; IFS=':' read -r -a arr <<<"$csv"; n=$(( ${#arr[@]} * N_SHARDS ))
  local extra=()
  [[ -n "$pe" && "$pe" != 1 ]] && extra+=(-pe omp "$pe")
  [[ -n "$hold" ]] && extra+=(-hold_jid "$hold")
  local vars="ROOT=$ROOT,LADDER_CSV=$csv,N_SHARDS=$N_SHARDS,OUT_ROOT=$OUT_ROOT_BASE/$dir"
  vars+=",L_MAX=$L_MAX,COUPLING_RULE=$COUPLING_RULE,N_THERM=$N_THERM,N_TRAJ=$N_TRAJ"
  vars+=",N_SKIP=$N_SKIP,N_WOLFF=$N_WOLFF,N_METROPOLIS=$N_METROPOLIS"
  vars+=",JACK_BLOCK_SIZE=$JACK_BLOCK_SIZE,SEED_BASE=$seed,MESH_MODE=$mode"
  if [[ "$mode" != naive ]]; then
    # REQUIRE_MESH_CACHE: -hold_jid releases this array when the prewarm
    # ENDS, even if it failed; this makes each task check its cached mesh
    # and exit in milliseconds rather than re-smooth it (hours) itself.
    vars+=",EQUAL_AREA_ITERS=$EQUAL_AREA_ITERS,EQUAL_AREA_STEP=$EQUAL_AREA_STEP"
    vars+=",MESH_CACHE_DIR=$MESH_CACHE_DIR,REQUIRE_MESH_CACHE=1"
  fi
  local name="s2_${CAMPAIGN_NAME}_${dir}_$arm" id
  qsub_id -P "$SGE_PROJECT" -N "$name" -j y -o "${OUT_ROOT_BASE}_${dir}_logs/" \
       -t "1-$n" -l h_rt="$h_rt" "${extra[@]+"${extra[@]}"}" -v "$vars" \
       "$ROOT/cluster/sge/lean_harmonic_stats_task.sh"
  id=$JOB_ID
  record "$name" "$id"
  printf '  %-40s job %-9s %5d tasks  seeds [%d,%d)%s\n' "$name" "$id" "$n" "$seed" $(( seed + n )) \
    "${hold:+  held until job $hold ends}"
}

# ----------------------------------------------------------------------
# write the record, then submit
# ----------------------------------------------------------------------
if [[ "$DRY_RUN" != 1 ]]; then
  mkdir -p "$OUT_ROOT_BASE" "$MESH_CACHE_DIR" "${OUT_ROOT_BASE}_prewarm_logs"
  for m in "${SUB_MODES[@]}"; do mkdir -p "$OUT_ROOT_BASE/$(mode_dir "$m")" "${OUT_ROOT_BASE}_$(mode_dir "$m")_logs"; done
  if [[ ! -f "$OUT_ROOT_BASE/manifest.json" ]]; then   # the first submission defines the campaign
    cat > "$OUT_ROOT_BASE/manifest.json" <<EOF
{
  "campaign": "$CAMPAIGN_NAME",
  "created": "$(date '+%F %T')",
  "submit_script": "${BASH_SOURCE[0]#$ROOT/}",
  "template_version": $TEMPLATE_VERSION,
  "git_commit": "$(git -C "$ROOT" rev-parse HEAD 2>/dev/null || echo unknown)$(git -C "$ROOT" diff --quiet HEAD 2>/dev/null || echo ' (uncommitted changes)')",
  "simulator_sha256": "$(sha256sum "$ROOT/bin/lean_harmonic_stats" | cut -d' ' -f1)",
  "modes": "$MODES",
  "ladder": [$(IFS=,; echo "${ALL_RUNGS[*]}")],
  "long_from": $LONG_FROM,
  "l_max": $L_MAX, "coupling_rule": "$COUPLING_RULE",
  "equal_area_iters": $EQUAL_AREA_ITERS, "equal_area_step": $EQUAL_AREA_STEP,
  "n_shards": $N_SHARDS, "n_therm": $N_THERM, "n_traj": $N_TRAJ, "n_skip": $N_SKIP,
  "n_wolff": $N_WOLFF, "n_metropolis": $N_METROPOLIS, "jack_block_size": $JACK_BLOCK_SIZE,
  "h_rt_short": "$H_RT_SHORT", "h_rt_long": "$H_RT_LONG", "pe_long": "${PE_LONG}",
  "seed_start": $SEED_START
}
EOF
  fi
  printf '# %s  modes=[%s] sizes=[%s] runs=%s  seeds [%s,%s)\n' "$(date '+%F %T')" \
    "${SUB_MODES[*]}" "${SUB_RUNGS[*]}" "$N_SHARDS" "$SEED_START" "$SEED_END" >> "$JOBS_FILE"
fi

SEED=$SEED_START
for m in "${SUB_MODES[@]}"; do
  HOLD_S=""; HOLD_L=""
  if [[ "$m" != naive ]]; then
    if [[ "$SKIP_PREWARM" != 1 ]]; then   # (SKIP_PREWARM caches were verified up front)
      if [[ -n "$SHORT_CSV" ]]; then
        submit_prewarm "$m" short "$SHORT_CSV" "$H_RT_PREWARM_SHORT" ""; HOLD_S=$JOB_ID
        record "s2_${CAMPAIGN_NAME}_prewarm_$(mode_dir "$m")_short" "$HOLD_S"
        printf '  %-40s job %-9s\n' "s2_${CAMPAIGN_NAME}_prewarm_$(mode_dir "$m")_short" "$HOLD_S"
      fi
      if [[ -n "$LONG_CSV" ]]; then
        submit_prewarm "$m" long "$LONG_CSV" "$H_RT_PREWARM_LONG" "$PE_LONG"; HOLD_L=$JOB_ID
        record "s2_${CAMPAIGN_NAME}_prewarm_$(mode_dir "$m")_long" "$HOLD_L"
        printf '  %-40s job %-9s\n' "s2_${CAMPAIGN_NAME}_prewarm_$(mode_dir "$m")_long" "$HOLD_L"
      fi
    fi
  fi
  if [[ -n "$SHORT_CSV" ]]; then
    submit_production "$m" short "$SHORT_CSV" "$H_RT_SHORT" "" "$SEED" "$HOLD_S"
    SEED=$(( SEED + ${#SHORT[@]} * N_SHARDS ))
  fi
  if [[ -n "$LONG_CSV" ]]; then
    submit_production "$m" long "$LONG_CSV" "$H_RT_LONG" "$PE_LONG" "$SEED" "$HOLD_L"
    SEED=$(( SEED + ${#LONG[@]} * N_SHARDS ))
  fi
done
trap - ERR

# ----------------------------------------------------------------------
# what next
# ----------------------------------------------------------------------
R="${OUT_ROOT_BASE#$ROOT/}"
if [[ "$DRY_RUN" == 1 ]]; then
  echo; echo "===== DRY RUN complete: nothing was submitted. Run without DRY_RUN=1 to submit. ====="
  exit 0
fi
cat <<EOF

All jobs are with the scheduler; you can log out now.
Job ids: $R/jobs.txt

Monitor:   bash cluster/sge/job_progress.sh $R
           qstat -u \$USER -g d
Cancel:    qdel \$(awk '!/^#/{print \$2}' $R/jobs.txt)

When finished:
EOF
if in_list naive "${ALL_MODES[@]}" && in_list equal_area "${ALL_MODES[@]}"; then
  echo "  .venv_plot/bin/python scripts/plot_mesh_compare_full.py $R/naive $R/eqarea --l_max $L_MAX --bias_corrected -o $R/plots"
fi
if in_list naive "${ALL_MODES[@]}" && in_list equal_area "${ALL_MODES[@]}" && in_list equal_rp "${ALL_MODES[@]}"; then
  echo "  .venv_plot/bin/python scripts/compare_three_mesh_kappa2r.py --base $R --l_max $L_MAX"
fi
for m in "${ALL_MODES[@]}"; do
  echo "  .venv_plot/bin/python scripts/symmetry_check_lean_kappa2.py $R/$(mode_dir "$m") --l_max $L_MAX"
done
