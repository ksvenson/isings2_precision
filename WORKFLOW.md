# Workflow: how to use this repository

A practical, step-by-step guide. You do not need to understand the physics
to follow it. For *why* things are done this way, see `PLAN.md` (the
science plan), `CLAUDE.md` (a technical map of the code), and the tail of
`journal.md` (the running lab notebook).

Commands below assume you are on the BU SCC cluster, in the repository's
root directory, unless a step says otherwise.

---

## The big picture

There are three kinds of work, done at different frequencies:

```
 ┌─────────────────────────────────────────────────────────────────────┐
 │  A. SETUP                        once per machine / fresh checkout  │
 │     get the code → build the programs → make the Python environment │
 └───────────────────────────────┬─────────────────────────────────────┘
                                 │
                                 ▼
 ┌─────────────────────────────────────────────────────────────────────┐
 │  B. RUN A CAMPAIGN               once per experiment ("push")       │
 │     copy a submit script → set its knobs → run it (takes ~1 second) │
 │     → log out → the cluster works for hours to days                 │
 └───────────────────────────────┬─────────────────────────────────────┘
                                 │   data lands in campaign_runs/<name>/
                                 ▼
 ┌─────────────────────────────────────────────────────────────────────┐
 │  C. ANALYZE & PLOT               as often as you like               │
 │     cheap, read-only, re-runnable; never touches the simulation     │
 └─────────────────────────────────────────────────────────────────────┘
```

The expensive part (B) runs once. Everything in C can be re-run freely:
re-analyzing old data with a new or fixed script is cheap and often
worthwhile.

---

## A. Setup (once per machine)

### A1. Get the code

```bash
cd /projectnb/qfe/<your-username>          # or wherever you keep projects
git clone https://github.com/ksvenson/isings2_precision.git
cd isings2_precision
```

### A2. Build the programs

```bash
cluster/build.sh
```

This compiles the six simulation programs into `bin/`. It takes a minute
or two. It should end with `built 6 target(s)`. If any target says
`FAILED`, its error log is at `bin/.<target>.buildlog`.

> **Rebuild after editing anything in `src/` or `include/`.** Nothing
> rebuilds automatically, and an old binary will run silently.

### A3. Make the Python environment (for analysis and plots)

```bash
python3 -m venv .venv_plot
.venv_plot/bin/pip install numpy scipy matplotlib sympy
```

If `python3 --version` reports something older than 3.8, load a newer one
first (`module avail python3` lists what SCC offers).

### A4. Check it worked

```bash
ls bin/                                   # should list 6 programs
.venv_plot/bin/python -c "import numpy, scipy, matplotlib; print('ok')"
```

---

## B. Run a campaign

A **campaign** (also called a **push**) is one batch of simulations: a set
of mesh sizes, each simulated many times independently, for one or more
mesh types. Each campaign has its own **submit script** in
`cluster/sge/submit_*.sh`.

### B1. Choose a template and copy it

**Use `cluster/sge/submit_lean_ladder_512_histats.sh` as the template.**
It is the newest one and the only one that submits everything at once and
exits. Older submit scripts wait for hours inside your login session (see
"Older scripts" below).

Always **copy** rather than edit an existing script. Each script is the
record of exactly how its campaign's data was produced.

```bash
cp cluster/sge/submit_lean_ladder_512_histats.sh cluster/sge/submit_<my_name>.sh
```

### B2. Set the knobs

Open your copy and change only what your experiment needs. The settings
fall into three groups:

| Group | Settings | Change them when... |
|---|---|---|
| **Physics** (what is simulated) | `L_MAX`, `COUPLING_RULE`, `EQUAL_AREA_ITERS`, `EQUAL_AREA_STEP`, the ladder (`LADDER_SHORT` / `LADDER_LONG`) | ...you want to study a different system. Changing these makes results incomparable with earlier campaigns. |
| **Statistics** (how precise) | **`N_SHARDS`**, `N_TRAJ`, `N_SKIP`, `N_WOLFF`, `N_METROPOLIS`, `JACK_BLOCK_SIZE`, `N_THERM` | ...you want smaller error bars. **Change `N_SHARDS` and leave the rest alone** (see below). |
| **Infrastructure** (how it runs) | `H_RT_*` (time limits), `PE_LONG` (memory slots), seed bases, directory names, `MODES` (which mesh types to submit; default both) | ...jobs hit time or memory limits, or seeds would overlap another campaign. |

**Why `N_SHARDS` is the setting for precision.** Error bars shrink as
1/√(total measurements), and total measurements per mesh size =
`N_SHARDS × N_TRAJ / N_SKIP`. Raising `N_SHARDS` adds more independent
runs *without making any single job longer*. Raising `N_TRAJ` gives the same
statistics but makes every job longer, so more of them hit the time limit.
The other statistics settings were measured to be near-optimal already
(`journal.md`, 2026-12-04). Halving the error bars costs 4× the shards.

**Bigger meshes need more time and memory.** Run time per job grows with
the number of sites, `10·n² + 2` for mesh size `n` (memory too, at
~2 kB per site). For guidance, one job at `n = 512` takes roughly a day.

**Seeds must not overlap other campaigns.** The template computes its
seed ranges from `N_SHARDS` and stops with an error if they would overlap
an earlier campaign. If you copy it for a new campaign, move
`SEED_NAIVE_SHORT` past the last campaign's range.

### B3. Submit

```bash
bash cluster/sge/submit_<my_name>.sh
```

This takes about a second. It:

1. writes `campaign_runs/<name>_<date>/manifest.json`, a record of every
   setting used;
2. submits all the jobs to the cluster's scheduler (SGE);
3. appends their job IDs to `campaign_runs/<name>_<date>/jobs.txt`
   (a later resubmission into the same directory adds to it, never
   overwrites it);
4. prints how to monitor and how to cancel.

**You can log out as soon as it returns.** The jobs belong to the
scheduler, not to your login session.

Use `bash script.sh`, not `./script.sh`; the scripts are not marked
executable. Never use `sh script.sh`, which runs a different shell that
these scripts don't support.

**What happens inside the cluster** (you don't need to do anything):

```
  prewarm_short ──holds──▶ equal_area production, small meshes
  prewarm_long  ──holds──▶ equal_area production, large meshes
  naive production (small and large meshes)      starts immediately
```

"Prewarm" precomputes the smoothed (equal_area) mesh once per mesh size,
so that the many production jobs can load it instead of each spending
hours recomputing it. The equal_area production jobs wait for it
automatically.

### B4. Monitor

```bash
bash cluster/sge/job_progress.sh campaign_runs/<name>_<date> <N_SHARDS>
```

This shows how many jobs are queued or running, which prewarmed meshes
exist, how many result files have landed per mesh size, and whether any
result file is damaged. For more detail:

```bash
qstat -u $USER -g d      # every one of your tasks and its state
qstat -j <job_id>        # why a particular job is still waiting
```

Job states: `qw` waiting in queue · `r` running · `hqw` held, waiting on
another job (normal for equal_area production during prewarm) · `Eqw`
error, needs attention.

### B5. Know when it's done

It's finished when `qstat -u $USER` shows nothing from this campaign and
`job_progress.sh` shows the expected number of shards for every mesh size
in both `naive/` and `eqarea/`. To confirm that jobs exited cleanly:

```bash
qacct -j <job_id> | grep -c 'exit_status  0'    # job ids are in jobs.txt
```

### B6. If something goes wrong

| Symptom | Meaning | What to do |
|---|---|---|
| Submit script prints `submission failed partway` | Some jobs were submitted before an error | It lists their IDs: `qdel` them, fix the cause, resubmit |
| A task log says `mesh cache ... missing or incomplete` | That mesh size's prewarm failed, so its equal_area jobs stopped immediately (on purpose, to save hours) | Look at the prewarm log in `campaign_runs/<name>_<date>/`, then rerun just that mesh size (next row) |
| One mesh size's prewarm failed and you've fixed the cause | Redo just that size's equal_area work, in the same directory | `MODES=equal_area LADDER_SHORT="" LADDER_LONG=512 OUT_ROOT_BASE=campaign_runs/<name>_<date> bash cluster/sge/submit_<my_name>.sh` (put the size in whichever of `LADDER_SHORT`/`LADDER_LONG` it belongs to). `MODES=equal_area` leaves the naive results alone; new seeds are chosen automatically so they don't repeat the first submission's |
| Prewarmed meshes already exist; only production needs submitting | — | `SKIP_PREWARM=1 bash cluster/sge/submit_<my_name>.sh` |
| `job_progress.sh` reports a `RAGGED` file | A job was killed mid-write (usually the time limit) | Analysis drops the damaged last block automatically. If many jobs hit the limit, raise `H_RT_LONG` next time |
| Jobs sit in `qw` for a long time | The cluster is busy, or the request is large | `qstat -j <id>` explains. Shorter time limits and fewer memory slots queue faster |
| You want to cancel the whole campaign | — | `qdel $(awk '!/^#/{print $2}' campaign_runs/<name>_<date>/jobs.txt)` (cancels every submission into that directory) |

### Older scripts

Submit scripts other than `submit_lean_ladder_512_histats.sh` wait inside
your session (`qsub -sync y`) for hours while meshes are prewarmed. If you
must run one, start it in a way that survives logging out:

```bash
nohup bash cluster/sge/submit_<old>.sh > submit.log 2>&1 &
disown
```

Better: copy the template above instead.

---

## C. Analyze and plot

Everything here only reads data, so it is safe to re-run.

### C1. The main figure: symmetry-breaking vs mesh size

```bash
R=campaign_runs/<name>_<date>
.venv_plot/bin/python scripts/plot_mesh_compare_full.py \
    $R/naive $R/eqarea --l_max 8 --bias_corrected -o $R/plots
```

This writes into `$R/plots/`:

| File | Shows |
|---|---|
| `mesh_compare_kappa2_r_vs_invL.png` | The main symmetry diagnostic κ₂,ᵣ vs 1/(mesh size), naive vs equal_area, one panel per harmonic level `l = 3…8` |
| `mesh_compare_kappa2_r_bc_vs_invL.png` | The same, **bias-corrected**. Use this one to judge whether κ₂,ᵣ is zero. The uncorrected version is pushed upward by a statistical bias of about (2l+2)/N (`journal.md`, 2026-12-04) |
| `mesh_compare_R_l_…`, `…kappa3_r…`, `…kappa4_r…` | Related diagnostics |
| `mesh_compare_scalar_vs_invL.png` | Δσ (should approach 1/8) and the Binder cumulant |
| `mesh_compare_ratio_all_metrics_vs_invL.png` | naive ÷ equal_area for each diagnostic |

**Reading the main figure:** each panel's x-axis is 1/(mesh size), so the
continuum limit is the left edge. Exact spherical symmetry means κ₂,ᵣ = 0.
The question is whether the curves head to zero toward the left.

### C2. The numbers behind the figure

```bash
.venv_plot/bin/python scripts/symmetry_check_lean_kappa2.py $R/naive  --l_max 8
.venv_plot/bin/python scripts/symmetry_check_lean_kappa2.py $R/eqarea --l_max 8
```

### C3. Combining campaigns for more statistics

Campaigns whose submit scripts use **identical physics and statistics
settings** (everything except `N_SHARDS`, seeds and infrastructure) can be
combined. Link one campaign's result files into the other's directories,
then analyze as usual:

```bash
OLD=campaign_runs/<old_campaign>   NEW=campaign_runs/<new_campaign>
for m in naive eqarea; do
  for f in $OLD/$m/q5k*_lean_*.dat; do ln -s "$(readlink -f "$f")" $NEW/$m/; done
done
```

The analysis picks up every `*_lean_*.dat` file in a directory. Only
combine mesh sizes that are in both ladders, and only campaigns whose seed
ranges don't overlap (each campaign records its range in `jobs.txt`).
`submit_lean_ladder_512_histats.sh` prints a ready-made version of this
for combining with the 768 campaign.

### C4. Other analyses

| Script | Purpose |
|---|---|
| `scripts/analyze_lean_harmonic_stats.py` | Δσ, Binder cumulant and per-`l` quantities for one mesh size |
| `scripts/plot_delta_pairs_mesh_compare.py` | Scaling dimension from each pair of harmonic levels |
| `scripts/fit_real_space_ladder.py`, `plot_real_space_ladder.py` | The real-space Δσ = 1/8 extraction (separate driver, see `CLAUDE.md`) |
| `scripts/icosahedral_harmonic_decomposition.py` | Which `l` are allowed to show symmetry breaking at all (pure math, no data) |

---

## Where things live

```
WORKFLOW.md            this file
PLAN.md                the science plan
journal.md             running log of everything done, newest at the bottom
CLAUDE.md              technical map of the code
src/                   C++ simulation programs (one file = one program)
include/               C++ library headers (mesh, Ising model, harmonics)
grp/                   symmetry-group data read by the programs
bin/                   compiled programs (made by cluster/build.sh; not in git)
cluster/build.sh       builds bin/
cluster/sge/           cluster job scripts:
  submit_*.sh            one per campaign; the file you run
  *_task.sh              what each individual cluster job does (called by submit_*)
  job_progress.sh        progress report for a running campaign
scripts/               Python analysis and plotting
campaign_runs/         all simulation output, one directory per campaign
                         (raw data is not in git; manifests and plots are)
```

---

## Glossary

**Mesh size (`n_refine`, `n`).** How finely the sphere is triangulated.
The mesh has `10·n² + 2` sites. Larger means closer to a true sphere and
more expensive.

**Ladder.** The list of mesh sizes in a campaign, e.g. 4, 6, 8, …, 512.
Results are plotted against 1/n and extrapolated to n → ∞.

**Mesh mode.** `naive` is the plain triangulated icosahedron. `equal_area`
is the same mesh, smoothed so all triangles have nearly equal area.

**Shard.** One independent simulation run for one mesh size and mesh
mode, with its own random seed. Each shard writes one `*_lean_*.dat` file.
More shards means more statistics.

**Push / campaign.** One submission of a full ladder × mesh modes ×
shards, with one submit script and one `campaign_runs/` directory.

**Prewarm.** Computing the smoothed equal_area mesh once per mesh size
before production starts, and caching it on disk.

**Array job / task.** One `qsub` call that launches many near-identical
jobs ("tasks"), each told which mesh size and shard it is by a number.

**Jackknife.** The method used for error bars: recompute the answer with
each block of data left out in turn, and see how much it moves. The same
leave-one-out values also give the bias correction.

**κ₂,ᵣ (kappa2_r).** The main symmetry diagnostic. It measures how unequal
the eigenvalues of each harmonic level's correlation matrix are. It is
exactly zero for a perfectly spherically symmetric system.

**Bias floor.** Statistical noise always makes the raw κ₂,ᵣ come out
slightly positive, by about (2l+2)/N for N measurements, even when the
true value is zero. Use the bias-corrected values (`--bias_corrected`) to
judge whether κ₂,ᵣ is really nonzero.
