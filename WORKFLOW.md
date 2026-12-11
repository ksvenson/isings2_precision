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
mesh types. Each campaign gets its own **submit script**, made from a
template.

### B1. Copy the template and name your campaign

```bash
cp cluster/sge/TEMPLATE_submit_lean_ladder.sh cluster/sge/submit_<name>.sh
```

Open your copy and set `CAMPAIGN_NAME` in its **CONFIG** block (the
template refuses to run until you do). Keep the script after the campaign
runs: it is the record of exactly how that campaign's data was produced.

### B2. Set the CONFIG block

Everything about a campaign is set in one block at the top of the script,
in four groups:

| Group | Settings | Change them when... |
|---|---|---|
| **Physics** (what is simulated) | `MODES` (naive / equal_area / equal_rp), `LADDER` (mesh sizes), `L_MAX`, `COUPLING_RULE`, `EQUAL_AREA_ITERS`, `EQUAL_AREA_STEP` | ...you want a different experiment. Results are only comparable, or poolable, with campaigns that used the same values. |
| **Statistics** (how precise) | **`N_SHARDS`**, `N_TRAJ`, `N_SKIP`, `N_WOLFF`, `N_METROPOLIS`, `JACK_BLOCK_SIZE`, `N_THERM` | ...you want smaller error bars. **Change `N_SHARDS` and leave the rest alone** (below). |
| **Cluster resources** | `LONG_FROM`, the `H_RT_*` time limits, `PE_LONG` | ...a preview (B3) warns that a time limit looks too short. |
| **Seeds** | `SEED_START` | Normally never. `auto` picks seeds no earlier campaign has used. |

**Edit the file; don't override settings from the command line.** The
file is what git keeps, so it's the record of what the campaign was.

**Why `N_SHARDS` is the setting for precision.** Error bars shrink as
1/√(measurements), and measurements per mesh size =
`N_SHARDS × N_TRAJ / N_SKIP`. Raising `N_SHARDS` adds more independent
jobs *without making any single job longer*. Raising `N_TRAJ` gives the same
statistics but lengthens every job, so more of them hit the time limit.
The other statistics settings were measured to be near-optimal
(`journal.md`, 2026-12-04). Halving the error bars costs 4× the shards.

The template checks the settings and refuses combinations that would
quietly produce bad data. For example, `N_TRAJ / N_SKIP` must be a whole
multiple of `JACK_BLOCK_SIZE`; otherwise every run ends with a short
jackknife block, which breaks the bias correction.

### B3. Preview

```bash
DRY_RUN=1 bash cluster/sge/submit_<name>.sh
```

This submits nothing and writes nothing. It prints:

- every mesh size with its estimated **hours per run** and **memory**,
  flagging any whose time limit looks too short;
- total **CPU-hours** and **disk space**;
- the **seed range** it will use;
- every `qsub` command it would run, and which jobs wait for which.

The estimates are calibrated on earlier SCC runs and good to roughly ±30%.

### B4. Submit

```bash
bash cluster/sge/submit_<name>.sh
```

This takes about a second. It writes `campaign_runs/<name>_<date>/`
containing `manifest.json` (every setting, plus the git commit and
program checksum) and `jobs.txt` (every job ID and seed range), submits
all the jobs, and prints how to monitor, cancel, and analyze.

**You can log out as soon as it returns.** The jobs belong to the
scheduler, not to your login session.

Use `bash script.sh`, not `./script.sh` (the scripts aren't marked
executable), and never `sh script.sh`, which runs a different shell that
these scripts don't support.

**What happens on the cluster** (no action needed):

```
  naive production                                 starts immediately
  prewarm (small meshes) ──holds──▶ smoothed-mesh production, small meshes
  prewarm (large meshes) ──holds──▶ smoothed-mesh production, large meshes
```

(one prewarm/production pair per smoothed mesh type, equal_area and/or
equal_rp)

"Prewarm" computes each smoothed mesh once and caches it, so the many
production jobs load it instead of each recomputing it, which takes hours
at large sizes. If a prewarm fails, the production jobs that depend on it
stop within a second with a clear message rather than wasting hours.

### B5. Monitor

```bash
bash cluster/sge/job_progress.sh campaign_runs/<name>_<date>
```

This shows queued/running counts, which smoothed meshes are ready, how
many result files have landed per mesh size and type, and whether any
result file is damaged. More detail:

```bash
qstat -u $USER -g d      # every one of your tasks and its state
qstat -j <job_id>        # why a particular job is still waiting
```

Job states: `qw` waiting in queue · `r` running · `hqw` held, waiting on
another job (normal for smoothed-mesh production during prewarm) · `Eqw`
error, needs attention.

Logs: `campaign_runs/<name>_<date>_prewarm_logs/` and
`campaign_runs/<name>_<date>_<naive|eqarea|eqrp>_logs/`, one file per
task, named `<job_name>.o<job_id>.<task_number>`.

### B6. Know when it's done

It's finished when `qstat -u $USER` shows nothing from it and
`job_progress.sh` shows every mesh size complete for every mesh type. To
confirm that jobs exited cleanly:

```bash
qacct -j <job_id> | grep -c 'exit_status  0'    # job IDs are in jobs.txt
```

### B7. If something goes wrong

| Symptom | Meaning | What to do |
|---|---|---|
| `submission failed partway` | Some jobs went in before an error | It lists their IDs: `qdel` them, fix the cause, resubmit |
| A task log says `mesh cache ... missing or incomplete` | That size's prewarm failed, so its smoothed-mesh jobs stopped (on purpose) | Read the prewarm log (`..._prewarm_logs/`), fix the cause, then redo just that part (next row) |
| You need to redo one mode/size | — | `RESUME=1 ONLY_MODES=equal_area ONLY_RUNGS=512 bash cluster/sge/submit_<name>.sh` adds to the same campaign; new seeds are chosen automatically |
| Smoothed meshes exist, only production is needed | — | `SKIP_PREWARM=1 bash cluster/sge/submit_<name>.sh` |
| `... already exists. To add to it use RESUME=1` | A campaign of that name was already started today | `RESUME=1` to add to it on purpose; otherwise choose a new `CAMPAIGN_NAME` |
| `CONFIG no longer matches the campaign` | You edited physics/statistics settings, then tried to add to an existing campaign | Restore the listed values, or start a new campaign. (Mixing them would make the data incomparable.) |
| `job_progress.sh` reports a `RAGGED` file | A job was killed mid-write (usually its time limit) | Analysis drops the damaged final block automatically. If many hit the limit, raise the time limit next time |
| Jobs sit in `qw` for a long time | The cluster is busy, or the request is large | `qstat -j <id>` explains; shorter time limits and fewer `PE_LONG` slots queue faster |
| You want to cancel the whole campaign | — | `qdel $(awk '!/^#/{print $2}' campaign_runs/<name>_<date>/jobs.txt)` |

### B8. Scaling up: what limits a large `N_SHARDS`

The scripts never request "more nodes". Each run is an independent
one-slot task, and the scheduler starts tasks wherever and whenever slots
free up. Raising `N_SHARDS` therefore never fails by itself; it changes
these, roughly in the order you'll notice them:

1. **Wall-clock time.** SCC caps how many slots one user can use at once
   (`qquota -u $USER` shows yours). Beyond that cap extra tasks wait, so
   total time grows roughly in proportion to total CPU-hours (shown by the
   preview).
2. **Disk space.** About 0.8 MB per result file at the default settings
   (the preview shows the total). Check the project quota before a very
   large campaign.
3. **Analysis time.** Grows linearly with the number of jackknife blocks,
   about 1.7 ms per block per mesh size and type (measured, including the
   bias correction): roughly 6 s per size at 96 shards, 1 min at 1000. A
   full 15-size, two-type figure takes ~3 min at 96 shards.
4. **Array size.** One task array can't exceed the scheduler's limit:
   75,000 by default in SGE; `qconf -sconf | grep max_aj` shows SCC's. The
   preview warns if you'd exceed it, which takes thousands of shards.

### B9. Deleting a failed or unwanted campaign

```bash
R=campaign_runs/<name>_<date>
qdel $(awk '!/^#/{print $2}' $R/jobs.txt)     # 1. stop its jobs; check qstat -u $USER is clear
find campaign_runs -lname "*$(basename $R)*"   # 2. must print nothing: no other campaign links to it
rm -rf "$R" "${R}"_*_logs                      # 3. the run directory and its log directories
```

Delete your copy of the submit script too if you aren't keeping any of
its data. Never delete the template, the `*_task.sh` scripts, `build.sh`
or `job_progress.sh`; every campaign uses them.

### Older submit scripts

`submit_lean_ladder_512_histats.sh`, `submit_lean_ladder_768.sh` and the
other `submit_*.sh` files are the records of specific past campaigns. Use
the template for new ones. Most older scripts also wait inside your login
session for hours; if you must rerun one, start it with
`nohup bash <script> > submit.log 2>&1 & disown` so it survives logging
out.

---

## C. Analyze and plot

Everything here only reads data, so it is safe to re-run.

### C1. The main figure: symmetry-breaking vs mesh size

The submit script prints the exact analysis commands for your campaign
when it finishes; these are the same commands written out.

```bash
R=campaign_runs/<name>_<date>
.venv_plot/bin/python scripts/plot_mesh_compare_full.py \
    $R/naive $R/eqarea --l_max 8 --bias_corrected -o $R/plots
```

This writes into `$R/plots/`:

| File | Shows |
|---|---|
| `mesh_compare_kappa2_r_vs_invL.png` | The main symmetry diagnostic κ₂,ᵣ vs 1/(mesh size), naive vs equal_area, one panel per harmonic level `l = 3…8` |
| `mesh_compare_kappa{2,3,4}_r_bc_vs_invL.png` | The same diagnostics, **bias-corrected**. Use these to judge whether a cumulant is zero. Uncorrected, κ₂,ᵣ is pushed up by about (2l+2)/N and κ₄,ᵣ down by about 1.5 error bars, at every N (`journal.md`, 2026-12-04 and 2026-12-11) |
| `mesh_compare_R_l_…`, `…kappa3_r…`, `…kappa4_r…` | Related diagnostics |
| `mesh_compare_scalar_vs_invL.png` | Δσ (should approach 1/8) and the Binder cumulant |
| `mesh_compare_ratio_all_metrics_vs_invL.png` | naive ÷ equal_area for each diagnostic |

**Reading the main figure:** each panel's x-axis is 1/(mesh size), so the
continuum limit is the left edge. Exact spherical symmetry means κ₂,ᵣ = 0.
The question is whether the curves head to zero toward the left.

If the campaign includes all three mesh types, the three-way comparison
is:

```bash
.venv_plot/bin/python scripts/compare_three_mesh_kappa2r.py --base $R --l_max 8
```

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
ranges don't overlap (each records its range in `jobs.txt`; campaigns
made from the template never overlap). Compare the two `manifest.json`
files first: every physics and statistics value except `n_shards` must
match.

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
  TEMPLATE_submit_lean_ladder.sh   copy this to start a campaign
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

**Bias floor.** The cumulants are nonlinear in the measured matrix, so
statistical noise shifts them even when the true value is zero: raw κ₂,ᵣ
comes out high by about (2l+2)/N for N measurements, and raw κ₄,ᵣ low by
about 1.5 error bars. Neither shrinks relative to its error bar as N
grows. Use the bias-corrected values (`--bias_corrected`) to judge
whether a cumulant is really nonzero.
