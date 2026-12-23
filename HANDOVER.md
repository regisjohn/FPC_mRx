# Handover

## 2026-12-23: PRL Fig. 1 (MMS1 reconnection-window plot) and move to another Mac

Paths are relative to the project root unless they start with `~`. Read `CLAUDE.md` first: it covers the architecture, conventions and environment, which are not repeated here.

### Goal

Finish the PRL version of the MMS1 reconnection-window figure (paper Fig. 1) following Greg's comments on the draft, then continue the work on a personal MacBook.

Greg's comments:

- expand the figure to the full page width
- drop the legend column and label each curve inside its panel in the curve's colour
- narrow the axis labels on the left
- cut the time axis at exactly 55 and 59 s (the user later overrode this, see Decisions)
- in the user's list of changes from this review: `U_eMVA` → LMN in panel (b), lowercase j for current density "in any other figure that shows current density" too, and check the 05:04 date label

### Current state

- Everything is committed and pushed: `dev` is at `c712ead`, level with `github/dev`. The figure edits are in that commit. `main` is behind `dev`.
- The figure is cell index 349 (0-based, id `82f050ba`) of `scripts/Publication_plots.ipynb`, under "PRL Plots" → "Recx Window plot of Probe 1" (cells 337–350). It writes `plots/PRL_mms1_brst_e_0.25_20151209_050355_050359.pdf`.
- Cells 341–349 were run end to end after the last edit and rendered correctly. That test wrote to a temporary folder. The PDF in `plots/` is dated 2026-12-18 and was not checked against the final cell, so regenerate it before using it.

| Item | State |
|---|---|
| Full width | Done: 6.7 × 5.0 in |
| Curve names in colour inside the panels | Done, with `ax.legend` |
| Panel (b) label in LMN | Done: `$U_{e,LMN}$` |
| Lowercase j in this figure | Done |
| Date label | Done: reads 2015-Dec-09 05:03 |
| Time axis | Runs from first to last sample, 05:03:55.013–58.973 |
| Narrower y-labels | Not done, no decision yet |
| Lowercase j in other figures | Not done, needs the user's go-ahead |

### Decisions and why

- **Time axis uses `set_xlim(t_ax[0], t_ax[-1])`, not 55–59 s.** The user chose no white space at the edges over Greg's exact 55–59 s cut. As a result, only 56, 57 and 58 s are labelled.
- **`trange` stays at 05:03:55–05:03:59.** Samples are 30 ms apart and not aligned to whole seconds; the next one is at 59.003 s, just outside the range. Widening `trange` would mean re-running the pipeline and would change the HDF5 filenames.
- **Date label.** The original read 05:04 because matplotlib builds it from the last tick, and there was a hidden tick at 05:04:00 past the edge. The current limits avoid it. If the limits change to exactly 55–59 s, the label goes back to 05:04 unless `set_xticks` fixes the ticks at 55–59 s.
- **Width is set by hand.** scienceplots has no two-column or PRL size (its `ieee` style is 3.3 × 2.5 in). The height is the user's original formula.
- **Plain `ax.legend` only.** A custom label helper and extra tick/date imports were removed because the user found them needlessly complicated. Keep plotting code simple.
- **y-labels stay on two lines for now.** The user first asked to keep their widths. On one line at the current 9.6 pt, the j·E label is taller than its panel (106%). At 8 pt all five fit, with j·E at 89% (measured at 6.7 × 5.0 in).

### Key files

- `scripts/Publication_plots.ipynb`: main driver (441 cells); runs the pipeline and makes the paper figures
- `fipcore/analysis/fpc_mrx_main.py`: `fpc_mrx_main`, `fpc_mrx_fold`, `fpc_mrx_plasma_params`
- `data/mms1_brst_df_e_0.25_20151209_050355_050359.h5`: the file this figure reads (1.3 GB)
- `docs/methods_notes.md`: methods, written as input for the JGR draft
- `docs/pipeline.md`: package documentation
- `docs/quicklook_plan.md`: plan for event screening; nothing implemented yet
- `.githooks/commit-msg`: refuses commits that change `fipcore/*.py` without staging one of the two docs above, unless the message contains `[skip-docs]`

### Setting up the new Mac

Not in git, so copy these separately:

- `HANDOVER.md` (this file is uncommitted)
- `data/` (25 GB in total). For this figure alone, the one HDF5 file above is enough.
- `~/Data_Speedas` (3.8 GB MMS cache), needed only to re-run the pipeline
- `~/.claude/projects` (chat history and memory notes), only if the old chats are wanted

Commands, run from the folder that should hold the project:

```bash
git clone -b dev git@github.com:regisjohn/FPC_mRx.git
```

```bash
cd FPC_mRx && git config core.hooksPath .githooks
```

```bash
conda create -n phy python=3.13
```

```bash
conda activate phy && pip install -e . && pip install SciencePlots pandas jupyter
```

The working versions on the old Mac are Python 3.13.16, pyspedas 2.0.5, matplotlib 3.11.2, numpy 2.5.3 and h5py 3.16.0. The setup commands above have not been tested on a clean machine.

Add the cache location to `~/.zshrc`:

```bash
echo 'export SPEDAS_DATA_DIR="$HOME/Data_Speedas"' >> ~/.zshrc
```

A LaTeX installation is also needed, because the `science` style renders text with LaTeX.

### Commands to run

Regenerate the figure: open the notebook with the command below and run cells 339–350, from the `%reset -f` cell to the one that resets the style. The notebook finds `data/` and `plots/` through `..`, so its working directory must be `scripts/`.

```bash
cd scripts && jupyter lab Publication_plots.ipynb
```

Recompute the data only if needed. The calls are at the top of the notebook, "FPC Computation of MMS", cells 0–76, one section per probe. `fpc_mrx_main` must run before `fpc_mrx_fold` and `fpc_mrx_plasma_params`, which add to its output file.

To span two columns in the paper, the LaTeX must use `figure*`. A plain `figure` with `width=\columnwidth` shrinks the PDF back to one column:

```latex
\begin{figure*}
  \includegraphics[width=\textwidth]{PRL_mms1_brst_e_0.25_20151209_050355_050359.pdf}
  \caption{...}
\end{figure*}
```

### Known problems

- **Gap in panels (d) and (e).** j and j·E stop at 58.913 s, about 2 mm short of the right edge, because their last two samples are NaN.
- **Capital J remains elsewhere:** notebook cells 97, 123, 142 and 161 (reconnection-window plots, Probes 1–4), `fipcore/plotting/plt_vdf_fpc.py:228`, and `fipcore/plotting/imagecont_vdf_fpc.py:121` and `:323`. The draft's text and Fig. 1 caption also used capital J in the screenshot the user shared.
- **Vertical lines** in the figure span the panels using a hand-tuned value, `y_up = n_subplots + 1.05`. Check it if the figure size or layout changes.
- **PRL length.** Under the APS length guide, a 7.0 × 5.0 in full-width figure counts as about 470 words of the 3,750 limit, against about 170 for the old single-column version. APS gives no full-width size; check `\textwidth` in the paper.
- **Jupyter overwrites.** If the notebook is open while Claude edits it on disk, reload it before saving.
- **`CLAUDE.md` has old-Mac details:** the conda path `/opt/anaconda3/envs/phy/bin/python` and the cache path `/Users/rejohn/Data_Speedas`. Its dependency list also omits pyvista, and SciencePlots is missing from `pyproject.toml`.

### From the memory notes

- **The 2015-12-09 event is a magnetosheath reconnection event, not magnetopause.** It was once mislabelled in the docs.
- **Don't add science context to docs** (plasma region, regime, interpretation) unless the code, the data or the user states it. Errors would carry into the paper.
- **Report, don't edit.** "Analyze" or "tell me what needs to change" means list the changes. Edit only when the user explicitly asks.
- **Keep docs in step with code.** After any `fipcore` change, list the matching edits to `docs/pipeline.md` and `docs/methods_notes.md` and ask before writing them. They should go in the same commit as the code. If none are needed, say so.

### Next steps

1. Set up the new Mac and regenerate the figure as a check that everything works.
2. Update the paper to use `figure*` and the new PDF, and check that the caption matches the lowercase j.
3. Ask the user whether to put the y-labels on one line at 8 pt, which would address Greg's comment about narrowing them.
4. Ask the user whether to change capital J to lowercase in the other places listed above. The Probe 1 reconnection-window plot (cell 97) needs explicit confirmation, because the user earlier said not to touch their J·E changes there. The `fipcore` edits also trigger the docs rule.

## 2026-12-23: Reconnection-frame bulk flows, docs-sync commit hook and J·E notebook fixes

This covers a separate chat, whose code work was done 2026-11-20 to 2026-11-23. Setting up the new Mac is covered in the section above. Paths are relative to the project root unless they start with `~`. Cell numbers are 0-based.

### Goal

Add features to `fipcore` while keeping `docs/pipeline.md` and `docs/methods_notes.md` in step with the code. The main feature was saving the electron and ion bulk flows in the reconnection frame, so that the "Reconnection Window Plot" section of `scripts/Publication_plots.ipynb` shows every quantity in one frame.

### Current state

All of this is done, committed and pushed to `github/dev`:

| Commit | What it did |
|---|---|
| `fb55b7b` | Added `.githooks/commit-msg`. The "Generating LMN matrices and Eigen Values" section of `Publication_plots.ipynb` now reads each probe's LMN matrix and eigenvalues from the HDF5 file instead of redoing MVA over the full `trange` |
| `6e9b0f3` | Restored a y-label in `Publication_plots.ipynb`; corrected v×B in `validation_checks/JdotE_validation_check.ipynb` |
| `e953d41` | `fpc_mrx_plasma_params` saves `bulk_ve_recx` and `bulk_vi_recx` in `gse`, `fac` and `lmn`; units, both docs and `CLAUDE.md` updated |

- **Data:** the four `df` files (`data/mms{1-4}_brst_df_e_0.25_20151209_050355_050359.h5`) contain the new datasets. The `f` files do not, because `fpc_mrx_plasma_params` has not been run on them since the change.
- **Notebook:** the user switched the read cells to the `_recx` datasets (cells 92, 118, 137 and 156 for Probes 1–4, and cell 346 for the PRL figure). This is in `c712ead`.
- **Checked** on MMS1 δf: the shifted flows equal the spacecraft-frame flows minus the rotated U, V_i is 0 at t_X, and V_i − V_e is unchanged. Probes 2–4 were not checked this way.

### Decisions and why

- **The FPC was always in the reconnection frame.** `fpc_mrx_main` shifts the velocities (v′ = v − U) and the field (E′ = E + U×B), with U = V_i(t_X). Only the saved `bulk_ve` and `bulk_vi` were in the spacecraft frame, so the FPC did not need recomputing.
- **The shift is in `fpc_mrx_plasma_params`, not `fpc_mrx_main`.** That function already loads the moments, and U is read from `gse/bulk_vi_rev`. The slow step does not have to be rerun.
- **Shift in GSE first, then rotate** to FAC or LMN (the user's requirement).
- **Both frames are kept.** `bulk_ve` and `bulk_vi` stay in the spacecraft frame so that older notebooks and files keep their meaning; `_recx` marks the new ones.
- **J is the same in both frames**, because U cancels in V_i − V_e. J·E′ was already in the reconnection frame.
- **`JdotE_validation_check.ipynb` uses E′ = E + V_e×B**, the electron frame, so it will not match the pipeline's `jdotE`. The user knows this; it is a much older notebook. Don't "fix" it to match.
- **The hook asks for at least one of the two docs, not both,** because plotting changes usually belong only in `docs/pipeline.md`. It is a `commit-msg` hook, not `pre-commit`, so that it can read `[skip-docs]` in the message.
- **Edge NaNs are left alone.** The user declined a fix (see Known problems).

### Key files

- `fipcore/analysis/fpc_mrx_main.py`: `fpc_mrx_plasma_params` holds the shift
- `fipcore/utils/io_utils.py`: `UNITS_MAP`; add an entry for every new dataset name
- `docs/pipeline.md` §5.1, §9 and §11, and `docs/methods_notes.md` §10: describe the frame and the new datasets
- `.githooks/commit-msg`: the docs check
- `docs/quicklook_plan.md`: the planned event-screening feature, not started; it ends with open decisions for the user

### Commands to run

Turn the hook on, once per clone:

```bash
git config core.hooksPath .githooks
```

Add the reconnection-frame flows to a file that lacks them. `fpc_mrx_main` must already have written that file. Run from the project root in the `phy` environment; this example is MMS1 δf:

```bash
SPEDAS_DATA_DIR="$HOME/Data_Speedas" python -c "import fipcore as fpc; fpc.fpc_mrx_plasma_params(['2015-12-09/05:03:55','2015-12-09/05:03:59'], probe='1', bg_ratio=0.5, bin_width_frac=0.25, subtract_f0=True)"
```

Restart the notebook kernel after any `fipcore` change, or it keeps using the old code.

### Known problems

- **NaNs at the edges of ion quantities.** `time_clip` drops the ion (DIS, 150 ms) samples just outside `trange`, and `tinterpol` does not extrapolate. This causes the gap in panels (d) and (e) noted in the section above. The raw data has no NaNs and the FPC is not affected.

  | Probe | NaN rows |
  |---|---|
  | MMS1 | 131–132 |
  | MMS2 | 131–133 |
  | MMS3 | 0–2, 129–132 |
  | MMS4 | 0–3, 130–132 |

  They affect `bulk_vi`, `bulk_vi_recx`, `jvec`, `jdotE`, `den_i`, `ti_para`, `ti_perp` and the ion betas. A possible fix, if the user ever wants it, is to load the ion moments over a slightly wider window before interpolating.
- **Labels don't show the frame.** Cells 97, 123, 142 and 161 plot reconnection-frame flows with plain `U_e` and `U_i` labels. Primes were suggested as optional.
- **The hook was not tested from GitHub Desktop,** which the user mostly uses. It passed five command-line cases in a scratch clone. It checks that a doc is staged, not that the doc is right.
- **Local-only git items on the old Mac,** which a clone will not bring over: a stash from 2026-08-04 ("Created 2 figures for SHINE workshop", mostly cache files plus edits to `fipcore/analysis/fpc_mrx_main.py`), and the branch `4dd5e1c3`, one automatic editor snapshot from 2026-05-08. Neither was reviewed for useful content.
- **The `gitlab` remote may be behind.** The last known `gitlab/dev` is 49 commits behind `dev`. The server could not be reached to confirm.

### From the memory notes

The section above already carries all four notes. One update: the docs note said hooks had been turned down, but the user later approved the commit hook. Both now apply: list the doc edits and ask before writing them, and the hook catches anything missed. Never add `[skip-docs]` or use `--no-verify` without asking the user.

### Next steps

1. On the new Mac, turn the hook on, then try one commit of a `fipcore` change from GitHub Desktop without a doc to confirm that the refusal message appears.
2. Before wiping the old Mac, ask the user whether the stash or the `4dd5e1c3` branch is worth keeping.
3. Ask the user whether the flow labels should show the frame, for example `U′`.
4. Ask the user which feature comes next. No further `fipcore` feature was agreed in this chat.

## 2026-12-23: MMS1–4 trajectories in mean LMN, the LMN window fix and the quick-look/ML plan

This covers a separate chat, whose code work was done 2026-10-30 to 2026-11-02. The first section above covers setting up the new Mac; the additions this work needs are under "Commands to run" below. Paths are relative to the project root unless they start with `~`. Cell numbers are 0-based and match the notebook at `c712ead`.

### Goal

1. Plot the MMS1–4 ephemeris in one mean LMN frame, shifted into each probe's reconnection frame, to show how the probes crossed the structure and how large a region they sampled, in upstream d_e and d_i.
2. Next: build a quick-look tool that screens other MMS intervals for reconnection and J·E signatures before running the full FPC pipeline, with machine learning as its last phase.

### Current state

Goal 1 is done, committed and pushed. Goal 2 is only a plan, `docs/quicklook_plan.md`; no code exists.

| Commit | What it did |
|---|---|
| `bfd8444` | `fpc_mrx_traj`, `plt_traj_lmn_2d`, `plt_traj_lmn_3d`; `lmn_trange` in `fpc_mrx_main` and `fpc_mrx_traj`; `compute_upstream_params` moved into the package |
| `724dd07` | Stopped tracking `.vscode/` |
| `e8990c5` | Trajectory section of the notebook uses the package functions and scienceplots; markers dropped from velocity plots; reference-line layout fix |
| `136ace2` | Added `docs/quicklook_plan.md` |

- **Data:** checked on 2026-12-23. Every per-probe HDF5 file in `data/` and the trajectory file were made with the MVA window 05:03:56.5–57.2.
- **Notebook:** the trajectory section is cells 423–439 of `scripts/Publication_plots.ipynb`.

**Mean LMN** (MVA of the four-probe-averaged B over the window, GSE components, in `data/mms_traj_brst_20151209_050355_050359.h5`):

| | x | y | z |
|---|---|---|---|
| L | −0.129 | −0.569 | 0.812 |
| M | 0.366 | −0.788 | −0.494 |
| N | 0.922 | 0.234 | 0.310 |

Eigenvalues are 255.9, 3.96 and 0.18 nT². The FPC uses each probe's own LMN, stored in `lmn/rot_mat` of its file, not this mean one.

**Spread of the probes** (largest minus smallest of the four reconnection-frame coordinates, each probe at its own event time):

| | At B_L reversal | At FPC peak |
|---|---|---|
| ΔL | 13.7 km = 10.7 d_e | 13.7 km = 10.7 d_e |
| ΔM | 12.0 km = 9.4 d_e | 10.7 km = 8.3 d_e |
| ΔN | 11.5 km = 9.0 d_e | 11.5 km = 9.0 d_e |
| Pair distances | 10.8–16.0 km | 8.2–16.0 km |

Upstream values are the four-probe means over 05:03:45–55: d_e = 1.28 km [1.26, 1.30] and d_i = 55.06 km [54.65, 55.41].

### Decisions and why

- **MVA window is 05:03:56.5–57.2 for all probes**, from Wilder et al. (2017), PRL 118, 265101. The old full 4 s window mixed in field outside the current sheet. L and M rotated 24–31° about N; N moved less than 2°.
- **Effect of the new window on results.** FAC results are identical for MMS1–3. MMS4 changed by about 0.5% because its B_L reversal moved from index 61 to 62. In LMN, J·E at the FPC peak moved from L to M with the same total (MMS1, nW/m³: L 9.2 → 3.6, M 1.6 → 7.3).
- **No search for the window with the largest eigenvalue ratio.** The user rejected this: a high ratio means nothing if there is no structure there. Choose the window from the B plateaus on either side of the rotation.
- **Reconnection-frame shift:** r′ = R̄[r − U(t − t_X)] and v′ = R̄[v − U], with U = `bulk_vi_rev` of each probe. Shift in GSE, then rotate.
- **Never match probes by array index.** Their DES time stamps are offset by a few ms, and MMS2 has 134 samples against 133.
- **Brackets in the spread output are not error bars.** They only show the effect of the probe-to-probe range in d_e and d_i on the conversion.
- **`fpc_mrx_traj` reads the `df` files** (user's choice) and writes its own HDF5 file, because the result combines all four probes.
- **2-D plots use matplotlib with scienceplots; 3-D uses PyVista.** Every DES sample is drawn, with no connecting lines, and L is on the x-axis whenever it is plotted.
- **Formation view dropped.** Plotting relative to one probe made that probe look stationary, which misleads.
- **Velocity plots have no event markers**, because the user saw no use for them there.
- **`fpc_mrx_plasma_params` stays in `fpc_mrx_main.py`.** The user decided against moving it. It writes time series to HDF5; `compute_upstream_params` returns single averaged values and writes nothing.
- **Reference lines in the reconnection-window plots stay as single lines across all panels.** The user rejected one line per panel. `in_layout=False` stops constrained layout from shrinking the panels to fit them.
- **Quick look and ML:** build stage 2 (one given window) first and check it against published intervals, then stage 1 (finding current sheets), then ML. Use scikit-learn tree models, not Keras, because there will be few labelled events. The user is learning ML through Andrew Ng's Machine Learning Specialization; the parts needed here are tree ensembles (Course 2) and anomaly detection (Course 3).

### Key files

- `fipcore/plotting/plt_traj_lmn.py`: `load_traj`, `plt_traj_lmn_2d`, `plt_traj_lmn_3d`
- `fipcore/analysis/fpc_mrx_main.py`: `fpc_mrx_traj`, and the `lmn_trange` argument of `fpc_mrx_main`
- `fipcore/analysis/params_proc.py`: `compute_upstream_params`
- `scripts/Publication_plots.ipynb`: cell 427 sets `trange`, `lmn_trange` and `t_peaks`; cell 437 defines `traj_spread`; cell 439 prints the spread
- `data/mms_traj_brst_20151209_050355_050359.h5`: 161 KB, enough on its own to redraw the trajectory plots
- `docs/pipeline.md` §5.3 and §10, and `docs/methods_notes.md` §6 and §11: the LMN window and the trajectory method
- `docs/quicklook_plan.md`: phases, window selection, code layout and open decisions

### Commands to run

The interactive 3-D plots need PyVista's Jupyter extra, which the setup in the first section does not install:

```bash
pip install "pyvista[jupyter]"
```

SciencePlots on the old Mac is a conda-forge build patched for matplotlib 3.11 (pip shows it as version 0.0.0). The PyPI version was not tested with matplotlib 3.11. If `import scienceplots` fails, use the conda-forge one:

```bash
conda install -n phy -c conda-forge scienceplots
```

Redraw the 2-D position plot from the project root in the `phy` environment. It needs only the trajectory file and writes to `plots/`:

```bash
python -c "import fipcore as fpc; fpc.plt_traj_lmn_2d(['2015-12-09/05:03:55','2015-12-09/05:03:59'], quantity='r', mark_idx=[62,58,60,62], mark_label='FPC peak', save_fig=True)"
```

Recompute the trajectories. This needs the four `df` files and the MMS cache:

```bash
SPEDAS_DATA_DIR="$HOME/Data_Speedas" python -c "import fipcore as fpc; fpc.fpc_mrx_traj(['2015-12-09/05:03:55','2015-12-09/05:03:59'], lmn_trange=['2015-12-09/05:03:56.5','2015-12-09/05:03:57.2'])"
```

Always pass `lmn_trange` to `fpc_mrx_main` and `fpc_mrx_traj`. If it is left out, MVA silently uses the full `trange` and gives the old LMN.

### Known problems

- **The 3-D position plot is a thin slab, and that is real.** With the new LMN the tracks span 22 km in L against about 400 km in M and 440 km in N, so the L tick labels pile up. Options are to stretch L (and say so on the plot) or zoom with `lims`. The user has not chosen.
- **The reconnection-frame velocity plot shows almost nothing** (cell 432, `frame='recx'`). The ion flow, over 100 km/s, hides the spacecraft's own change of about 0.0002 km/s. `frame='sc'` shows the orbital motion. The user has not decided whether to switch.
- **`t_peaks` is typed in by hand.** No function finds the FPC peak; update it if the FPC results change.
- **"Upstream" is only a label.** 05:03:45–55 is the 10 s before the event. Whether it is really the inflow region was not checked.
- **LMN not compared with the paper.** Wilder et al. (2017) print their L, M and N in Fig. 2, an image that could not be read as text.
- **Papers in the quick-look plan were cited from memory,** except Wilder et al. (2017). Check them before citing.
- **Reference line in cell 336** still lacks `in_layout=False`, so its layout may be distorted the way the 16-panel plots were.
- **Harmless messages.** pyspedas turns on INFO logging for every library, so the 3-D plots print pages of trame web-server lines. VTK (NumPy array shape) and scienceplots (matplotlib 3.11) also print deprecation warnings. The user chose to ignore the 3-D ones.
- **cdflib must be recent.** 1.3.6 gave a NumPy deprecation warning; 1.3.16 fixed it with identical results. The version is not pinned in `pyproject.toml`.

### From the memory notes

Nothing to add; the first section carries all four notes. Working preferences seen in this chat: keep answers short, discuss before editing when asked to, don't replace the user's own plotting approach when fixing a bug in it, and commit only when asked.

### Next steps

1. On the new Mac, redraw the 2-D position plot with the command above as a check.
2. Ask the user for the open decisions at the end of `docs/quicklook_plan.md`: automatic flags or by eye, survey or burst data, whether to write HDF5, and which published intervals to use.
3. Build stage 2 of the quick look and check it against those intervals. Start ML only after both stages work.
4. Compare the MMS1 LMN with the vectors in Fig. 2 of Wilder et al. (2017).
5. Ask the user about the 3-D plot (stretch or zoom) and about `frame='sc'` for the velocity plot.

## 2026-12-23: Quick-look event screening and the machine-learning route (fork of the trajectory chat)

This chat was forked from the one behind the section above ("MMS1–4 trajectories in mean LMN…"), so they share the same work up to 2026-10-31. That section has the trajectory and LMN details; this one adds only what is not there: how to start the quick look, the ML learning route, the Slack message for the advisor and per-probe reference values. Paths are relative to the project root unless they start with `~`. Cell numbers are 0-based and match the notebook at `c712ead`.

### Goal

Build a quick-look tool that shows whether an MMS interval is worth a full `fpc_mrx_main` run, by looking for current sheets, reconnection signatures and J·E. The user expects to scan about 100 events eventually. Machine learning comes last, partly as a portfolio piece for job applications.

### Current state

- **Quick look:** plan only, in `docs/quicklook_plan.md`. No code exists. `fipcore/analysis/quicklook.py`, `fipcore/plotting/plt_quicklook.py` and `fipcore/ml/` are proposed names.
- **Published intervals:** the user has a few to start with but has not listed them. The plan has a slot for them under "Open decisions".
- **ML:** nothing started. scikit-learn and shap are not installed in `phy`.
- **Trajectories, LMN window, notebook fixes:** done, committed and pushed (see the section above).
- **Slack message:** drafted, text below. Whether it was sent is not known.

Per-probe values, read from the four `df` files on 2026-12-23. Use them to check a re-run on the new Mac:

| Probe | B_L reversal index | U = `gse/bulk_vi_rev` (km/s, GSE) | λmax/λint | λint/λmin |
|---|---|---|---|---|
| MMS1 | 61 | (−136.7, 53.6, 12.9) | 47.5 | 14.5 |
| MMS2 | 58 | (−125.2, 47.0, 8.5) | 67.2 | 43.1 |
| MMS3 | 60 | (−135.1, 53.5, 13.5) | 37.1 | 19.0 |
| MMS4 | 62 | (−132.3, 52.6, 11.7) | 50.8 | 14.6 |

### Decisions and why

- **Published intervals go straight to stage 2** (one given window: MVA, then the multi-panel plot). The papers give the time range and often the MVA window, so the current-sheet search is not needed. They then test stage 1 and become the first positive ML labels.
- **Stage 1 plots B in GSE and |J|, not LMN.** The user asked how B in GSE can locate a current sheet. A current sheet is a rotation of B, which shows in any frame, and |J| from the curlometer marks its centre. LMN needs a window first. B and J only find current sheets; reconnection needs the stage 2 signatures.
- **Moments and fields only, no 3-D distributions.** The distributions are what make the full pipeline slow.
- **ML must beat a rule-based baseline.** Validate by splitting on event or date, because neighbouring windows of one event are nearly identical and a random split inflates the score.
- **Learning route:** don't wait to finish Andrew Ng's Machine Learning Specialization, and leave the Deep Learning Specialization for later. Suggested order (course weeks are from memory, so check the syllabus):
  1. Course 3, week 1 (anomaly detection), then the scikit-learn guide on Isolation Forest
  2. Course 2, week 4 (tree ensembles), then the guide on gradient boosting and `GroupKFold`

  The user can study this while stages 1 and 2 are being built. They have not confirmed the route.

### Slack message for the advisor

Latest draft. The last line avoids the word "upstream", which confused the user and was never verified as the inflow region:

> I redid the LMN using the Wilder et al. (2017) MVA window (05:03:56.5–57.2) instead of the full 4 s. The FAC FPC results didn't change for MMS1–3, and MMS4 changed by only 0.5% (its B_L reversal moved by one sample). In LMN, the J·E at the FPC peak shifts from L to M, with the same total (MMS1: J·E_L 9.2 → 3.6, J·E_M 1.6 → 7.3 nW/m³).
>
> I also mapped MMS1–4 in the reconnection frame (plot attached). Each probe's position is shifted by its own ion bulk velocity relative to its B_L reversal time and rotated into one mean LMN (MVA of the four-probe-averaged B). ΔL, ΔM and ΔN are the largest minus the smallest of the four probes' coordinates along each axis, taken at each probe's own B_L reversal time: ΔL = 13.7 km, ΔM = 12.0 km, ΔN = 11.5 km. At the FPC peak, ΔM = 10.7 km; ΔL and ΔN are unchanged.
>
> That is 9–11 d_e or 0.21–0.25 d_i, using the mean density over 05:03:45–55, the 10 s before the event.

The plot meant for it is the 2-D position plot. The styled PNG made in this chat is no longer in `plots/`; the command below makes it again.

### Key files

- `docs/quicklook_plan.md`: read this first
- `scripts/Publication_plots.ipynb`, cell 97: the 16-panel MMS1 plot, a starting point for the stage 2 figure
- `fipcore/utils/coord_utils.py`: `lmn_matrix_make(tplot_var, t_range, ...)`, the MVA step
- `fipcore/utils/helper_utils.py`: `downsample_cad` and `upsample_cad`, to put fields and ion moments on the 30 ms electron time base
- `fipcore/analysis/params_proc.py`: `compute_upstream_params`, an example of loading moments and fields without distributions
- pyspedas already has a curlometer: `pyspedas.projects.mms.curlometer` (wraps `mms_curl`). It was found but not tried.

### Commands to run

Redraw the styled position plot from the project root in the `phy` environment. It needs LaTeX, SciencePlots and the trajectory HDF5 file:

```bash
python -c "import matplotlib.pyplot as plt, scienceplots, fipcore as fpc; plt.style.use(['science','ieee']); fpc.plt_traj_lmn_2d(['2015-12-09/05:03:55','2015-12-09/05:03:59'], quantity='r', mark_idx=[62,58,60,62], mark_label='FPC peak', save_fig=True, use_style=True)"
```

Only when the ML phase starts:

```bash
pip install scikit-learn shap
```

### Known problems

- **Install with `-e`.** `pyproject.toml` lists only the top-level `fipcore` package, so a normal `pip install .` would leave out `analysis`, `plotting` and `utils`.
- **New events need downloads.** The cache in `~/Data_Speedas` was checked only for 2015-12-09. Other intervals will be fetched, so set `SPEDAS_DATA_DIR` first or they go to `./pydata`.
- **J·E′ has two definitions in this project.** The quick-look plan uses E′ = E + v_e × B (electron frame). The pipeline's `jdotE` uses E′ = E + U × B (reconnection frame). Label the quick-look panel so the two are not compared directly.
- **The Wilder et al. (2017) PDF is not in the repo.** It is in the user's Zotero library on the old Mac.
- **Four-probe curlometer.** It needs FGM and positions from all four probes, so stage 1 cannot give |J| for an interval where one is missing.

### From the memory notes

All four notes are in the first section, with an update on the docs hook in the second. For the quick look: new code under `fipcore/` triggers the docs rule and the commit hook, so list the `docs/pipeline.md` and `docs/methods_notes.md` edits and ask before writing them. Give the plan first and wait for a go-ahead before building.

### Next steps

1. Ask the user for the published intervals (time range, MVA window if given, reference) and add them to `docs/quicklook_plan.md`.
2. Settle the other open decisions there: automatic flags or by eye, survey or burst, HDF5 or not.
3. Build stage 2 and test it first on 2015-12-09, where the table above gives the expected MMS1 eigenvalue ratios. Small differences are possible if B is not averaged to 30 ms first.
4. Run stage 2 on the published intervals and compare with the paper figures, then build stage 1.
5. Start the ML phase with the rule baseline, which needs no ML knowledge.
6. Ask whether the Slack message was sent and whether the advisor replied.

## 2026-12-23: scienceplots styling of the PRL figures and moving the 1D plots into fipcore

This covers a separate chat, whose code work was done 2026-10-05 to 2026-10-14. Setting up the new Mac is covered in the first section. Paths are relative to the project root unless they start with `~`. Cell numbers are 0-based and match the notebook at `c712ead`.

### Goal

Make figures that fit the PRL template at the right size, with fonts and sizes coming from the `scienceplots` styles instead of being hardcoded, and without changing how existing notebooks and scripts look. The user's main task is writing the paper, so figure work should stay small.

### Current state

Done, committed and pushed. No code work from this chat is pending.

| Commit | What it did |
|---|---|
| `c108e76` | Added `use_style` to `imagecont_fpc` and `imagecont_vdf`. Its STIX part was undone in the next commit |
| `25590f3` | Removed the global STIX font setting; styled the "PRL Plots" section |
| `8bcef53` | Moved the 1D δf / C_E functions from the notebook into `fipcore` |
| `d0a2d96` | Those functions save through `save_fig` / `sav_ext`, like `imagecont_vdf_fpc` |

PRL figures in `scripts/Publication_plots.ipynb` (the reconnection-window figure, Fig. 1, is in the first section):

| Subsection | Cells | Size (in) | Output in `plots/` |
|---|---|---|---|
| FPC in 3 methods, 3×3 | 351–366 | 6.6 × 4.75 | `PRL_tripleFPC_…pdf` |
| FPC in 3 methods, 1×3 | same | 6.6 × 2.4 | `PRL_tripleFPCpar_…pdf` |
| VDF and C_E∥ at t = 62, 2×3 | 367–380 | 6.6 × 3.3 | `PRL_vdfFPC_…pdf` |
| δf and C_E∥ vs v∥, all probes, 2×1 | 381–390 | 3.3 × 3.5 | `PRL_1D_peak_par_mms_…pdf` |

- The PDFs of these four in `plots/` are dated 2026-11-19. They were not compared with the current cells for this handover.
- **Uncommitted:** `scripts/Publication_plots.ipynb` differs from `c712ead` only in saved outputs (Fig. 1 was rerun on 2026-12-18 at 23:21). No code differs, so nothing is lost if it is not copied.

### Decisions and why

- **The style is opt-in; `fipcore` never applies one.** The rule is: explicit argument, then style (`use_style=True`), then the old hardcoded default. The group's internal plots keep their look, and `fipcore` needs neither LaTeX nor scienceplots.
- **Only the functions behind PRL figures got the flag here.** Add it to another function only when one of its figures is going into a paper.
- **No `rcParams` lookup in a function's default arguments.** Python reads defaults once, at import, before the notebook sets the style. Use `None` and look the value up inside the function.
- **STIX is gone on purpose.** `fipcore` used to set `mathtext.fontset='stix'` for the whole session at import. A decorator that applied it locally was rejected as too complicated. Without STIX, matplotlib prints "Substituting symbol \perp" notes when LaTeX is off; the notebook's import cells now silence them.
- **Draw at the printed width.** scienceplots has one size per style, meant for a single plot. Grids use `2 * fig_w`, and the height is tuned by eye because velocity-space panels must stay square. The golden ratio does not apply to them.
- **`['science', 'ieee']`** gives 8 pt Times text at 3.3 in wide, close to a PRL column (3.375 in).
- **Colorbars:** each panel's power of ten is in the unit title (`exp10` in the cells) instead of a floating ×10ⁿ, and `pad` is the same in every row. This is what keeps the colorbars of different rows aligned.
- **Bold text uses `$\mathbf{...}$`, not `\textbf`**, so it works with and without LaTeX. Don't put dates inside it: hyphens turn into minus signs.
- **Each PRL subsection stands alone:** `%reset -f`, imports, style, plots, then `plt.style.use('default')`. `%reset` does not undo a style, so keep the last cell.
- **`load_plt_mms_data` is in `io_utils.py`** and also returns each file's `meta`, which the plot functions use to build file names.

### Key files

- `fipcore/plotting/imagecont_fpc.py`, `fipcore/plotting/imagecont_vdf.py`: single panels with `use_style`
- `fipcore/plotting/plt_vdf_fpc.py`: `plt_vdf_fpc`, `plt_vdf_fpc_peak`, `plt_vdf_cepar_vpar_peak`
- `fipcore/utils/io_utils.py`: `load_plt_mms_data`
- `CLAUDE.md`, "Style flag": the rule for adding `use_style` elsewhere
- Data for the four figures above: `data/mms1_brst_f_e_0.25_20151209_050355_050359.h5` (with the folded FPCs) and `data/mms{1-4}_brst_df_e_0.25_20151209_050355_050359.h5`

### Commands to run

Check that LaTeX and scienceplots work on the new Mac, in the `phy` environment. It should print `3.5 2.625` and no error:

```bash
python -c "import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, scienceplots; plt.style.use('science'); f, a = plt.subplots(); a.set_xlabel(r'\$v_{\perp 1}/v_{te}\$'); f.savefig('/tmp/latex_check.pdf'); print(*f.get_size_inches())"
```

Regenerate the figures by running the cells listed in the table, with `scripts/` as the working directory. In the paper, use `figure*` with `width=\textwidth` for the three 6.6 in figures, and `figure` with `width=\columnwidth` for the 2×1 one.

After changing a plotting function, render its figures before and after and compare the PNGs with `numpy.array_equal`. That is how the refactors here were checked. The scripts were temporary and were not kept.

### Known problems

- **`imagecont_vdf_lmn` ignores options in panels 2 and 3** (`fipcore/plotting/imagecont_vdf.py`, near lines 252–258): `*args, **kwargs` are not passed on, so `subtract_f0=True` reaches only the first panel. Reported to the user, not fixed.
- **`imagecont_vdf_fpcfold` ignores `subtract_f0` when drawing** (`fipcore/plotting/imagecont_vdf_fpc.py`, near lines 294 and 326): it reads the δf file but plots its logarithm, which drops negative values, and labels the row log(f). Reported, not fixed.
- **`imagecont_vdf_fpc_panel` is called with positional arguments.** Add new parameters at the end, or values shift without an error.
- **LaTeX drops some characters silently.** `·` inside math disappears (use `\cdot`), and `%` cuts off the rest of a label.
- **Panels in the 1×3 figure can have different units** (10⁻⁹ and 10⁻¹⁰ W m⁻³), because each takes its own exponent. A shared `exp10 = -10` was offered; the user did not take it up.
- **Unused variable** in cell 364: `cbar_ht` is set but never used. Harmless.

### From the memory notes

All four notes are in the first section, with an update in the second. The "Report, don't edit" note came from this chat: code was changed when the user had only asked what would need changing, and it all had to be undone. Preferences seen here: short answers, no small helper functions, no new layers of abstraction, and no commits unless asked.

### Next steps

1. On the new Mac, run the LaTeX check above, then regenerate the four figures and compare them with the versions in the paper.
2. Ask the user whether to fix the two `subtract_f0` bugs. Both are small, but they change `fipcore`, so the docs rule and the commit hook apply.
3. Otherwise nothing is open from this chat. The user wants to focus on writing the paper.
