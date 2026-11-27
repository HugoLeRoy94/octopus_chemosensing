# Octopus Chemosensing Project - AI Assistant Rules

## Git: NEVER commit unless explicitly told to

Do NOT run `git commit`, `git push`, or any history-rewriting git command unless
the user asks for it **in that message**. A previous "commit this" covers that one
batch only and expires immediately; it is never standing permission.

Finish the work, run the tests, report what changed, and leave it as unstaged
changes in the working tree. Offering to commit is fine. Acting on the offer
before being told is not.

## Figures: NEVER save to disk unless explicitly told to

Do NOT call `plt.savefig` / `fig.savefig`, and do not write image files, unless the
user asks for it **in that message**. Build the figure and show it. If a script
needs a save path at all, put it behind a flag that defaults to off.

The user decides what lands in the repo. Writing files they did not ask for
clutters the tree and forces them to clean up after you.

## Environments: NEVER fix the environment to make a comparison clean

Do NOT propose, and do not implement, matching or sharing the environment seed
across conditions, replicates, or sweeps. Not to make a comparison "paired", not
to isolate one variable, not as a control.

The scientific claim is about a **category** of environments, not about any one
of them. A result that holds only on a shared ligand world is a property of that
world, not of the array, and is worthless. Results must be statistically reliable
across the category and independent of its details.

When two conditions disagree and a fixed environment would "explain" it, the
correct response is **more replicates across more environments**, and a
comparison of distributions rather than of two numbers. Report the spread across
independent optimizations, never the spread across test repeats of one model.

This is permanent. Do not raise it again.

## Project Overview
This project simulates the chemo-sensory receptor array of octopuses. We optimize the mutual information between an array of combinatorial ion channels (hetero-pentamers) and a high-dimensional chemical latent space representing ligand families.

The simulation code is `opt_bin_resp/` (layout in its `README.md`: `model/` physics, `estimate/` MI estimators, `train/` config and training loop, `analysis/`, `tasks/` one folder per scientific question, `ops/` cluster). `opt_bin_resp_old/` is the frozen previous version, kept only until deletion: never read it as a reference, never edit or run it (its `src` package raises on import).

## Tech Stack & Coding Constraints
- **Language:** Python 3.10+
- **Deep Learning:** PyTorch.
- **Performance:** Strictly use vectorized tensor operations. Avoid Python `for` loops for mathematical operations.
- **Environment:** The code runs inside a headless Docker container on a remote A100 GPU cluster.

## Documentation Map
If you need specific mathematical or biophysical context, refer to the files in `/mnt/hcleroy/PostDoc2/octopus_smelling/doc/theory/`. Do NOT hallucinate equations:
- **Nomenclature & Vars:** `01_nomenclature.md` (Definitions, Vocab, Experimentalist mapping).
- **Receptor Physics:** `02_biophysics_mwc.md` (MWC model equations, microscopic interactions).
- **Environment & Latent Space:** `03_latent_environment.md` (Embeddings, distances, energy sampling).
- **Discrete Info Theory:** `04_discrete_information.md` (MI estimators: KT bounds, counting, grouping, exact enumeration, ligand/concentration split).
- **Environmental Limits:** `08_environmental_entropy_limits.md` (what bounds the achievable information).
- **Gene expression:** `gene_expression.md` (pattern statistics, Lagrangian).
- **Closed-form homomer MI:** `analytic/homomer_array_mi.tex`.

Literature lives in `doc/literature/zotero_smelling/`, an export of the Zotero collection "smelling" (group library Octopus) made by `python doc/literature/export_zotero.py`. Start from `INDEX.md` (citekey, authors, abstract, file paths), grep `txt/` for full-text search, open `pdf/` only for figures and equations, and cite from `references.bib`. Never edit these files by hand: if a paper is missing, ask the user to add it to Zotero and re-run the script.

Code-specific documentation lives in `/mnt/hcleroy/PostDoc2/octopus_smelling/opt_bin_resp/doc/`:
- **Pipeline:** `pipeline.md` (every stage: formula and the `file::function` implementing it, objectives `mi` x `grouped`, training, family moves, measurement, sweeps and IO).
- **Cells:** `cells.md` (`model/cells.py` reference: gene-set sampling, repertoires, abundances, readout, grouping).
- **Batching and memory:** `batching.md` (batch-size and memory models, `train/batching.py`).

## Data Map
Questions about WHERE A NUMBER CAME FROM (not about physics) are answered in
`/mnt/hcleroy/PostDoc2/octopus_smelling/opt_bin_resp/README.md`: what a training run
writes (`config.json`, `stats.csv`, `final_model.pt`), what a test script writes
(`test_<label>.json`), the cluster launcher (`ops/run_remote.sh`), and curation and sync
(`ops/manage_data.py curate|sync`, `curation.csv`). Raw data live on the cluster under
`/storage/leroy/data`, mirrored locally to `opt_bin_resp/data/`. Do NOT infer the data
layout from directory names alone.

## Documentation Maintenance Rule
Whenever you modify any file in `opt_bin_resp/model/`, `estimate/` or `train/`, you MUST:
1. Check whether the code docs in `opt_bin_resp/doc/` need updating for the changed logic.
2. Check whether a formula in `doc/theory/` (`01`-`04`, `08`) is affected, and whether a
   new option changes what a parameter is (learnable, shared, fixed).
3. If you touched `train/io.py`, `ops/`, or `analysis/`, check the data and cluster
   sections of `opt_bin_resp/README.md`.
4. Update the relevant doc(s) before reporting the task complete.
Do not skip this even for "small" changes: a renamed parameter or new estimator invalidates the docs.

## Mathematical Definitions Reference
- $k_{sub}$: Number of sub-units in a receptor (typically 5).
- $EC_{50}$: The concentration at half activation. For a receptor, this is the geometric mean of its $k_{sub}$ pocket affinities.
- $T$: Temperature of the sigmoid relaxing the receptor step function, annealed during training (`02_biophysics_mwc.md` §2.5).
- $E_{max}$: selectivity ceiling. ALWAYS a fixed hyperparameter (`Config.max_energy`), never fitted, neither per unit nor collectively. Do not add an option to learn it.
- Receptors are ALWAYS rings with binding pockets between adjacent subunits (interface model). There is no per-subunit (classic) model and no option to switch. A homomer's pocket sits at $\frac12(v^+_u + v^-_u)$.