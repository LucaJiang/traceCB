# 2026-10-02 core rerun

This campaign uses `/home/wjiang49/traceCB_core_rerun_20261002` and the local
branch `fix/ldsc-core-rerun-20261002`. Original data and the September 28
reference run are read-only. The campaign manifests enumerate every formal
setting; no small smoke grid replaces production. Some orchestration paths are
deliberately campaign-specific. Do not point these scripts at an old result root.

Scientific source snapshots and input identities are recorded in the run-root
`provenance/{core,real_core,small_core}_freeze.json`. The three snapshots cover
chr22, real-data fallback, and the later small-window tissue-LD correction.
The first small-window campaign is retained under
`results/comparisons/pre_tissue_ld_fix/`; it is not counted as final output.

`launch.py` starts durable processes and rejects duplicate live launchers.
Queues also hold locks, reserve the shared resource budget, use one inner BLAS /
OpenMP thread, and publish atomic task states. `job_manifest.csv` preserves task
arguments, identities, seeds, resource measurements, attempts, and outputs.
Parent workflow CPU time includes children and must not be summed with them.

The formal queues are `real_data.py`, `simulation_run.py`, `simulation_chr22.py`,
`mashr_run.py`, `downstream.py`, `manuscript.py`, `locus.py`, and
`enrichment.py`. Use each recorded command in `control/launch_*.json` and the
task manifests for the exact campaign invocation; scripts have distinct CLIs.
`postprocess.py`, `validate_*.py`, and `simulation_validate.py` independently
verify the complete grids and regenerate derived summaries and paper figures.
`postprocess.py small --validated` resumes figure generation only after all
small-window, paired-control, and tissue-LD stage validations are complete.

## Notebook regeneration from completed results

Python code lives in `src/tracecb_reports/`; each module exposes
`main(result_root=...)`. The five source notebooks remain small in Git.
Executed notebooks, standalone figures, tables, and exact artifact identities
are stored under the run root. Set `TRACECB_RUN_ROOT` / `TRACECB_REPO_ROOT` when
opening notebook sources in another compatible checkout.

```bash
PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
  /opt/anaconda3/envs/py312/bin/python -m pytest -q
/opt/anaconda3/envs/py312/bin/python rerun/execute_notebooks.py
/opt/anaconda3/envs/py312/bin/python rerun/simulation_artifacts.py
/opt/anaconda3/envs/py312/bin/python rerun/normalize_figure_records.py
/opt/anaconda3/envs/py312/bin/python rerun/manifests.py
```

The notebook executor requires the isolated `tracecb-py312` kernel registered
under the run-root `envs/jupyter/`. It uses a fresh kernel and checks rendered
tables/images, executed cells, and absence of errors. It does not rerun formal
experiments. The resulting `results/notebooks/INDEX.md` links the deliverables.

`final_validation.py` writes a truthful partial audit by default. Its `--final`
mode requires all formal validation evidence, the exact executed notebook
identities, scope/resource checks, reviewed plots, and no live run jobs.
`write_report.py` renders the Chinese report only after all data/figure
validations and five notebook executions have passed. The completion record is
written separately, only after the final process audit and local source commit.
