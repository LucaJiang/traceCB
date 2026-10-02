"""Preserve completed first-stage simulations before the tissue-LD correction."""
import json
import shutil
import time
from pathlib import Path
import psutil
from config import ROOT
from identity import atomic


def main():
    for name in ['simulation', 'paired_baseline', 'mashr', 'postprocess_small']:
        state = json.loads((ROOT / 'control' / f'launch_{name}.json').read_text())
        if psutil.pid_exists(state['pid']):
            process = psutil.Process(state['pid'])
            assert process.status() == psutil.STATUS_ZOMBIE or ' '.join(process.cmdline()) != state['proc_cmdline'], name
    metadata = ROOT / 'provenance/simulation/pre_tissue_ld_fix'
    metadata.mkdir(exist_ok=True)
    results = ROOT / 'results/comparisons/pre_tissue_ld_fix'
    assert not results.exists()
    results.mkdir(parents=True)
    jobs = ROOT / 'provenance/simulation/jobs'
    states = list(jobs.glob('sim_*.json'))
    assert len(states) == 606 and all(json.loads(p.read_text())['status'] == 'success' for p in states)
    records = []
    names = ['main', 'robustness', 'masked-omega', 'tracecb2', 'mashr', 'power-gain',
             'paired_legacy_formula', 'monte_carlo_summary.csv', 'paired_formula_comparison.csv']
    for name in names:
        old = ROOT / 'results/simulation' / name
        new = results / name
        assert old.exists() and not old.is_symlink() and old.resolve().is_relative_to(ROOT)
        old.rename(new)
        records.append(dict(original_path=str(old), archive_path=str(new)))
    jobs.rename(metadata / 'jobs')
    jobs.mkdir()
    for name in ['plan.json', 'paired_plan.json', 'mashr_jobs.json', 'mashr_shard_validation.json',
                 'validation_settings.csv', 'postprocess_small.json', 'figure_state.json']:
        old = ROOT / 'provenance/simulation' / name
        if old.exists():
            shutil.copy2(old, metadata / name)
    for name in ['simulation_job_manifest.csv', 'simulation_figure_manifest.csv']:
        old = ROOT / name
        if old.exists():
            shutil.copy2(old, metadata / name)
    figroot = ROOT / 'results/figures/simulation'
    (results / 'figures').mkdir()
    for old in list(figroot.iterdir()):
        assert old.name not in ['chr22', 'ld_window'], old
        old.rename(results / 'figures' / old.name)
    path = ROOT / 'provenance/simulation/figure_state.json'
    if path.exists():
        figs = json.loads(path.read_text())
        for fig in figs:
            if fig['suite'] not in ['chr22', 'reference', 'archived']:
                fig['status'] = 'pending'
                fig.pop('artifacts', None)
                record = path.parent / f"figure_{fig['id']}.json"
                if record.exists():
                    record.rename(metadata / record.name)
        atomic(path, figs)
    atomic(metadata / 'transition.json', dict(status='archived', timestamp=time.time(),
           small_settings=606, result_path_mapping=records,
           note='This is an earlier computed stage of this run, never final corrected output.'))
    print('Archived 606 settings and controls; final output destinations are empty')


if __name__ == '__main__':
    main()
