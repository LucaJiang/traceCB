"""Evidence-based terminal audit; --final requires every requested check to pass."""
import argparse
import ast
import csv
import hashlib
import json
import os
import subprocess
import time
from pathlib import Path
import psutil
from config import ROOT, REPO
from identity import atomic, digest


def read(relative, default=None):
    path = ROOT / relative
    return json.loads(path.read_text()) if path.exists() else default


def complete(relative):
    return read(relative, {}).get('status') == 'complete'


def notebook_checks():
    entries = read('notebook_manifest.json', {}).get('notebooks', [])
    if len(entries) != 5 or any(e['status'] != 'success' for e in entries):
        return False, False, []
    records = []
    for entry in entries:
        path = Path(entry['path'])
        assert hashlib.sha256(path.read_bytes()).hexdigest() == entry['sha256']
        nb = json.loads(path.read_text())
        cells = [c for c in nb['cells'] if c['cell_type'] == 'code']
        assert cells and all(c['execution_count'] is not None for c in cells)
        outputs = [o for c in cells for o in c.get('outputs', [])]
        assert not any(o['output_type'] == 'error' for o in outputs)
        assert any('image/png' in o.get('data', {}) for o in outputs)
        assert any('text/html' in o.get('data', {}) for o in outputs)
        # All data processing/plotting lives in the module's actual main call.
        source = '\n'.join(''.join(c['source']) for c in cells)
        tree = ast.parse(source)
        assert not any(isinstance(n, (ast.For, ast.While, ast.FunctionDef, ast.ListComp,
                                      ast.DictComp, ast.SetComp)) for n in ast.walk(tree))
        assert any(isinstance(n, ast.Call) and isinstance(n.func, ast.Name)
                   and n.func.id == 'main' for n in ast.walk(tree))
        module = Path(entry['underlying_python'])
        functions = [n.name for n in ast.parse(module.read_text()).body if isinstance(n, ast.FunctionDef)]
        assert 'main' in functions
        artifacts = json.loads(Path(entry['figure_manifest']).read_text())
        modules = [module, REPO / 'src/tracecb_reports/common.py']
        identity = digest({'module_hashes': [(str(p), hashlib.sha256(p.read_bytes()).hexdigest()) for p in modules],
                           'input_identity': artifacts['input_identity'], 'figures': artifacts['figures']})
        assert identity == entry['artifact_input_identity'] == nb['metadata']['tracecb']['artifact_input_identity']
        for item in artifacts['inputs']:
            st = Path(item['path']).stat()
            assert st.st_size == item['size'] and st.st_mtime_ns == item['mtime_ns'], item['path']
        for fig in artifacts['figures']:
            assert hashlib.sha256(Path(fig['path']).read_bytes()).hexdigest() == fig['sha256']
        assert artifacts['figures'] and all(Path(p).stat().st_size for p in artifacts['tables'])
        records.append(dict(category=entry['category'], path=str(path), code_cells=len(cells),
                            figures=len(artifacts['figures']), sha256=entry['sha256']))
    return True, True, records


def live_jobs():
    found = {}
    for path in (ROOT / 'control').glob('launch_*.json'):
        state = json.loads(path.read_text())
        try:
            process = psutil.Process(state['pid'])
            if process.status() == psutil.STATUS_ZOMBIE or ' '.join(process.cmdline()) != state['proc_cmdline']:
                continue
            for p in [process, *process.children(recursive=True)]:
                if p.status() != psutil.STATUS_ZOMBIE:
                    found[p.pid] = dict(pid=p.pid, command=p.cmdline(), owner=state['name'])
        except psutil.Error:
            pass
    # Catch detached computational children whose launcher exited unexpectedly.
    for p in psutil.process_iter(['pid', 'cmdline', 'status', 'username']):
        if p.pid == os.getpid() or p.info['status'] == psutil.STATUS_ZOMBIE:
            continue
        cmd = p.info['cmdline'] or []
        if not cmd or p.info['username'] != psutil.Process().username():
            continue
        joined = ' '.join(cmd)
        executable = Path(cmd[0]).name.lower()
        computation = executable.startswith(('python', 'rscript')) or executable == 'r'
        owned = any(str(REPO / 'rerun') in arg or str(ROOT / 'cache/source_stages') in arg
                    or str(ROOT / 'results') in arg for arg in cmd[1:])
        if computation and owned and 'control/supervise.py' not in joined:
            found.setdefault(p.pid, dict(pid=p.pid, command=cmd, owner='detached run computation'))
    return list(found.values())


def figure_checks():
    # Notebook provenance can enumerate thousands of source task states.
    csv.field_size_limit(2**30)
    with (ROOT / 'figure_manifest.csv').open() as handle:
        rows = list(csv.DictReader(handle))
    paths = [row['path'] for row in rows]
    assert rows and len(paths) == len(set(paths)), 'Duplicate figure attribution'
    for row in rows:
        path = Path(row['path'])
        assert row['status'] == 'success' and path.is_file()
        assert row['producer_identity'] and row['inputs']
        assert hashlib.sha256(path.read_bytes()).hexdigest() == row['sha256']
        module = row['python_or_R_module']
        source = REPO / 'src' / (module.replace('.', '/') + '.py') if module.startswith('tracecb_reports.') else REPO / module
        assert source.is_file(), module
    return dict(status='passed',unique_figures=len(rows),all_file_hashes_verified=True)


def main(final=False):
    tests = ROOT / 'provenance/tests_tissue_ld_fix.log'
    tested = tests.exists() and '111 passed' in tests.read_text()
    tracked = subprocess.check_output(['git', 'ls-files', 'tests'], cwd=REPO, text=True).splitlines()
    tested = tested and all('tests/' + name in tracked for name in [
        'test_fixed_intercept_se.py', 'test_ldsc_audit.py', 'test_gmm_audit.py',
        'test_gene_fallback.py', 'test_simulation_tissue_ld.py'])
    simulations = all(complete('provenance/simulation/' + name) for name in [
        'small_window_validation.json', 'chr22_validation.json', 'paired_validation.json',
        'mashr_validation.json', 'mashr_mc_validation.json', 'tissue_ld_stage_validation.json',
        'figure_validation.json'])
    simulations = simulations and read('provenance/simulation/mashr_shard_validation.json', {}).get('status') == 'passed'
    real = complete('provenance/real_full_validation.json')
    downstream = all(complete('provenance/' + name) for name in [
        'coloc_full_validation.json', 'esnp_full_validation.json', 'enrichment_full_validation.json'])
    with (ROOT / 'manuscript_figure_manifest.csv').open() as h:
        paper = list(csv.DictReader(h))
    paper_ok = paper and all(x['status'] in ['success', 'not_applicable', 'excluded', 'utility'] for x in paper)
    downstream = bool(downstream and paper_ok)
    plot_main, notebooks, nb_records = notebook_checks()
    figures = figure_checks() if final else {'status':'pending_final_inventory'}
    reviews = read('provenance/visual_review.json', {}).get('reviews', [])
    reviewed_categories = set()
    for review in reviews:
        if review.get('category') and review.get('status') == 'passed':
            path = Path(review['path'])
            if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == review.get('sha256'):
                reviewed_categories.add(review['category'])
    visual = {'core', 'simulations', 'real_data', 'replication', 'enrichment'} <= reviewed_categories
    sample_path = ROOT / 'control/resources/samples.jsonl'
    samples = [json.loads(line) for line in sample_path.read_text().splitlines() if line]
    resource = dict(samples=len(samples), peak_reserved_cpus=max(s['reserved_cpus'] for s in samples),
                    peak_affinity=max(s['affinity'] for s in samples),
                    peak_memory_fraction=max(s['host_memory_used'] / s['effective_memory_limit'] for s in samples),
                    minimum_disk_free_gib=min(s['disk_free'] / 2**30 for s in samples))
    limits = (resource['peak_reserved_cpus'] <= 440 and resource['peak_affinity'] <= 460
              and resource['peak_memory_fraction'] <= .9 and resource['minimum_disk_free_gib'] >= 200)
    active = live_jobs()
    with (ROOT / 'job_manifest.csv').open() as h:
        jobs = list(csv.DictReader(h))
    selected = {'EAS_eQTLGen', 'EAS_GTEx', 'AFR_eQTLGen'}
    scopes = set(j['cohort'] for j in jobs if j['category'] == 'real_data') == selected
    enrichment = [j for j in jobs if j['category'] in ['enrichment', 'sldsc_ldscore', 'sldsc_h2']]
    scopes = scopes and enrichment and all(j['cohort'] == 'EAS_eQTLGen' for j in enrichment)
    scopes = bool(scopes and complete('provenance/identity_full_validation.json'))
    flags = dict(core_tests_passed=bool(tested), all_simulations_verified=simulations,
                 all_real_data_verified=real, downstream_verified=downstream,
                 python_plot_main_verified=plot_main, notebooks_executed=notebooks,
                 resource_limits_verified=limits, no_running_jobs=not active, scope_verified=scopes)
    data = dict(status='complete' if final and all(flags.values()) else 'in_progress', **flags,
                checked_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()),
                core_tests={'passed': 111 if tested else None, 'log': str(tests.relative_to(ROOT))},
                real_data_evidence=read('provenance/real_full_validation.json', {}),
                simulation_evidence={name: read('provenance/simulation/' + name, {}) for name in [
                    'small_window_validation.json', 'chr22_validation.json', 'tissue_ld_stage_validation.json']},
                resource_evidence=resource, notebooks=nb_records, active_jobs=active,
                figure_evidence=figures,
                code_revision=subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=REPO, text=True).strip(),
                worktree_status=subprocess.check_output(['git', 'status', '--short'], cwd=REPO, text=True),
                evidence_paths=['provenance/identity_full_validation.json', 'provenance/coloc_full_validation.json',
                                'provenance/esnp_full_validation.json', 'provenance/enrichment_full_validation.json',
                                'provenance/simulation/figure_validation.json', 'provenance/visual_review.json'])
    if final:
        assert all(flags.values()), {k: v for k, v in flags.items() if not v}
        assert visual, reviewed_categories
        assert (ROOT / 'REPORT.md').stat().st_size > 1000
    data['visual_categories_reviewed'] = sorted(reviewed_categories)
    atomic(ROOT / 'validation.json', data)
    print(json.dumps({'status': data['status'], **flags, 'active_jobs': len(active)}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--final', action='store_true')
    main(parser.parse_args().final)
