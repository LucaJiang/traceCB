"""Reuse unchanged external preprocessing, never cohort discoveries/intersections."""
import ast
import hashlib
import json
import shutil
from pathlib import Path
from config import ROOT, REPO
from identity import atomic

REFERENCE = Path('/home/wjiang49/traceCB_rerun_fixed_se_20260928')


def cache_code(path):
    tree = ast.parse(path.read_text())
    stop = next(i for i, node in enumerate(tree.body)
                if isinstance(node, ast.FunctionDef) and node.name == 'expected_counts')
    return [ast.dump(node, include_attributes=False) for node in tree.body[:stop]]


def check_sources(value):
    if not isinstance(value, dict):
        return
    if 'source' in value:
        source = Path(value['source'])
        stat = source.stat()
        assert stat.st_size == value['source_size'], source
        assert stat.st_mtime_ns == value['source_mtime_ns'], source
    for child in value.values():
        check_sources(child)


def main(cohort='EAS_eQTLGen'):
    assert cohort in ['EAS_eQTLGen', 'EAS_GTEx', 'AFR_eQTLGen']
    current = REPO / 'src/figures/esnp_replication.py'
    original = REFERENCE / 'repo/src/figures/esnp_replication.py'
    assert cache_code(current) == cache_code(original), 'Reference preprocessing changed'
    state_path = ROOT / 'control/figures' / f'{cohort}_esnp_replication.json'
    assert not state_path.exists(), 'Install only before the cohort task starts'
    source = REFERENCE / 'results/figures/EAS_eQTLGen/esnp_replication/_esnp_replication_cache'
    target = ROOT / 'results/figures' / cohort / 'esnp_replication/_esnp_replication_cache'
    assert not target.exists(), target
    names = ['gtex_b38_rsid', 'hum0343', 'CIMA_lead_cis_eqtl_all_significant',
             'CIMA_lead_cis_eqtl_rsid']
    names += [f'hum0197_{cell}_{kind}' for cell in ['Mono', 'CD4T', 'CD8T', 'B', 'NK']
              for kind in ['all_significant', 'rsid']]
    for name in names:
        check_sources(json.loads((source / f'{name}.json').read_text()))
    target.mkdir(parents=True)
    records = []
    for name in names:
        for suffix in ['.json', '.parquet']:
            old, new = source / (name + suffix), target / (name + suffix)
            # Independent copies keep refresh/write consumers away from inputs.
            shutil.copy2(old, new)
            old_hash = hashlib.file_digest(old.open('rb'), 'sha256').hexdigest()
            new_hash = hashlib.file_digest(new.open('rb'), 'sha256').hexdigest()
            assert old_hash == new_hash and not new.is_symlink()
            records.append(dict(source=str(old), output=str(new), size=new.stat().st_size,
                                sha256=new_hash, reused_external_preprocessing=True))
    atomic(ROOT / 'provenance' / f'{cohort}_reused_replication_references.json',
           dict(status='complete', preprocessing_AST_identical=True,
                raw_source_size_mtime_verified=True, cohort_statistics_reused=False,
                files=records))
    print(f'{cohort}: reused {len(names)} verified external caches; no cohort statistics reused')


if __name__ == '__main__':
    main()
