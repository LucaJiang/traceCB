"""Isolated, resumable real-data rerun; model calculations remain in traceCB.

Use `inventory`, `job COHORT STUDY CHR`, or `schedule --workers 32`.
Each worker validates every generated parquet and records gates, LDSC values,
resource use, and legacy comparisons. Input symlinks are read-only consumers.
"""
from __future__ import annotations
import argparse
import concurrent.futures
import csv
import datetime as dt
import fcntl
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import time
import traceback
from types import SimpleNamespace

REPO = Path(__file__).resolve().parents[1]
ROOT = Path(os.environ.get('TRACECB_RUN_ROOT', '/home/wjiang49/traceCB_core_rerun_20261002')).resolve()
SOURCE=ROOT/'cache/source_stages/production_real_1771a89/src'
if SOURCE.exists():sys.path.insert(0,str(SOURCE))
else:SOURCE=REPO/'src'
os.environ['TRACECB_SCIENCE_SOURCE_ROOT']=str(SOURCE)
LEGACY = Path('/home/wjiang49/group/wjiang49/data/traceCB')
OUT = ROOT / 'results/real_data'
LOG = ROOT / 'logs/real_data'
STUDIES = dict(zip(
    ['QTD000021','QTD000031','QTD000066','QTD000067','QTD000069',
     'QTD000073','QTD000081','QTD000115','QTD000371','QTD000372'],
    ['Monocytes','CD4+T_cells','CD8+T_cells','CD4+T_cells','Monocytes',
     'B_cells','Monocytes','NK_cells','CD4+T_cells','CD8+T_cells']))
COHORTS = ['EAS_eQTLGen','EAS_GTEx','AFR_eQTLGen']


def stamp():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def atomic_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + '.tmp')
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def safe_output(path):
    assert path.resolve().is_relative_to(ROOT), f'Unsafe output: {path}'
    path.mkdir(parents=True, exist_ok=True)


def inventory():
    jobs, inputs = [], []
    for cohort in COHORTS:
        discovered = {p.name for p in (LEGACY / cohort).glob('QTD*')}
        assert not discovered - STUDIES.keys(), f'Additional studies: {discovered - STUDIES.keys()}'
        for study, cell in STUDIES.items():
            source, target = LEGACY/cohort/study, OUT/cohort/study
            safe_output(target / 'GMM')
            # These directories are only read by run_gmm and downstream consumers.
            for name in [f'TAR_{cell}', f'AUX_{cell}', 'Tissue', 'INFO', 'LDSC', 'celltype_proportion.csv']:
                src, dst = source/name, target/name
                if src.exists():
                    if not dst.exists() and not dst.is_symlink():
                        dst.symlink_to(src.resolve(), target_is_directory=src.is_dir())
                    assert dst.resolve() == src.resolve()
            for chrom in range(1, 23):
                names = [f'TAR_{cell}/chr{chrom}.csv', f'AUX_{cell}/chr{chrom}.csv',
                         f'Tissue/chr{chrom}.csv', 'celltype_proportion.csv']
                names += [f'LDSC/LDSC_gene/TAR_AUX_std_chr{chrom}_{pop}.gz'
                          for pop in ['pop1','pop2','te']]
                missing = []
                for name in names:
                    p = source/name
                    if not p.is_file() or not p.stat().st_size:
                        missing.append(str(p))
                    else:
                        stat = p.stat()
                        inputs.append(dict(cohort=cohort, study=study, chromosome=chrom,
                                           path=str(p), resolved_path=str(p.resolve()),
                                           size=stat.st_size, mtime_ns=stat.st_mtime_ns))
                job = dict(task_id=f'{cohort}_{study}_chr{chrom}', category='real_data',
                           cohort=cohort, study=study, chromosome=chrom, cell_type=cell,
                           status='blocked' if missing else 'pending',
                           missing=missing,
                           legacy_summary=str(source/f'GMM/chr{chrom}/summary.csv'),
                           baseline_available=(source/f'GMM/chr{chrom}/summary.csv').is_file(),
                           output=str(target/f'GMM/chr{chrom}'))
                jobs.append(job)
    atomic_json(ROOT/'provenance/real_jobs.json', jobs)
    atomic_json(ROOT/'provenance/real_input_manifest.json', inputs)
    # Record any other study-root results, without treating derived legacy data as new.
    atomic_json(ROOT/'provenance/legacy_top_level.json',
                [dict(path=str(p), is_directory=p.is_dir()) for p in sorted(LEGACY.iterdir())])
    refresh_manifest(jobs)
    print(json.dumps({c: {s: sum(j['cohort']==c and j['status']==s for j in jobs)
                          for s in ['pending','blocked']} for c in COHORTS}))


def stats(summary):
    import numpy as np
    result = dict(genes=len(summary), tested_genes=int((summary.NSNP >= 100).sum()),
                  tested_pairs=int(summary.NSNP[summary.NSNP >= 100].sum()),
                  run_gmm=int(summary.RUN_GMM.fillna(False).astype(bool).sum()),
                  run_tissue=int((summary.SIGMAO >= 0).sum()))
    for label, col in [('original','TAR_SeSNP'),('traceC','TAR_CeSNP'),('traceCB','TAR_TeSNP')]:
        counts = summary[col].fillna(summary.TAR_SeSNP)
        result[label+'_egenes'] = int((counts > 0).sum())
        result[label+'_significant_pairs'] = int(counts.sum())
    result['nan_by_column'] = {k: int(v) for k,v in summary.isna().sum().items()}
    return result


def job_run(job):
    from resource_budget import lease
    memory_plan=ROOT/'control/real_memory_reservations.json'
    reservation=16
    if memory_plan.exists():
        plan=json.loads(memory_plan.read_text())
        reservation=plan['by_chromosome'].get(str(job['chromosome']),{}).get('reserve_gib',16)
    with lease(job['task_id'], memory_gib=reservation):
        return _job_run(job)


def _job_run(job):
    import numpy as np
    import pandas as pd
    import traceCB
    import traceCB.ldsc as ldsc
    import traceCB.run_gmm as runner
    import pyarrow.parquet as pq
    output = Path(job['output'])
    safe_output(output)
    assert Path(traceCB.__file__).resolve() == SOURCE/'traceCB/__init__.py'
    assert Path(ldsc.__file__).resolve() == SOURCE/'traceCB/ldsc.py'
    started, cpu = time.monotonic(), time.process_time()
    state = dict(task_id=job['task_id'], status='running', pid=os.getpid(),
                 command=sys.argv, started_utc=stamp(), source=ldsc.__file__)
    from identity import job_identity
    state['identity'] = job_identity(job)
    previous = output/'job_state.json'
    if previous.exists():
        prior=json.loads(previous.read_text())
        atomic_json(ROOT/'provenance/job_attempts'/job['task_id']/f'attempt_{prior.get("attempt",0)}.json',prior)
    state['attempt'] = 1 + (json.loads(previous.read_text()).get('attempt', 0) if previous.exists() else 0)
    atomic_json(previous, state)
    calls, kernels = [], []
    original_ldsc, original_kernel = runner.Run_Cross_LDSC, runner.run_gmm_kernel

    def capture_ldsc(*args, **kwargs):
        try:
            omega, se = original_ldsc(*args, **kwargs)
        except (ValueError, np.linalg.LinAlgError) as exc:
            calls.append((None, str(exc)))
            raise
        calls.append((omega.copy(), se.copy()))
        return omega, se

    def capture_kernel(*args, **kwargs):
        kernels.append(bool(args[1]))
        return original_kernel(*args, **kwargs)

    runner.Run_Cross_LDSC, runner.run_gmm_kernel = capture_ldsc, capture_kernel
    try:
        # Remove only this run's stale task artifacts before a new attempt.
        for stale in output.glob('*.parquet'):
            assert stale.resolve().is_relative_to(ROOT)
            stale.unlink()
        runner.main(SimpleNamespace(studyid=job['study'], celltype=job['cell_type'],
                                    main_dir=str(OUT/job['cohort'])), job['chromosome'])
        s = pd.read_csv(output/'summary.csv')
        assert len(s) and s.GENE.is_unique
        ci, ki, diagnostics = 0, 0, []
        expected_files = set()
        nan_counts = {}
        for row in s.itertuples():
            entry = dict(GENE=row.GENE, NSNP=int(row.NSNP), RUN_GMM=False, RUN_TISSUE=False)
            if row.NSNP >= 100:
                run = bool(row.RUN_GMM)
                entry['RUN_GMM'] = run
                for stage in (['main', 'tissue'] if run else ['main']):
                    omega, se = calls[ci]
                    ci += 1
                    if omega is None:
                        entry[f'{stage}_invalid_reason'] = se
                        assert row.LDSC_STATUS == f'invalid_{stage}'
                        continue
                    clipped = omega.copy()
                    clipped[0,1], _ = runner.clip_correlation(omega[0,0],omega[1,1],omega[0,1])
                    clipped[1,0] = clipped[0,1]
                    p = runner.z2p(clipped/se)
                    assert np.isfinite(omega).all() and np.isfinite(se).all()
                    for label,(i,j) in {'h1':(0,0),'h2':(1,1),'cov':(0,1)}.items():
                        entry[f'{stage}_{label}'] = float(omega[i,j])
                        entry[f'{stage}_{label}_se'] = float(se[i,j])
                        entry[f'{stage}_{label}_p'] = float(p[i,j])
                    if stage == 'main':
                        assert run == (not np.any(p >= .1))
                if run:
                    entry['RUN_TISSUE'] = kernels[ki]
                    ki += 1
                    expected_files.add(f'{row.GENE}.parquet')
                    table = pq.read_table(output/f'{row.GENE}.parquet')
                    assert table.num_rows == row.NSNP
                    frame = table.to_pandas()
                    assert frame.RSID.is_unique
                    for col in frame.select_dtypes('number'):
                        nans = int(frame[col].isna().sum())
                        nan_counts[col] = nan_counts.get(col,0)+nans
                    for method in ['S','C','T']:
                        p = frame[f'TAR_{method}PVAL'].to_numpy()
                        assert np.isfinite(p).all() and (p>=0).all() and (p<=1).all()
                        assert int((p<1e-5).sum()) == getattr(row,f'TAR_{method}eSNP')
                    assert np.isfinite(frame.select_dtypes('number').to_numpy()).all()
                    assert (frame[['TAR_CSE','TAR_TSE','AUX_CSE','AUX_TSE']]>0).all().all()
            diagnostics.append(entry)
        assert ci == len(calls) and ki == len(kernels)
        assert {p.name for p in output.glob('*.parquet')} == expected_files
        pd.DataFrame(diagnostics).to_csv(output/'ldsc_diagnostics.csv',index=False)
        new = stats(s)
        assert new['run_tissue'] == sum(kernels)
        new['invalid_main'] = int((s.LDSC_STATUS=='invalid_main').sum())
        new['invalid_tissue'] = int((s.LDSC_STATUS=='invalid_tissue').sum())
        comparison = dict(corrected=new, parquet_count=len(expected_files), parquet_nan_counts=nan_counts)
        if job['baseline_available']:
            old = pd.read_csv(job['legacy_summary'])
            comparison['legacy'] = stats(old)
            a,b = s.set_index('GENE').sort_index(), old.set_index('GENE').sort_index()
            assert a.index.equals(b.index)
            equal = {}
            for col in ['NSNP','H1SQ','H2SQ','TAR_SeSNP','AUX_SeSNP','TISSUE_SeSNP']:
                valid = a.LDSC_STATUS != 'invalid_main' if col in ['H1SQ','H2SQ'] else np.full(len(a),True)
                equal[col] = bool(np.allclose(a.loc[valid,col],b.loc[valid,col],rtol=1e-12,atol=1e-15,equal_nan=True))
                assert equal[col], f'Unexpected point/input change: {col}'
            comparison['unchanged_columns'] = equal
            for col in ['H1SQSE','H2SQSE']:
                ratios = (a[col]/b[col]).replace([np.inf,-np.inf],np.nan).dropna()
                comparison[col+'_ratio_quantiles'] = {str(q): float(v) for q,v in ratios.quantile([0,.25,.5,.75,1]).items()}
            for name,col in [('GMM','RUN_GMM'),('traceC','TAR_CeSNP'),('traceCB','TAR_TeSNP')]:
                if name=='GMM':
                    x,y=a[col].fillna(False).astype(bool),b[col].fillna(False).astype(bool)
                else:
                    x,y=a[col].fillna(a.TAR_SeSNP)>0,b[col].fillna(b.TAR_SeSNP)>0
                comparison[name+'_gained']=int((x&~y).sum())
                comparison[name+'_lost']=int((~x&y).sum())
        atomic_json(output/'comparison.json',comparison)
        state.update(status='success', finished_utc=stamp(), elapsed_seconds=time.monotonic()-started,
                     cpu_seconds=time.process_time()-cpu, max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                     output_bytes=sum(p.stat().st_size for p in output.iterdir() if p.is_file()),
                     artifacts=[str(output/'summary.csv'),str(output/'comparison.json'),str(output/'ldsc_diagnostics.csv')])
        atomic_json(output/'job_state.json',state)
        print(json.dumps(state),flush=True)
    except BaseException:
        state.update(status='failed',finished_utc=stamp(),error=traceback.format_exc(),
                     elapsed_seconds=time.monotonic()-started,
                     max_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        atomic_json(output/'job_state.json',state)
        raise


def refresh_manifest(jobs):
    rows=[]
    for j in jobs:
        row={k:j.get(k,'') for k in ['task_id','category','cohort','study','chromosome','status']}
        state=Path(j['output'])/'job_state.json'
        if state.exists():
            value=json.loads(state.read_text())
            row.update(status=value['status'],pid=value.get('pid',''),elapsed_seconds=value.get('elapsed_seconds',''),
                       max_rss_kib=value.get('max_rss_kib',''),cpu_seconds=value.get('cpu_seconds',''))
        row.update(command=f'{sys.executable} {__file__} job {j["cohort"]} {j["study"]} {j["chromosome"]}',
                   log=str(LOG/(j['task_id']+'.log')),artifacts=j['output'],blocker=';'.join(j['missing']))
        rows.append(row)
    fields=['task_id','category','cohort','study','chromosome','status','pid','elapsed_seconds','cpu_seconds','max_rss_kib','command','log','artifacts','blocker']
    path=ROOT/'real_job_manifest.csv'
    with path.with_suffix('.csv.tmp').open('w') as f:
        writer=csv.DictWriter(f,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    path.with_suffix('.csv.tmp').replace(path)
    return rows


def schedule(args,jobs):
    LOG.mkdir(parents=True,exist_ok=True)
    lock=(LOG/'scheduler.lock').open('w')
    fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    remaining, active = [], {}
    for j in jobs:
        if j['missing'] or (args.cohort and j['cohort'] not in args.cohort):continue
        path=Path(j['output'])/'job_state.json'
        if path.exists():
            old=json.loads(path.read_text())
            from identity import resumable
            if resumable(path,j):continue
            proc_path=Path('/proc')/str(old.get('pid',0))
            if old['status']=='running' and proc_path.exists() and proc_path.joinpath('stat').read_text().split()[2]!='Z':
                active[old['pid']]=(None,j)
                continue
        remaining.append(j)
    started=stamp()
    while remaining or active:
        worker_file=ROOT/'control/real_workers.txt'
        workers=int(worker_file.read_text()) if worker_file.exists() else args.workers
        for j in remaining[:max(0,workers-len(active))]:
            assert shutil.disk_usage(ROOT).free > 200*1024**3,'Disk reserve reached'
            cmd=[sys.executable,str(Path(__file__).resolve()),'job',j['cohort'],j['study'],str(j['chromosome'])]
            with (LOG/(j['task_id']+'.log')).open('a') as f:
                p=subprocess.Popen(cmd,stdout=f,stderr=subprocess.STDOUT,env=os.environ.copy(),cwd=REPO)
            active[p.pid]=(p,j)
            remaining.remove(j)
        for pid,(p,j) in list(active.items()):
            if p is not None:
                code=p.poll()
                if code is None:continue
            else:
                state=json.loads((Path(j['output'])/'job_state.json').read_text())
                if state['status']=='running':
                    proc_path=Path('/proc')/str(pid)
                    if proc_path.exists() and proc_path.joinpath('stat').read_text().split()[2]!='Z':continue
                    state.update(status='failed',error='Worker disappeared without a terminal result')
                    atomic_json(Path(j['output'])/'job_state.json',state)
                code=0 if state['status']=='success' else 1
            del active[pid]
            print(stamp(),j['task_id'],code,flush=True)
        rows=refresh_manifest(jobs)
        counts={s:sum(r['status']==s for r in rows) for s in ['pending','running','success','failed','blocked']}
        atomic_json(ROOT/'control/real_scheduler.json',dict(pid=os.getpid(),started_utc=started,
                    updated_utc=stamp(),workers=workers,remaining=len(remaining)+len(active),counts=counts))
        time.sleep(10 if active else 0)
    rows=refresh_manifest(jobs)
    if any(r['status']=='failed' for r in rows):raise SystemExit(1)


if __name__=='__main__':
    parser=argparse.ArgumentParser();sub=parser.add_subparsers(dest='mode',required=True)
    sub.add_parser('inventory');sub.add_parser('manifest')
    jp=sub.add_parser('job');jp.add_argument('cohort');jp.add_argument('study');jp.add_argument('chromosome',type=int)
    sp=sub.add_parser('schedule');sp.add_argument('--workers',type=int,default=32);sp.add_argument('--cohort',nargs='*')
    args=parser.parse_args()
    if args.mode=='inventory':inventory()
    else:
        jobs=json.loads((ROOT/'provenance/real_jobs.json').read_text())
        if args.mode=='job':
            job=next(j for j in jobs if (j['cohort'],j['study'],j['chromosome'])==(args.cohort,args.study,args.chromosome))
            assert not job['missing'];job_run(job)
        elif args.mode=='manifest':refresh_manifest(jobs)
        else:schedule(args,jobs)
