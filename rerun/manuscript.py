"""Execute supplied manuscript entry points and validate produced artifacts."""
from __future__ import annotations
import argparse
import csv
import fcntl
import datetime
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import traceback
from concurrent.futures import ThreadPoolExecutor
from config import ROOT, REPO, R_BIN, environment

COHORTS=['EAS_eQTLGen','EAS_GTEx','AFR_eQTLGen']
BASIC=['utils','runtime_comparison','case_study','correlation_density','combine_case_study',
       'combine_correlation_density','egene_counts','egene_overlap','effective_sample_size_ratio',
       'effective_sample_size_violin','afr_effective_sample_size','oasis_pathway_egenes',
       'cima_pathway_replication','esnp_replication']
MIN_IMAGES={'case_study':50,'combine_case_study':10,'egene_counts':3,'egene_overlap':3,
            'effective_sample_size_ratio':2,'oasis_pathway_egenes':2,'cima_pathway_replication':2,
            'coloc_transitions':3,'locuszoom_tracks':6}


def atomic(path, data):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix('.json.tmp');tmp.write_text(json.dumps(data,indent=2)+'\n');tmp.replace(path)


def validate_image(path):
    assert path.stat().st_size>100, f'Empty figure {path}'
    if path.suffix.lower()=='.pdf':
        import pypdfium2 as pdfium
        with pdfium.PdfDocument(path) as pdf:
            assert len(pdf)>0
            for page in pdf:
                assert min(page.get_size())>0
                bitmap=page.render(scale=.25)
                assert bitmap.width and bitmap.height
    elif path.suffix.lower() in ['.png','.jpg','.jpeg']:
        from PIL import Image
        with Image.open(path) as im:im.verify()
    elif path.suffix.lower()=='.svg':
        import xml.etree.ElementTree as ET
        ET.parse(path)


def task(cohort,stem,force=False):
    identity=f'{cohort}_{stem}'
    state_path=ROOT/'control/figures'/f'{identity}.json'
    if state_path.exists() and not force:
        s=json.loads(state_path.read_text())
        if s['status']=='success':return True
    e=environment('EAS_eQTLGen' if cohort=='shared' else cohort)
    if stem.startswith('ternary'):
        e['R_LIBS']=str(ROOT/'envs/R_ternary')+':'+e['R_LIBS']
    if cohort=='shared':
        e['TRACECB_FIGURE_DIR']=str(ROOT/'results/figures/shared')
        e['TRACECB_COLOC_FIGURE_DIR']=str(ROOT/'results/figures/shared/coloc')
    output=Path(e['TRACECB_FIGURE_DIR']);output.mkdir(parents=True,exist_ok=True)
    assert output.resolve().is_relative_to(ROOT)
    path=REPO/'src/figures'/f'{stem}.py'
    cmd=[sys.executable,'-m',f'figures.{stem}']
    if not path.exists():
        path=path.with_suffix('.R');cmd=[R_BIN,str(path)]
    source_content=path.read_bytes()
    source_digest=hashlib.sha256(source_content).hexdigest()
    immutable_source=None
    if path.suffix=='.R':
        # Rscript can consume top-level expressions incrementally. Running an
        # immutable copy prevents later compatible source edits shifting its
        # open-file offset while a long plotting loop is still executing.
        immutable_source=ROOT/'provenance/figure_source_snapshots'/source_digest/path.name
        immutable_source.parent.mkdir(parents=True,exist_ok=True)
        if not immutable_source.exists():
            temporary=immutable_source.with_name(f'.{path.name}.{os.getpid()}.{time.time_ns()}.tmp')
            temporary.write_bytes(source_content);temporary.replace(immutable_source)
        assert hashlib.sha256(immutable_source.read_bytes()).hexdigest()==source_digest
        cmd=[R_BIN,str(immutable_source)]
    if stem=='esnp_replication':
        workers_file=ROOT/'control/esnp_workers.txt'
        workers=int(workers_file.read_text()) if workers_file.exists() else 4
        cmd+=['--workers',str(workers)]
        # Polars uses one process-wide pool shared by all study threads.
        e['POLARS_MAX_THREADS']='1'
    if stem=='runtime_comparison':
        rows=[]
        for p in (ROOT/'results/real_data'/cohort).glob('QTD*/GMM/chr*/job_state.json'):
            v=json.loads(p.read_text())
            assert v['status']=='success'
            rows.append(dict(study_id=p.parts[-4],chromosome=int(p.parent.name[3:]),
                             elapsed_seconds=v['elapsed_seconds'],cpu_seconds=v['cpu_seconds']))
        assert len(rows)==220
        with Path(e['TRACECB_TIMING_FILE']).open('w') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    coloc_stems={'coloc_transitions','coloc_heatmap','ternary_bcx','ternary_bbj','ternary_monocyte_all','ternary_monocyte_specific'}
    def belongs(p):
        is_locus=p.name.endswith('_manhattan_LD.pdf')
        if stem=='manhattan_locuszoom':return is_locus
        if is_locus:return False
        inside=p.is_relative_to(Path(e['TRACECB_COLOC_FIGURE_DIR']))
        return inside if stem in coloc_stems else not inside
    before={str(p):p.stat().st_mtime_ns for p in output.rglob('*') if p.is_file() and belongs(p)}
    log=ROOT/'logs/figures'/f'{identity}.log';log.parent.mkdir(exist_ok=True,parents=True)
    started=time.time()
    state=dict(task_id=identity,category='manuscript',cohort=cohort,script=str(path),command=cmd,
               status='running',log=str(log),artifacts=[],started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
               inputs={k:v for k,v in e.items() if k.startswith('TRACECB_')},
               r_libraries=e['R_LIBS'],source_sha256=source_digest,
               immutable_source=str(immutable_source) if immutable_source else None)
    try:
        with log.open('a') as f:
            cmd=[sys.executable,str(REPO/'rerun/run_external.py'),'--task',identity,'--memory-gib','24','--cpus',str(workers if stem=='esnp_replication' else 1),'--',*cmd]
            p=subprocess.Popen(cmd,cwd=REPO,env=e,stdout=f,stderr=subprocess.STDOUT)
            state['pid']=p.pid;atomic(state_path,state)
            code=p.wait()
        state['exit_code']=code
        changed=[p for p in output.rglob('*') if p.is_file() and belongs(p) and before.get(str(p))!=p.stat().st_mtime_ns]
        images=[p for p in changed if p.suffix.lower() in ['.pdf','.svg','.png']]
        state['artifacts']=[str(p) for p in changed if '_cache' not in str(p)]
        assert code==0,f'Exit code {code}; see {log}'
        if stem not in ['utils','esnp_replication']:
            assert len(images)>=MIN_IMAGES.get(stem,1),f'Expected >= {MIN_IMAGES.get(stem,1)} figures; found {len(images)}'
            for p in images:validate_image(p)
        elif stem=='utils':
            import pandas as pd
            frame=pd.read_csv(output/'all_summary.csv')
            assert len(frame)>0 and frame.QTDid.nunique()==10
        else:
            import pandas as pd
            frame=pd.read_csv(output/'esnp_replication/esnp_replication_summary.csv')
            assert len(frame)==90
        state.update(status='success',image_count=len(images),validated_images=[str(p) for p in images])
    except BaseException:
        state.update(status='failed',error=traceback.format_exc())
    state['elapsed_seconds']=time.time()-started
    atomic(state_path,state)
    print(identity,state['status'],flush=True)
    return state['status']=='success'


def _refresh():
    path=ROOT/'manuscript_figure_manifest.csv'
    if not path.exists():return
    with path.open() as f:
        reader=csv.DictReader(f);fields=reader.fieldnames;rows=list(reader)
    if 'entry_type' not in fields:fields.append('entry_type')
    states=[]
    for p in (ROOT/'control/figures').glob('*.json'):
        s=json.loads(p.read_text());states.append(s)
    by_id={s['task_id']:s for s in states}
    for row in rows:
        stem=Path(row['script']).stem
        row['entry_type']='utility' if row['status']=='utility' else 'analysis_export' if stem in ['utils','esnp_replication'] else 'figure'
        if row['figure_id'] in by_id:
            s=by_id[row['figure_id']];row['status']=s['status']
            row['artifacts']=';'.join(s.get('validated_images',s.get('artifacts',[])))
            row['inputs']=json.dumps(s['inputs'])
            row['blocker']=s.get('error','')
    tmp=path.with_suffix('.csv.tmp')
    with tmp.open('w') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
    tmp.replace(path)
    if states:
        dest=ROOT/'manuscript_job_manifest.csv'
        fields=['task_id','category','cohort','script','status','pid','command','log','elapsed_seconds','artifacts','blocker']
        with dest.with_suffix('.csv.tmp').open('w') as f:
            w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
            for s in states:
                row={k:s.get(k,'') for k in fields};row['command']=json.dumps(s['command'])
                row['artifacts']=';'.join(s['artifacts']);row['blocker']=s.get('error','');w.writerow(row)
        dest.with_suffix('.csv.tmp').replace(dest)


def refresh():
    with (ROOT/'control/figure_manifest.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        _refresh()


def cohort_ready(c):
    from identity import real_ready
    return real_ready(c)


def basic_schedule():
    # Cohorts have isolated destinations; dependencies within each cohort remain
    # sequential. A fresh driver skips all previously verified successful tasks.
    workers_file=ROOT/'control/basic_cohort_workers.txt'
    workers=int(workers_file.read_text()) if workers_file.exists() else 1
    assert 1<=workers<=len(COHORTS)
    def run_cohort(c):
        okay=True
        for s in BASIC:
            if s in ['oasis_pathway_egenes','cima_pathway_replication'] and c != 'EAS_eQTLGen':continue
            if (s=='afr_effective_sample_size' and c.startswith('EAS')) or (s=='effective_sample_size_violin' and c.startswith('AFR')):continue
            okay=task(c,s) and okay
            refresh()
        return okay
    remaining=set(COHORTS);active={};failed=[]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        while remaining or active:
            ready=[c for c in COHORTS if c in remaining and cohort_ready(c)]
            for c in ready[:max(0,workers-len(active))]:
                active[pool.submit(run_cohort,c)]=c;remaining.remove(c)
            for future,c in list(active.items()):
                if not future.done():continue
                if not future.result():failed.append(c)
                del active[future]
            time.sleep(5 if active else 30 if remaining else 0)
    if failed:
        raise RuntimeError(f'Failed manuscript tasks in cohorts: {failed}; see per-task states')


def coloc_schedule():
    remaining=set(COHORTS)
    scripts=['coloc_transitions','coloc_heatmap','ternary_bcx','ternary_bbj',
             'ternary_monocyte_all','ternary_monocyte_specific']
    while remaining:
        for c in COHORTS:
            if c not in remaining:continue
            files=list((ROOT/'control/downstream').glob(f'coloc_{c}_QTD*.json'))
            rep=ROOT/'control/downstream/coloc_external_replication.json'
            if len(files)!=170 or not all(json.loads(p.read_text())['status']=='success' for p in files):continue
            if not rep.exists() or json.loads(rep.read_text())['status']!='success':continue
            cmd=[sys.executable,str(REPO/'src/coloc/summarize_results.py'),'--input-dir',str(ROOT/'results/real_data'/c/'coloc')]
            subprocess.run(cmd,env=environment(c),check=True,cwd=REPO)
            for s in scripts:
                task(c,s);refresh()
            remaining.remove(c)
        time.sleep(30 if remaining else 0)


def replication_schedule():
    remaining=set(COHORTS)
    while remaining:
        for c in list(remaining):
            p=ROOT/'control/figures'/f'{c}_esnp_replication.json'
            if p.exists() and json.loads(p.read_text())['status']=='success':
                task(c,'esnp_replication_plot');refresh();remaining.remove(c)
        time.sleep(30 if remaining else 0)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['task','refresh','basic','coloc','replication'])
    p.add_argument('cohort',nargs='?');p.add_argument('script',nargs='?');p.add_argument('--force',action='store_true')
    a=p.parse_args()
    if a.mode=='task':
        okay=task(a.cohort,a.script,a.force);refresh();sys.exit(0 if okay else 1)
    elif a.mode=='refresh':refresh()
    elif a.mode=='basic':basic_schedule()
    elif a.mode=='coloc':coloc_schedule()
    else:replication_schedule()
