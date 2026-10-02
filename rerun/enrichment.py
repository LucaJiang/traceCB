"""Run configured EUR S-LDSC and ORA from corrected study summaries."""
from pathlib import Path
import csv
import json
import os
import subprocess
import sys
import time
import traceback
from config import ROOT,REPO,DATA,environment
from manuscript import cohort_ready,validate_image

BASE=ROOT/'results/enrichment/EAS_eQTLGen/sldsc_gsea_eur_fixed_se'
STATE=ROOT/'control/enrichment'
SCRIPTS=REPO/'src/enrichment'


def atomic(p,x):
    p.parent.mkdir(parents=True,exist_ok=True);t=p.with_suffix('.json.tmp')
    t.write_text(json.dumps(x,indent=2)+'\n');t.replace(p)


def refresh():
    rows=[json.loads(p.read_text()) for p in STATE.glob('*.json')]
    p=ROOT/'enrichment_job_manifest.csv';fields=['task_id','category','cohort','status','pid','command','log','artifacts','elapsed_seconds','blocker']
    with p.with_suffix('.csv.tmp').open('w') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
    p.with_suffix('.csv.tmp').replace(p)


def stage(name,cmd,env,artifacts):
    p=STATE/f'{name}.json'
    if p.exists() and json.loads(p.read_text())['status']=='success':return
    state=dict(task_id=name,category='enrichment',cohort=Path(env['TRACECB_STUDY_DIR']).name,status='running',command=cmd,
               artifacts=';'.join(map(str,artifacts)),log=str(ROOT/'logs'/f'{name}.log'))
    start=time.time()
    try:
        with open(state['log'],'a') as f:
            cpu=22 if name=='sldsc_03_validate' else 8 if name.startswith('ora_') else 1
            memory=128 if cpu==22 else 32
            wrapped=[sys.executable,str(REPO/'rerun/run_external.py'),'--task',name,'--memory-gib',str(memory),'--cpus',str(cpu),'--',*cmd]
            process=subprocess.Popen(wrapped,env=env,cwd=REPO,stdout=f,stderr=subprocess.STDOUT)
            state['pid']=process.pid;atomic(p,state);refresh();code=process.wait()
        assert code==0,f'Exit code {code}'
        for a in artifacts:assert a.exists() and a.stat().st_size,f'Missing artifact {a}'
        state['status']='success'
    except Exception:
        state.update(status='failed',blocker=traceback.format_exc());raise
    finally:
        state['elapsed_seconds']=time.time()-start;atomic(p,state);refresh()


def ora(cohort):
    e=environment(cohort);e['TRACECB_GMT_DIR']=str(DATA/'gsea_gmt')
    out=ROOT/'results/enrichment'/cohort/'ora/significant_pathways'
    cmd=[sys.executable,str(SCRIPTS/'ora_significant_pathways.py'),'--out-dir',str(out),'--workers','8','--top-terms-per-library','4']
    stage('ora_'+cohort,cmd,e,[out/'pathway_enrichment_results.tsv'])
    images=list(out.glob('*.pdf'))
    for p in images:validate_image(p)
    return images


def run_sldsc():
    e=environment();e.update(RESULT_DIR=str(BASE),PYTHON_BIN=sys.executable,
        STUDY_DIR=e['TRACECB_STUDY_DIR'],GWAS_ROOT=str(DATA/'EUR_GWAS/pan_ukb'),
        LDSC_DIR='/home/wjiang49/group/wjiang49/software/ldsc',SKIP_CONDA_ACTIVATE='1',MAX_JOBS='128',TRACECB_JOB_RUNNER=str(REPO/'rerun/run_external.py'),OVERWRITE='0')
    ref=BASE/'reference'
    # A separate durable download process may already be preparing these inputs.
    pstate=ROOT/'control/enrichment_reference.json'
    if pstate.exists():
        pid=json.loads(pstate.read_text())['pid']
        while Path(f'/proc/{pid}/stat').exists() and Path(f'/proc/{pid}/stat').read_text().split()[2]!='Z':time.sleep(30)
    stage('sldsc_00_reference',['bash',str(SCRIPTS/'00_prepare_eur_reference.sh')],e,[ref/'reference_manifest.tsv'])
    while not cohort_ready('EAS_eQTLGen'):time.sleep(30)
    bfile=ref/'1000G_EUR_Phase3_plink/1000G.EUR.QC.'
    stage('sldsc_02_annotations',[sys.executable,str(SCRIPTS/'02_prepare_annotations.py'),'--result-dir',str(BASE),
          '--study-dir',e['STUDY_DIR'],'--gwas-root',e['GWAS_ROOT'],'--bim-prefix',str(bfile)],e,[BASE/'metadata/annotation_manifest.tsv'])
    # The existing lock describes pre-correction eGene membership. Freeze a NEW
    # corrected definition lock; never modify or claim equality to the old lock.
    import pandas as pd
    frame=pd.read_csv(BASE/'metadata/annotation_manifest.tsv',sep='\t')
    cols=['AnnotID','InputGenes','InputIntervals','DefinitionSHA256']
    locked=ROOT/'provenance/annotation_definition_checksums_corrected.tsv'
    frame[cols].to_csv(locked,sep='\t',index=False)
    old=pd.read_csv(SCRIPTS/'config/annotation_definition_checksums.tsv',sep='\t')
    frame[cols].merge(old[cols],on='AnnotID',suffixes=('_corrected','_legacy'),how='outer').to_csv(
        ROOT/'provenance/annotation_definition_changes.tsv',sep='\t',index=False)
    stage('sldsc_03_validate',[sys.executable,str(SCRIPTS/'03_validate_eur_stack.py'),'--result-dir',str(BASE),
          '--study-dir',e['STUDY_DIR'],'--expected-definitions',str(locked),'--workers','22'],e,[BASE/'metadata/validation_summary.json'])
    stage('sldsc_04_ldscores',['bash',str(SCRIPTS/'04_compute_ldscores.sh')],e,[BASE/'metadata/annotation_prefixes.tsv'])
    filtered=ref/'1000G_Phase3_baselineLD_v2.2_exact_hm3/baselineLD.'
    stage('sldsc_05_filter',[sys.executable,str(SCRIPTS/'05_filter_baseline_to_regression_snps.py'),
          '--source-prefix',str(ref/'1000G_Phase3_baselineLD_v2.2_ldscores/baselineLD.'),'--output-prefix',str(filtered),
          '--regression-snps',str(ref/'hm3_no_MHC.list.txt'),'--custom-prefix',str(BASE/'annotations/ldscores/incremental_QTD000021_original/incremental_QTD000021_original.')],e,
          [Path(str(filtered)+'22.l2.ldscore.gz')])
    stage('sldsc_06_validate',[sys.executable,str(SCRIPTS/'06_validate_custom_ldscores.py'),'--result-dir',str(BASE)],e,[BASE/'metadata/custom_ldscore_validation.json'])
    stage('sldsc_07_h2',['bash',str(SCRIPTS/'07_run_h2.sh')],e,[BASE/'metadata/h2_jobs.tsv'])
    stage('sldsc_08_aggregate',[sys.executable,str(SCRIPTS/'08_aggregate_results.py'),'--result-dir',str(BASE)],e,
          [BASE/'results/summary/master_sldsc_gsea_results.csv'])
    stage('sldsc_09_figures',[sys.executable,str(SCRIPTS/'09_visualize_results.py'),'--result-dir',str(BASE)],e,
          [BASE/'visualization/incremental_enrichment_heatmap.pdf'])
    for p in (BASE/'visualization').glob('*'):
        if p.suffix in ['.pdf','.png']:validate_image(p)


if __name__=='__main__':
    import fcntl
    kind='ora' if len(sys.argv)>1 and sys.argv[1]=='ora' else 'sldsc'
    lock=(ROOT/'control'/f'{kind}_scheduler.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    if len(sys.argv)>1 and sys.argv[1]=='ora':
        for c in ['EAS_eQTLGen']:
            while not cohort_ready(c):time.sleep(30)
            ora(c)
    else:run_sldsc()
