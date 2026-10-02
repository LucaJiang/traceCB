"""Consolidate expected jobs and artifact provenance without hiding pending work."""
import argparse,collections,csv,hashlib,json,sys,time
from pathlib import Path
from config import ROOT,REPO
from identity import atomic,digest,input_identity

def read(path,default=None):
    return json.loads(path.read_text()) if path.exists() else default

def csv_write(path,rows,fields=None):
    fields=fields or sorted(set().union(*(r.keys() for r in rows)))
    temp=path.with_suffix('.csv.tmp')
    with temp.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader()
        for row in rows:w.writerow({k:json.dumps(v,ensure_ascii=False) if isinstance(v,(dict,list)) else v for k,v in row.items()})
    temp.replace(path)

def option(command,name,default=''):
    return command[command.index(name)+1] if name in command else default

def main():
    rows={};base_input=input_identity()
    freezes={kind:read(ROOT/'provenance'/name) for kind,name in [('simulation','core_freeze.json'),('small_simulation','small_core_freeze.json'),('real_data','real_core_freeze.json')]}
    def add(job,statepath,category,source_kind=None):
        task=job.get('task_id',job.get('id'));state=read(statepath,{})
        cmd=job.get('command',job.get('argv',state.get('command',[])))
        measured=read(ROOT/'control/external'/f'{task}.json',{})
        combined={**state,**measured}
        # Wrapper success alone cannot override a failed post-computation check.
        status=state.get('status',measured.get('status',job.get('status','pending')))
        if status=='pending' and measured.get('status'):status=measured['status']
        freeze=freezes.get(source_kind,{})
        outputs=job.get('output',job.get('artifact_path',state.get('artifacts','')))
        if not outputs and '--out_dir' in cmd:outputs=option(cmd,'--out_dir')
        seed=job.get('seed',option(cmd,'--seed','20260429 (driver default)' if category=='chr22' else 'not applicable'))
        row=dict(task_id=task,category=category,cohort=job.get('cohort',state.get('cohort','')),study=job.get('study',''),status=status,
                 command=cmd,config_hash=digest(job),producer_identity=combined.get('identity',''),
                 source_commit=freeze.get('commit',''),source_hash=freeze.get('source_hash',state.get('source_sha256','')),
                 input_manifest_hash=base_input,input_manifest=job.get('inputs',job.get('input',str(ROOT/'provenance/real_input_manifest.json') if source_kind=='real_data' else str(ROOT/'provenance/simulation_input_manifest.json') if source_kind in ['simulation','small_simulation'] else '')),
                 seed=seed,replicate=job.get('rep',''),attempt=combined.get('attempt',''),pid=combined.get('pid',''),
                 wall_seconds=combined.get('elapsed_seconds',''),cpu_seconds=combined.get('cpu_seconds',''),
                 peak_rss_kib=combined.get('max_rss_kib',combined.get('max_rss_kb','')),output=outputs,
                 log=state.get('log',''),state_path=str(statepath),error=state.get('error',state.get('blocker','')),
                 resource_accounting='Task CPU is inclusive of subprocesses; parent workflow rows must not be added again to child task CPU.')
        if category=='paired_legacy_formula':
            p=ROOT/'provenance/simulation/ldsc_legacy_snapshot.py';row['formula_override_hash']=hashlib.sha256(p.read_bytes()).hexdigest()
        if category.startswith('sldsc_'):
            base=ROOT/'results/enrichment/EAS_eQTLGen/sldsc_gsea_eur_fixed_se'
            row['input_manifest']=[str(base/'metadata/annotation_manifest.tsv'),str(base/'metadata/trait_manifest.tsv'),str(base/'reference/reference_manifest.tsv')]
            if cmd:
                row['explicit_inputs']={arg:option(cmd,arg) for arg in ['--bfile','--annot','--print-snps','--h2','--ref-ld-chr','--w-ld-chr','--frqfile-chr'] if arg in cmd}
            row['reference_code_manifest']=str(ROOT/'provenance/environment_versions.json')
        if category in ['coloc','manuscript','enrichment','sldsc_ldscore','sldsc_h2']:
            parents=[v for v in rows.values() if v['category']=='real_data' and v['cohort']==row['cohort'] and (not row['study'] or v['study']==row['study'])]
            row['dependency_tasks']=[p['task_id'] for p in parents]
            row['dependency_identity']=digest([(p['task_id'],p['producer_identity']) for p in parents])
        rows[task]=row

    for j in read(ROOT/'provenance/real_jobs.json',[]):add(j,Path(j['output'])/'job_state.json','real_data','real_data')
    for j in read(ROOT/'provenance/simulation/plan.json',{'jobs':[]})['jobs']:add(j,ROOT/'provenance/simulation/jobs'/f'{j["id"]}.json',j['suite'],'small_simulation')
    for j in read(ROOT/'provenance/simulation/chr22_plan.json',[]):
        j=dict(j,artifact_path=str(ROOT/'results/simulation/chr22/parts'/j['id']))
        add(j,ROOT/'provenance/simulation/chr22_jobs'/f'{j["id"]}.json','chr22','simulation')
    for j in read(ROOT/'provenance/simulation/paired_plan.json',[]):add(j,ROOT/'provenance/simulation/jobs'/f'{j["id"]}.json','paired_legacy_formula','small_simulation')
    for j in read(ROOT/'provenance/downstream_jobs.json',[]):add(j,ROOT/'control/downstream'/f'{j["task_id"]}.json',j['category'])
    for j in read(ROOT/'provenance/simulation/mashr_jobs.json',[]):add(j,ROOT/'control/external'/f'{j["id"]}.json','mashr_fit')
    with (REPO/'src/enrichment/config/annotation_definition_checksums.tsv').open() as f:annotations=[x['AnnotID'] for x in csv.DictReader(f,delimiter='\t')]
    with (REPO/'src/enrichment/config/traits.tsv').open() as f:traits=[x['Trait'] for x in csv.DictReader(f,delimiter='\t')]
    for a in annotations:
        for chrom in range(1,23):
            task=f'sldsc_l2_{a}_chr{chrom}';p=ROOT/'control/external'/f'{task}.json'
            add(dict(task_id=task,cohort='EAS_eQTLGen'),p,'sldsc_ldscore')
        for trait in traits:
            task=f'sldsc_h2_{a}_{trait}';p=ROOT/'control/external'/f'{task}.json'
            add(dict(task_id=task,cohort='EAS_eQTLGen'),p,'sldsc_h2')
    for directory in ['figures','enrichment','external']:
        for p in (ROOT/'control'/directory).glob('*.json'):
            s=read(p)
            if s.get('task_id') not in rows:add(s,p,s.get('category','auxiliary_computation'))
    csv_write(ROOT/'job_manifest.csv',list(rows.values()))
    coverage=collections.defaultdict(collections.Counter)
    for row in rows.values():coverage[row['category']][row['status']]+=1
    atomic(ROOT/'provenance/job_manifest_summary.json',dict(updated=time.time(),rows=len(rows),categories={k:dict(v) for k,v in coverage.items()},note='Expected grids include unstarted tasks. Missing process measurements are blank, not inferred. Separate immutable freezes cover chr22, real-data invalid-fit recovery, and corrected small-window within-population tissue LD.'))
    figures=[]
    def figure(artifact,category,module,inputs,identity,status='success'):
        p=Path(artifact)
        if p.suffix.lower() not in ['.png','.pdf','.svg','.jpg','.jpeg']:return
        figures.append(dict(category=category,status=status if p.exists() else 'missing',path=str(p),python_or_R_module=module,inputs=inputs,producer_identity=identity,sha256=hashlib.sha256(p.read_bytes()).hexdigest() if p.exists() else ''))
    for p in (ROOT/'control/figures').glob('*.json'):
        s=read(p)
        for a in s.get('validated_images',[]):figure(a,s['cohort'],s['script'],s.get('inputs',{}),s.get('source_sha256',''),s['status'])
    for s in read(ROOT/'provenance/simulation/figure_state.json',[]):
        for a in s.get('artifacts',[]):figure(a,'simulation/'+s['suite'],s['argv'][0],s['argv'],s.get('source_sha256',''),s['status'])
    for p in (ROOT/'results/figures/notebooks').glob('*/manifest.json'):
        s=read(p)
        for a in s['figures']:figure(a['path'],'notebook/'+s['category'],'tracecb_reports.'+('replication' if s['category']=='replication_coloc' else s['category']),s['inputs'],s['input_identity'])
    # Supplemental enrichment plots are generated by explicit numbered Python entry points.
    for dirname,module in [('sldsc_gsea_eur_fixed_se/visualization','src/enrichment/09_visualize_results.py'),('ora/significant_pathways','src/enrichment/ora_significant_pathways.py')]:
        for p in (ROOT/'results/enrichment/EAS_eQTLGen'/dirname).glob('*'):
            figure(p,'enrichment/EAS_eQTLGen',module,str(ROOT/'results/enrichment/EAS_eQTLGen/metadata'),hashlib.sha256((REPO/module).read_bytes()).hexdigest())
    csv_write(ROOT/'figure_manifest.csv',figures,fields=['category','status','path','python_or_R_module','inputs','producer_identity','sha256'])
    print(json.dumps(dict(jobs=len(rows),figures=len(figures),counts={k:dict(v) for k,v in coverage.items()})),flush=True)

if __name__=='__main__':main()
