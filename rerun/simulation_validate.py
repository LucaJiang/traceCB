"""Validate every configured setting/replicate and quantify Monte Carlo uncertainty."""
import argparse,collections,concurrent.futures,csv,json,math,os,pathlib,re,sys,time
REPO=pathlib.Path(__file__).resolve().parents[1];ROOT=pathlib.Path('/home/wjiang49/traceCB_core_rerun_20261002')
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
os.environ['MPLCONFIGDIR']=str(ROOT/'cache/simulation/matplotlib')
sys.path[:0]=[str(REPO/'src/simulation')]
import numpy as np,pandas as pd
from scipy.stats import norm,t
from plot_results import parse_result_folder
ALIASES={'gmm_propt_mode':'gmmproptmode','gmm_propt_mode_scale':'gmmproptmodescale','gmm_propt_normal_var':'gmmproptnormalvar','causal_partition_mode':'causalpartition','null_region_prop':'nullregionprop','causal_overlap':'causaloverlap'}

def argdict(argv):
 result={};i=1
 while i<len(argv):
  key=argv[i][2:];i+=1;vals=[]
  while i<len(argv) and not argv[i].startswith('--'):vals.append(argv[i]);i+=1
  result[key]=vals[0] if len(vals)==1 else vals
 return result

def match_dir(job):
 a=argdict(job['argv']);base=pathlib.Path(a['out_dir'])/a['runname']
 if job['suite']=='masked-omega':return base
 candidates=[]
 for p in base.iterdir():
  if not p.is_dir():continue
  pars=parse_result_folder(p.name);okay=True
  if job['suite']!='mashr' and pars.get('omega')!=('estimate_omega' not in a):continue
  for k,v in a.items():
   dest=ALIASES.get(k,k)
   if k=='nt' and job['suite']=='tracecb2':
    if any(float(pars.get(x,-1))!=float(v) for x in ['nt1','nt2']):okay=False
   elif dest in pars:
    try:equal=float(pars[dest])==float(v)
    except (TypeError,ValueError):equal=str(pars[dest])==str(v)
    if not equal:okay=False
   elif k=='gmm_propt_mode' and v!='exact':okay=False
  if okay:candidates.append(p)
 if len(candidates)!=1:raise ValueError(f"{job['id']}: expected one output setting, found {len(candidates)}")
 return candidates[0]

def ci(values):
 v=np.asarray(values,dtype=float);n=len(v);mean=float(v.mean());se=float(v.std(ddof=1)/np.sqrt(n)) if n>1 else np.nan
 half=float(t.ppf(.975,n-1))*se
 return {'mean':mean,'mc_se':se,'ci_low':max(0,mean-half),'ci_high':min(1,mean+half),'nrep':n}

def metrics(df,runname):
 if runname.startswith('alpha_a'):
  mask=df['region_a'].to_numpy()==1;kind='alpha_a';denom=int(mask.sum())
 elif 'alpha' in runname:
  mask=np.ones(len(df),dtype=bool);kind='alpha';denom=len(df)
 else:
  mask=df.causal.to_numpy()==1;kind='power';denom=int(mask.sum())
 cols=[c for c in ['z1_sumstat','z1_cross','z1_tissue','z1_tracecb2','z_meta','z_metatissue'] if c in df]
 return kind,denom,{c:float(np.mean(np.abs(df[c].to_numpy()[mask])>norm.isf(.025))) if denom else np.nan for c in cols}

def validate_one(job):
 state={'id':job['id'],'suite':job['suite'],'status':'success'};records=[];t0=time.time()
 try:
  a=argdict(job['argv']);p=match_dir(job);state['output']=str(p);state['nrep']=int(a['nrep']);state['nsnp']=int(a['nsnp'])
  prior=ROOT/'results/comparisons/pre_tissue_ld_fix'/p.relative_to(ROOT/'results/simulation')
  compare_prior=prior.exists()
  state['compared_pre_tissue_ld_stage']=compare_prior
  state['unchanged_native_and_tracec']=True
  state['all_statistic_columns_equal']=True
  if job['suite']=='masked-omega':
   d=pd.read_csv(p/'replicate_metrics.csv');assert set(d.rep)==set(range(100));assert len(d)==600
   assert not d.duplicated(['rep','method']).any()
   assert np.isfinite(d[['power','alpha']]).all().all()
   if compare_prior:
    old=pd.read_csv(prior/'replicate_metrics.csv').sort_values(['rep','method']).reset_index(drop=True)
    current=d.sort_values(['rep','method']).reset_index(drop=True)
    stable=current.method.isin(['original_pop1','original_pop2','traceC_original'])
    assert np.array_equal(current.loc[stable,['power','alpha']],old.loc[stable,['power','alpha']])
    state['all_statistic_columns_equal']=bool(np.array_equal(current[['power','alpha']],old[['power','alpha']]))
   for method,g in d.groupby('method'):
    records.append({'job_id':job['id'],'suite':job['suite'],'runname':a['runname'],'method':method,'metric':'alpha','denominator_per_rep':int(a['nsnp'])-round(float(a['pcausal'])*int(a['nsnp'])),'omega':'estimated',**ci(g.alpha)})
    labeled=round(float(a['pcausal'])*int(a['nsnp']));total=int(a['nsnp'])
    records.append({'job_id':job['id'],'suite':job['suite'],'runname':a['runname'],'method':method,'metric':'rejection_causal_labeled','denominator_per_rep':labeled,'omega':'estimated',**ci(g.power)})
    records.append({'job_id':job['id'],'suite':job['suite'],'runname':a['runname'],'method':method,'metric':'rejection_all_snps','denominator_per_rep':total,'omega':'estimated',**ci((g.power*labeled+g.alpha*(total-labeled))/total)})
   state['files']=2;state['rows']=len(d)
  else:
   files=sorted(p.glob('simulation_*.csv'));reps={int(f.stem.split('_')[-1]) for f in files};assert reps==set(range(int(a['nrep']))),(len(reps),a['nrep'])
   rates=collections.defaultdict(list);denoms=[];state['files']=len(files);state['rows']=0;state['nonfinite_z']=0
   for f in files:
    df=pd.read_csv(f);assert len(df)==int(a['nsnp']);assert set(df.causal.unique())<={0,1};state['rows']+=len(df)
    if compare_prior:
     old=pd.read_csv(prior/f.name)
     stable=[c for c in df.columns if c not in ['z1_tissue','z2_tissue']]
     assert list(old.columns)==list(df.columns)
     assert np.array_equal(df[stable],old[stable]),(job['id'],f.name,'Unexpected non-tissue change')
     equal=np.array_equal(df.to_numpy(),old.to_numpy())
     state['all_statistic_columns_equal']=state['all_statistic_columns_equal'] and equal
     if 'estimate_omega' not in a or job['suite']=='tracecb2':
      assert equal,(job['id'],f.name,'Unaffected formula changed')
    zcols=[c for c in df if c.startswith('z')];bad=int((~np.isfinite(df[zcols].to_numpy())).sum());state['nonfinite_z']+=bad;assert not bad,(f,bad)
    if job['suite']=='mashr':continue
    kind,denom,values=metrics(df,a['runname']);denoms.append(denom)
    if kind=='alpha' and job['suite'] in ['main','tracecb2']:
     diagnostic={'job_id':job['id'],'suite':job['suite'],'omega':'estimated' if 'estimate_omega' in a else 'true','rep':int(f.stem.split('_')[-1]),'cross_output_changed':bool(np.any(df.z1_cross.to_numpy()!=df.z1_sumstat.to_numpy())),'tissue_output_changed':bool(np.any(df.z1_tissue.to_numpy()!=df.z1_cross.to_numpy())),**values}
     state.setdefault('null_output_diagnostics',[]).append(diagnostic)
    for c,v in values.items():rates[c].append(v)
   for c,v in rates.items():records.append({'job_id':job['id'],'suite':job['suite'],'runname':a['runname'],'setting':p.name,'method':c,'metric':kind,'denominator_per_rep':min(denoms),'omega':'estimated' if 'estimate_omega' in a else 'true',**ci(v)})
 except BaseException as e:state['status']='failed';state['error']=repr(e)
 state['elapsed_seconds']=time.time()-t0
 return state,records

def main():
 parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=8);args=parser.parse_args()
 jobs=json.loads((ROOT/'provenance/simulation/plan.json').read_text())['jobs'];states=[];records=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
  for state,rows in pool.map(validate_one,jobs):
   states.append(state);records+=rows
   if len(states)%20==0:print(len(states),collections.Counter(s['status'] for s in states),flush=True)
 diagnostics=[row for state in states for row in state.pop('null_output_diagnostics',[])]
 pd.DataFrame(diagnostics).to_csv(ROOT/'results/simulation/null_output_diagnostics.csv',index=False)
 pd.DataFrame(states).to_csv(ROOT/'provenance/simulation/validation_settings.csv',index=False)
 manifest=ROOT/'simulation_job_manifest.csv'
 with manifest.open() as h:manifest_rows=list(csv.DictReader(h))
 by_id={s['id']:s for s in states}
 for row in manifest_rows:
  s=by_id[row['id']];row.update(artifact_path=s.get('output',''),validation_status=s['status'],replicates=s.get('nrep',''),nsnp=s.get('nsnp',''),validated_rows=s.get('rows',''))
 with manifest.with_suffix('.tmp').open('w',newline='') as h:
  writer=csv.DictWriter(h,fieldnames=manifest_rows[0]);writer.writeheader();writer.writerows(manifest_rows)
 manifest.with_suffix('.tmp').replace(manifest)
 pd.DataFrame(records).to_csv(ROOT/'results/simulation/monte_carlo_summary.csv',index=False)
 prior_mc=ROOT/'results/comparisons/pre_tissue_ld_fix/monte_carlo_summary.csv'
 if prior_mc.exists():
  old=pd.read_csv(prior_mc);new=pd.DataFrame(records)
  paired=new.merge(old,on=['job_id','suite','runname','method','metric','omega'],suffixes=('_final','_pre_ld'),validate='1:1')
  assert len(paired)==len(new)==len(old)
  paired['change_after_tissue_ld_fix']=paired['mean_final']-paired['mean_pre_ld']
  paired.to_csv(ROOT/'results/simulation/tissue_ld_stage_comparison.csv',index=False)
  stage={'status':'complete' if all(s['status']=='success' for s in states) else 'failed','settings':len(states),'all_settings_compared':all(s.get('compared_pre_tissue_ld_stage',False) for s in states),'all_native_and_tracec_exact':all(s['status']=='success' and s.get('unchanged_native_and_tracec',False) for s in states),'settings_with_tissue_changes':sum(not s.get('all_statistic_columns_equal',True) for s in states),'unchanged_expected':'Every raw CSV column in all true-omega and traceCB2 settings; every non-tissue Z/statistic column in other settings; masked original/traceC rate columns.'}
  (ROOT/'provenance/simulation/tissue_ld_stage_validation.json').write_text(json.dumps(stage,indent=2))
 result={'status':'complete' if all(s['status']=='success' for s in states) else 'failed','expected_settings':606,'expected_replicates':60600,'counts':dict(collections.Counter(s['status'] for s in states)),'nan_z':sum(s.get('nonfinite_z',0) for s in states),'mc_uncertainty':'Student t 95% intervals and sample SD/sqrt(100) over independent replicate rates, not SNP-level binomial SE','denominators':'Main/traceCB² alpha: all SNPs; robustness alpha_a: region A; power: causal target SNPs; masked alpha: noncausal-labeled SNPs per its supplied metric function.'}
 (ROOT/'provenance/simulation/small_window_validation.json').write_text(json.dumps(result,indent=2));print(result)
 if result['status']!='complete':raise SystemExit(1)
if __name__=='__main__':main()
