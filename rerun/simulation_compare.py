"""Separate historical comparisons from controls with exactly matched simulated draws."""
import concurrent.futures,json,pathlib,sys,collections,math
from simulation_validate import ROOT,REPO,argdict,match_dir,metrics
import numpy as np,pandas as pd
from scipy.stats import t

def one(oldjob):
 plan=json.loads((ROOT/'provenance/simulation/plan.json').read_text())['jobs'];newjob=next(j for j in plan if j['id']==oldjob['corrected_job_id'])
 olddir=match_dir(oldjob);newdir=match_dir(newjob);a=argdict(newjob['argv']);rows=[];stable=True;all_equal=True
 legacydir=pathlib.Path('/home/wjiang49/group/wjiang49/data/traceCB/simulation')/a['runname']/newdir.name;legacy_stable=True;legacy_files=0
 for rep in range(100):
  old=pd.read_csv(olddir/f'simulation_{rep}.csv');new=pd.read_csv(newdir/f'simulation_{rep}.csv')
  for c in ['causal','z1_sumstat','z2_sumstat','zt_sumstat','z_meta','z_metatissue']:
   stable=stable and np.array_equal(old[c].to_numpy(),new[c].to_numpy(),equal_nan=True)
  all_equal=all_equal and np.array_equal(old.to_numpy(),new.to_numpy(),equal_nan=True)
  kind,denom,oldm=metrics(old,a['runname']);_,_,newm=metrics(new,a['runname']);legacym={}
  f=legacydir/f'simulation_{rep}.csv'
  if f.exists():
   legacy=pd.read_csv(f);_,_,legacym=metrics(legacy,a['runname']);legacy_files+=1
   legacy_stable=legacy_stable and np.array_equal(legacy['z1_sumstat'],new['z1_sumstat'],equal_nan=True)
  for method,value in newm.items():rows.append({'rep':rep,'method':method,'new':value,'paired_old':oldm[method],'historical_legacy':legacym.get(method,np.nan)})
 df=pd.DataFrame(rows);summary=[]
 for method,g in df.groupby('method'):
  delta=g.new-g.paired_old;se=float(delta.std(ddof=1)/10);half=float(t.ppf(.975,99))*se
  summary.append({'corrected_job_id':newjob['id'],'runname':a['runname'],'setting':newdir.name,'omega':'estimated' if 'estimate_omega' in a else 'true','metric':kind,'denominator':denom,'method':method,'nrep':100,'corrected_mean':g.new.mean(),'paired_legacy_formula_mean':g.paired_old.mean(),'paired_delta':delta.mean(),'paired_delta_mc_se':se,'paired_delta_ci_low':delta.mean()-half,'paired_delta_ci_high':delta.mean()+half,'historical_legacy_mean':g.historical_legacy.mean(),'historical_files':legacy_files,'historical_draws_identical':legacy_stable if legacy_files else None})
 state={'id':newjob['id'],'draws_exactly_equal':stable,'all_columns_exactly_equal':all_equal,'true_omega':'estimate_omega' not in a,'historical_draws_equal':legacy_stable if legacy_files else None}
 assert stable,state
 if state['true_omega']:assert all_equal,state
 return state,summary

def main():
 jobs=json.loads((ROOT/'provenance/simulation/paired_plan.json').read_text());states=[];rows=[]
 with concurrent.futures.ProcessPoolExecutor(max_workers=4) as p:
  for state,metrics_rows in p.map(one,jobs):states.append(state);rows+=metrics_rows;print(state,flush=True)
 pd.DataFrame(rows).to_csv(ROOT/'results/simulation/paired_formula_comparison.csv',index=False)
 result={'status':'complete','settings':len(states),'states':states,'interpretation':'Only paired_formula comparison isolates the fixed-intercept SE correction; historical outputs can reflect earlier generator/noise changes.'}
 (ROOT/'provenance/simulation/paired_validation.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
