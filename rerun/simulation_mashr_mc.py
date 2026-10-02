"""Monte Carlo uncertainty for the two original mashr FSR/power settings."""
import json,pathlib,sys
ROOT=pathlib.Path('/home/wjiang49/traceCB_core_rerun_20261002')
import numpy as np,pandas as pd
from scipy.stats import t
rows=[]
base=ROOT/'results/simulation/mashr/nt_n2_propt_mashr'
for setting in sorted(p for p in base.iterdir() if p.is_dir()):
 for method in ['mashr_sc','mashr_sc_bulk']:
  counts={threshold:[] for threshold in np.arange(1,16)/100}
  for rep in range(100):
   sim=pd.read_csv(setting/f'simulation_{rep}.csv',usecols=['beta1_true'])
   fit=pd.read_csv(setting/f'{method}_{rep}.csv',usecols=['mash_lfsr_pop1sc','z1_mashr_pm'])
   assert len(sim)==len(fit)==2000
   beta=sim.beta1_true.to_numpy();nonzero=beta!=0
   lfsr=fit.mash_lfsr_pop1sc.to_numpy();estimate=fit.z1_mashr_pm.to_numpy()
   assert np.isfinite(lfsr).all() and np.isfinite(estimate).all()
   for threshold in counts:
    pred=lfsr<threshold;called=pred&nonzero;errors=called&(np.sign(estimate)!=np.sign(beta))
    counts[threshold].append([nonzero.sum(),called.sum(),errors.sum(),pred.sum()])
  for threshold,values in counts.items():
   d=np.asarray(values,dtype=float)
   for metric,num,den in [('power',d[:,1],d[:,0]),('actual_fsr_nonzero',d[:,2],d[:,1])]:
    estimate=float(num.sum()/den.sum()) if den.sum() else 0.
    se=float(np.std(num-estimate*den,ddof=1)/np.sqrt(100)/den.mean()) if den.mean() else None
    half=float(t.ppf(.975,99))*se if se is not None else None
    rows.append({'setting':setting.name,'method':method,'threshold':threshold,'metric':metric,'estimate':estimate,'numerator':int(num.sum()),'denominator':int(den.sum()),'nrep':100,'mc_se':se,'ci_low':max(0,estimate-half) if half is not None else None,'ci_high':min(1,estimate+half) if half is not None else None,'uncertainty':'replicate ratio delta method; no calls => uncertainty undefined'})
  print(setting.name,method,'complete',flush=True)
pd.DataFrame(rows).to_csv(ROOT/'results/simulation/mashr/monte_carlo_summary.csv',index=False)
(ROOT/'provenance/simulation/mashr_mc_validation.json').write_text(json.dumps({'status':'complete','settings':2,'replicates_per_setting':100,'methods':2,'thresholds':15,'rows':len(rows),'denominators':{'power':'all true nonzero target effects','actual_fsr_nonzero':'selected true nonzero target effects; matches original plot definition'},'uncertainty':'Delta method for ratio of sums using 100 independent replicate counts; does not assume SNP independence.'},indent=2))
