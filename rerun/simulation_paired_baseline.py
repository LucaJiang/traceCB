"""Matched historical-formula controls; all simulation draws use current frozen code."""
import ast,concurrent.futures,json,multiprocessing,pathlib,sys
from simulation_worker import ROOT,run_job
import traceCB.ldsc as ldsc
import numpy as np
source=(ROOT/'provenance/simulation/ldsc_legacy_snapshot.py').read_text()
node=next(n for n in ast.parse(source).body if isinstance(n,ast.FunctionDef) and n.name=='regression')
ns={'np':np};exec(compile(ast.Module(body=[node],type_ignores=[]),'baseline_6248606_regression','exec'),ns)
ldsc.regression=ns['regression']

def main():
 plan=json.loads((ROOT/'provenance/simulation/plan.json').read_text());selected=[]
 for name in ['nt_n2_propt','h2sq_gc_propt','n1_pcausal_propt','alpha_h2sq_pcausal_propt']:
  estimated=[j for j in plan['jobs'] if j['suite']=='main' and j['argv'][j['argv'].index('--runname')+1]==name and '--estimate_omega' in j['argv']]
  true=[j for j in plan['jobs'] if j['suite']=='main' and j['argv'][j['argv'].index('--runname')+1]==name and '--estimate_omega' not in j['argv']]
  for j in estimated[:5]+true[:1]:
   j=dict(j,argv=j['argv'].copy(),corrected_job_id=j['id'],id='paired_old_'+j['id'],suite='paired_legacy_formula')
   j['argv'][j['argv'].index('--out_dir')+1]=str(ROOT/'results/simulation/paired_legacy_formula');selected.append(j)
 (ROOT/'provenance/simulation/paired_plan.json').write_text(json.dumps(selected,indent=2))
 with concurrent.futures.ProcessPoolExecutor(max_workers=8,mp_context=multiprocessing.get_context('spawn')) as pool:
  for state in pool.map(run_job,selected):print(state['id'],state['status'],flush=True)
if __name__=='__main__':main()
