"""Execute each notebook after its independent final-data checks are complete."""
import csv,json,subprocess,sys,time
from config import ROOT,REPO
from identity import atomic

def complete(relative):
    p=ROOT/relative
    return p.exists() and json.loads(p.read_text()).get('status')=='complete'

def ready(category):
    checks={
      'real_data':['provenance/real_full_validation.json'],
      'replication':['provenance/esnp_full_validation.json','provenance/coloc_full_validation.json'],
      'enrichment':['provenance/enrichment_full_validation.json'],
      'simulations':['provenance/simulation/small_window_validation.json','provenance/simulation/chr22_validation.json','provenance/simulation/paired_validation.json','provenance/simulation/mashr_mc_validation.json','provenance/simulation/tissue_ld_stage_validation.json'],
    }
    return all(complete(p) for p in checks[category])

def main():
    pending=['real_data','replication','enrichment','simulations']
    while pending:
        for category in pending[:]:
            if not ready(category):continue
            subprocess.run([sys.executable,str(REPO/'rerun/execute_notebooks.py'),'--categories',category],cwd=REPO,check=True)
            pending.remove(category)
        atomic(ROOT/'control/notebook_schedule.json',dict(status='waiting' if pending else 'categories_executed',pending=pending,updated=time.time()))
        if pending:time.sleep(30)
    # Core overview is executed last, after all formal figure entry points.
    while True:
        p=ROOT/'manuscript_figure_manifest.csv';f=ROOT/'provenance/simulation/figure_state.json'
        with p.open() as h:paper=list(csv.DictReader(h))
        sims=json.loads(f.read_text()) if f.exists() else []
        if paper and sims and all(s['status'] in ['success','not_applicable','excluded','utility'] for s in paper) and all(s['status'] in ['success','not_applicable'] for s in sims):break
        time.sleep(30)
    subprocess.run([sys.executable,str(REPO/'rerun/simulation_artifacts.py')],cwd=REPO,check=True)
    subprocess.run([sys.executable,str(REPO/'rerun/execute_notebooks.py'),'--categories','core'],cwd=REPO,check=True)
    atomic(ROOT/'control/notebook_schedule.json',dict(status='complete',pending=[],updated=time.time()))

if __name__=='__main__':main()
