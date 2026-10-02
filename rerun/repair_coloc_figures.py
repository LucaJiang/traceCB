"""Retry failed cohort-specific rendering after the old driver finishes that cohort."""
import concurrent.futures,json,time
from config import ROOT
from manuscript import task,refresh

STEMS=['coloc_transitions','coloc_heatmap','ternary_bcx','ternary_bbj','ternary_monocyte_all','ternary_monocyte_specific']
def one(cohort):
    paths=[ROOT/'control/figures'/f'{cohort}_{s}.json' for s in STEMS]
    while not all(p.exists() and json.loads(p.read_text())['status'] in ['success','failed'] for p in paths):time.sleep(10)
    for stem in STEMS:
        if not task(cohort,stem):raise RuntimeError(f'{cohort}_{stem}')
        refresh()
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(one,['EAS_GTEx','AFR_eQTLGen']))
