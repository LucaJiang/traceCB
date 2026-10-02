"""Corrected locus exports and offline LD from the existing EAS reference."""
from pathlib import Path
import csv
import json
import os
import re
import subprocess
import sys
import time
import numpy as np
import pandas as pd
from scipy.stats import norm
from config import ROOT,REPO,DATA,environment
from manuscript import cohort_ready,task,refresh

REFERENCE=DATA/'1000G/1000G_EAS_EUR/EAS'
PLINK=Path('/home/wjiang49/group/wjiang49/software/plink')
PATTERN=r'c\("(ENSG\d+)", "(QTD\d+)", (\d+), "(\w+)"\)'
GENES=re.findall(PATTERN,(REPO/'src/figures/manhattan_locuszoom.R').read_text())
WIDTH={'CTSW':200000,'KCNN4':200000,'MDFIC':500000,'CTDP1':1000000}


def prepare(cohort,gwas,manifest_path=None):
    e=environment(cohort);exports=Path(e['TRACECB_LOCUS_EQTL_DIR']);ldroot=Path(e['TRACECB_LOCUS_LD_DIR'])
    exports.mkdir(parents=True,exist_ok=True);ldroot.mkdir(parents=True,exist_ok=True)
    gwas_index=pd.Index(gwas.SNP)
    rows=[]
    for gene,study,chrom,name in GENES:
        parquet=ROOT/'results/real_data'/cohort/study/f'GMM/chr{chrom}/{gene}.parquet'
        entry=dict(cohort=cohort,gene=gene,study=study,chromosome=chrom,name=name,input=str(parquet))
        if not parquet.exists():
            summary=pd.read_csv(parquet.parent/'summary.csv')
            tested=summary[summary.GENE==gene]
            assert len(tested)<=1
            assert tested.empty or not tested.RUN_GMM.fillna(False).astype(bool).any(), f'Missing expected GMM parquet: {parquet}'
            reason='Gene not present in the harmonized study input.' if tested.empty else 'Corrected GMM gate skipped this gene.'
            entry.update(status='not_applicable',reason=reason)
            rows.append(entry);continue
        frame=pd.read_parquet(parquet)
        out=exports/study/f'{gene}.csv';out.parent.mkdir(exist_ok=True);frame.to_csv(out,index=False)
        indices=gwas_index.get_indexer_for(frame.RSID.unique())
        subset=gwas.iloc[np.sort(np.unique(indices[indices>=0]))]
        merged=frame.merge(subset,left_on='RSID',right_on='SNP')
        lo,hi=merged.POS.min(),merged.POS.max()
        if hi-lo>WIDTH[name]:
            mid=(lo+hi)/2;merged=merged[(merged.POS>=mid-WIDTH[name]/2)&(merged.POS<=mid+WIDTH[name]/2)]
        merged=merged.sort_values('POS',kind='stable')
        work=ldroot/study;work.mkdir(exist_ok=True)
        snps=work/f'{gene}_snps.txt';merged.RSID.to_csv(snps,index=False,header=False)
        reference=REFERENCE/f'1000G.EAS.QC.{chrom}'
        for method in ['PVAL','TAR_SPVAL','TAR_CPVAL','TAR_TPVAL']:
            # Match the supplied R plotting floor and its first-minimum tie rule.
            target=merged.loc[merged[method].clip(lower=1e-40).idxmin(),'RSID']
            prefix=work/f'{gene}_{method}'
            cmd=[str(PLINK),'--bfile',str(reference),'--extract',str(snps),'--r2','--ld-snp',str(target),
                 '--ld-window','999999','--ld-window-kb','100000','--ld-window-r2','0','--threads','1','--out',str(prefix)]
            with prefix.with_suffix('.driver.log').open('w') as log:
                code=subprocess.call(cmd,stdout=log,stderr=subprocess.STDOUT,env=e)
            if code!=0:raise RuntimeError(f'Local LD failed: {prefix}; lead={target}; see .driver.log')
            ld=pd.read_csv(str(prefix)+'.ld',sep=r'\s+')
            ld=ld.rename(columns={'SNP_B':'RSID','R2':'r2'})[['RSID','r2']]
            if target not in set(ld.RSID):ld=pd.concat([ld,pd.DataFrame({'RSID':[target],'r2':[1.]})],ignore_index=True)
            assert ld.RSID.is_unique and ld.r2.between(0,1).all()
            ld.to_csv(str(prefix)+'.csv',index=False)
            entry[method+'_lead']=target;entry[method+'_ld_rows']=len(ld)
        entry.update(status='success',output=str(out),reference=str(reference),reference_sample_count=481)
        rows.append(entry)
    path=Path(manifest_path) if manifest_path else ROOT/'provenance'/f'locus_manifest_{cohort}.json'
    path.write_text(json.dumps(rows,indent=2)+'\n')
    return rows


if __name__=='__main__':
    gwas=None
    for cohort in ['EAS_eQTLGen','EAS_GTEx']:
        while not cohort_ready(cohort):time.sleep(30)
        if gwas is None:
            gwas=pd.read_csv(DATA/'traceCB/coloc/bcx/bcx_mon_GWAS.csv')
            gwas['PVAL']=2*norm.sf(gwas.Z.abs())
        prepare(cohort,gwas)
        task(cohort,'manhattan_locuszoom')
        refresh()
