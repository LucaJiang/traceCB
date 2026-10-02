"""Three-cohort gene counts, SE/gate changes and effective sample-size summaries."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from .common import setup,finish,require,COHORTS,COLORS


def load_summaries(base,cohort):
    frames=[];paths=sorted((Path(base)/cohort).glob('QTD*/GMM/chr*/summary.csv'))
    if len(paths)!=220:raise ValueError(f'{cohort}: expected 220 chromosome summaries, found {len(paths)}')
    for p in paths:
        f=pd.read_csv(p);f['study']=p.parts[-4];f['chromosome']=int(p.parent.name[3:]);frames.append(f)
    data=pd.concat(frames,ignore_index=True);data['cohort']=cohort
    assert not data.duplicated(['study','chromosome','GENE']).any()
    return data,paths


def main(result_root,baseline_root='/home/wjiang49/group/wjiang49/data/traceCB',historical_root='/home/wjiang49/traceCB_rerun_fixed_se_20260928',**options):
    root=Path(result_root);setup();rows=[];all_final=[];se_rows=[];gate_rows=[];inputs=[]
    for cohort in COHORTS:
        stages={}
        for stage,base in [('Original',Path(baseline_root)),('SE-only reference',Path(historical_root)/'results/real_data'),('Final core',root/'results/real_data')]:
            df,paths=load_summaries(base,cohort);inputs+=paths;stages[stage]=df.set_index(['study','chromosome','GENE']).sort_index()
            for study,g in df.groupby('study'):
                for method,col in [('Original','TAR_SeSNP'),('traceC','TAR_CeSNP'),('traceCB','TAR_TeSNP')]:
                    c=g[col].fillna(g.TAR_SeSNP)
                    rows.append(dict(cohort=cohort,stage=stage,study=study,method=method,egenes=int((c>0).sum()),significant_pairs=int(c.sum()),tested_genes=int((g.NSNP>=100).sum()),gmm_genes=int(g.RUN_GMM.fillna(False).astype(bool).sum()),tissue_genes=int((g.SIGMAO>=0).sum())))
        final=stages['Final core'];old=stages['Original'];historical=stages['SE-only reference']
        assert final.index.equals(old.index) and final.index.equals(historical.index)
        all_final.append(final.reset_index())
        for column in ['H1SQSE','H2SQSE']:
            r=(final[column]/old[column]).replace([np.inf,-np.inf],np.nan).dropna()
            se_rows.append(dict(cohort=cohort,quantity=column,n=len(r),median=r.median(),q25=r.quantile(.25),q75=r.quantile(.75),min=r.min(),max=r.max()))
        for name,reference in [('Original',old),('SE-only reference',historical)]:
            for label,field in [('GMM','RUN_GMM'),('traceCB eGene','TAR_TeSNP')]:
                a=final[field].fillna(False).astype(bool) if label=='GMM' else final[field].fillna(final.TAR_SeSNP)>0
                b=reference[field].fillna(False).astype(bool) if label=='GMM' else reference[field].fillna(reference.TAR_SeSNP)>0
                gate_rows.append(dict(cohort=cohort,reference=name,quantity=label,gained=int((a&~b).sum()),lost=int((~a&b).sum()),retained=int((a&b).sum())))
    counts=pd.DataFrame(rows);combined=pd.concat(all_final,ignore_index=True);ses=pd.DataFrame(se_rows)
    aggregate=counts.groupby(['cohort','stage','method'])[['egenes','significant_pairs']].sum().reset_index()
    fig,axes=plt.subplots(2,3,figsize=(14,7.2))
    stages=['Original','SE-only reference','Final core']
    for row,(quantity,label) in enumerate([('egenes','Study–gene calls'),('significant_pairs','Significant SNP–gene pairs')]):
        for ax,cohort in zip(axes[row],COHORTS):
            for j,method in enumerate(['Original','traceC','traceCB']):
                d=aggregate[(aggregate.cohort==cohort)&(aggregate.method==method)].set_index('stage').reindex(stages)
                ax.bar(np.arange(3)+(j-1)*.25,d[quantity],width=.25,label=method,color=COLORS[method])
            ax.set(title=cohort,ylabel=label,xticks=np.arange(3),xticklabels=['Original code','Historical SE fix','Final core']);ax.tick_params(axis='x',rotation=15)
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='upper center',bbox_to_anchor=(.5,1.055),ncol=3,frameon=False)
    figures={'egene_staged_comparison':fig}
    fig,axes=plt.subplots(1,2,figsize=(11,3.6))
    for j,col in enumerate(['H1SQSE','H2SQSE']):
        d=ses[ses.quantity==col].set_index('cohort').reindex(COHORTS);axes[0].errorbar(np.arange(3)+(j-.5)*.12,d['median'],yerr=[d['median']-d.q25,d.q75-d['median']],fmt='o',capsize=5,label=col)
    axes[0].axhline(1,color='gray',ls='--');axes[0].set(xticks=np.arange(3),xticklabels=COHORTS,ylabel='Final / original LDSC SE',title='Median and interquartile range');axes[0].legend();axes[0].tick_params(axis='x',rotation=15)
    neff=[]
    for cohort in COHORTS:
        cohort_data=combined[combined.cohort==cohort]
        valid_original=np.isfinite(cohort_data.TAR_SNEFF)&(cohort_data.TAR_SNEFF>0)
        d=cohort_data[valid_original]
        for method,column in [('traceC','TAR_CNEFF'),('traceCB','TAR_TNEFF')]:
            ratio=d[column]/d.TAR_SNEFF
            keep=np.isfinite(ratio)&(ratio>0);r=ratio[keep]
            neff.append(dict(cohort=cohort,method=method,n=len(r),cohort_genes=len(cohort_data),positive_finite_original_N=int(valid_original.sum()),original_N_missing=int(cohort_data.TAR_SNEFF.isna().sum()),original_N_nonpositive=int((cohort_data.TAR_SNEFF<=0).sum()),ratio_missing=int(ratio.isna().sum()),ratio_nonpositive=int((ratio<=0).sum()),ratio_infinite=int(np.isinf(ratio).sum()),median=r.median(),q25=r.quantile(.25),q75=r.quantile(.75)))
    neff=pd.DataFrame(neff)
    for j,method in enumerate(['traceC','traceCB']):
        d=neff[neff.method==method].set_index('cohort').reindex(COHORTS);axes[1].errorbar(np.arange(3)+(j-.5)*.12,d['median'],yerr=[d['median']-d.q25,d.q75-d['median']],fmt='o',capsize=5,color=COLORS[method],label=method)
    axes[1].set(xticks=np.arange(3),xticklabels=COHORTS,ylabel='Effective N / original effective N',title='Positive finite estimates; median and IQR');axes[1].tick_params(axis='x',rotation=15);axes[1].legend()
    figures['se_and_effective_n']=fig
    invalid=combined.groupby(['cohort','LDSC_STATUS'],dropna=False).size().rename('genes').reset_index()
    return finish(root,'real_data',figures,{'counts_by_cohort':aggregate,'counts_by_study':counts,'SE_ratios':ses,'gate_transitions':pd.DataFrame(gate_rows),'effective_sample_size':neff,'fit_status':invalid},inputs)
