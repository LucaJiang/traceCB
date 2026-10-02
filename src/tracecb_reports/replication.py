"""Replication denominators and posterior-supported colocalization calls."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from .common import setup,finish,require,COHORTS,COLORS

def main(result_root, **options):
    root=Path(result_root);setup();frames=[];inputs=[];coloc=[]
    for cohort in COHORTS:
        p=require(root/'results/figures'/cohort/'esnp_replication/esnp_replication_summary.csv');inputs.append(p)
        f=pd.read_csv(p);f['cohort']=cohort;frames.append(f)
        paths=sorted((root/'results/real_data'/cohort/'coloc').glob('*_coloc.csv'))
        assert len(paths)==170,(cohort,len(paths));inputs+=paths
        for p in paths:
            d=pd.read_csv(p);trait=p.name.split('_GTEx_')[0] if '_GTEx_' in p.name else p.name.split('_eQTLGen_')[0]
            for method,column in [('Original','p_original'),('traceC','p_traceC'),('traceCB','p_traceCB')]:
                coloc.append(dict(cohort=cohort,trait=trait,method=method,computed_loci=len(d),PP4_above_070=int((d[column]>.7).sum())))
    replication=pd.concat(frames,ignore_index=True)
    cols=['my_esnp_count','esnp_intersection_count','sign_evaluable_intersection_count','same_sign_count']
    pooled=replication.groupby(['cohort','replicate','method','replicate_variant_scope'])[cols].sum().reset_index()
    pooled['replication_rate']=pooled.esnp_intersection_count/pooled.my_esnp_count
    pooled['direction_concordance']=pooled.same_sign_count/pooled.sign_evaluable_intersection_count
    references=sorted(pooled.replicate.unique());fig,axes=plt.subplots(2,len(references),figsize=(4.5*len(references),7),squeeze=False)
    for j,reference in enumerate(references):
        for row,metric in enumerate(['replication_rate','direction_concordance']):
            ax=axes[row,j]
            for k,method in enumerate(['Original','traceC','traceCB']):
                d=pooled[(pooled.replicate==reference)&(pooled.method==method)].set_index('cohort').reindex(COHORTS)
                ax.bar(np.arange(3)+(k-1)*.25,d[metric],width=.25,label=method,color=COLORS[method])
            label='Replicated / discovered pairs' if row==0 else 'Concordant / evaluable overlaps'
            ax.set(title=reference+(' (lead-cis only)' if reference=='CIMA' else ''),xticks=np.arange(3),xticklabels=COHORTS,ylabel=label);ax.tick_params(axis='x',rotation=20)
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='upper center',bbox_to_anchor=(.5,1.045),ncol=3,frameon=False)
    figures={'replication_coverage_direction':fig};c=pd.DataFrame(coloc);by_cohort=c.groupby(['cohort','method'])[['computed_loci','PP4_above_070']].sum().reset_index()
    fig,ax=plt.subplots(figsize=(8,3.7))
    for k,method in enumerate(['Original','traceC','traceCB']):
        d=by_cohort[by_cohort.method==method].set_index('cohort').reindex(COHORTS);ax.bar(np.arange(3)+(k-1)*.25,d.PP4_above_070,width=.25,color=COLORS[method],label=method)
    ax.set(xticks=np.arange(3),xticklabels=COHORTS,ylabel='Locus–study–trait calls with PP4 > 0.70',title='Coloc: BCX quantitative, BBJ case-control');ax.legend();figures['colocalization_calls']=fig
    return finish(root,'replication_coloc',figures,{'replication_denominators':pooled,'replication_by_study':replication,'coloc_by_cohort':by_cohort,'coloc_by_trait':c.groupby(['cohort','trait','method'])[['computed_loci','PP4_above_070']].sum().reset_index()},inputs)
