"""EAS_eQTLGen-only S-LDSC and local ORA results."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from .common import setup,finish,require

def main(result_root,cohort='EAS_eQTLGen',**options):
    if cohort!='EAS_eQTLGen':raise ValueError('Enrichment is authorized only for EAS_eQTLGen')
    root=Path(result_root);setup();base=root/'results/enrichment'/cohort
    paths=[require(base/'sldsc_gsea_eur_fixed_se/results/summary/master_sldsc_gsea_results.csv'),require(base/'ora/significant_pathways/pathway_enrichment_results.tsv')]
    sldsc=pd.read_csv(paths[0]);ora=pd.read_csv(paths[1],sep='\t');custom=sldsc.copy()
    assert len(custom)==198 and custom.AnnotID.nunique()==33 and custom.Trait.nunique()==6
    overall=custom[custom.Model=='overall'];matrix=overall.pivot_table(index='TraitLabel',columns='AnnotationLabel',values='Enrichment',aggfunc='first')
    matrix=matrix.reindex(columns=['Original overall','traceC overall','traceCB overall'])
    assert matrix.shape==(6,3) and np.isfinite(matrix.to_numpy()).all()
    fig,ax=plt.subplots(figsize=(7,max(3,len(matrix)*.45)))
    im=ax.imshow(matrix.to_numpy(),aspect='auto',cmap='viridis');ax.set(xticks=np.arange(len(matrix.columns)),xticklabels=matrix.columns,yticks=np.arange(len(matrix)),yticklabels=matrix.index,title='EAS_eQTLGen: overall S-LDSC enrichment')
    for i in range(len(matrix)):
        for j in range(len(matrix.columns)):
            value=matrix.iloc[i,j]
            if np.isfinite(value):ax.text(j,i,f'{value:.2f}',ha='center',va='center',color='white' if value<np.nanmedian(matrix.to_numpy()) else 'black')
    fig.colorbar(im,ax=ax,label='Heritability enrichment');figures={'sldsc_overall':fig}
    sig=ora.assign(significant=ora.adjusted_p_value<.05).groupby(['library','query_group']).significant.sum().unstack(fill_value=0)
    fig,ax=plt.subplots(figsize=(10,4));sig.plot.bar(ax=ax);ax.set(ylabel='Term–study tests with FDR < 0.05',title='Local ORA; BH within query/library over nonzero-overlap terms');ax.tick_params(axis='x',rotation=25);ax.legend(fontsize=8);figures['ora_libraries']=fig
    top=ora.sort_values('adjusted_p_value').head(30)
    return finish(root,'enrichment',figures,{'sldsc_custom_results':custom,'ORA_significant_counts':sig.reset_index(),'ORA_top_terms':top},paths)
