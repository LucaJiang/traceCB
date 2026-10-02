"""Companion plots for the supplied replication export's exact denominators."""
import json
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from figures.paths import ESNP_REPLICATION_DIR,METADATA_FILE,require_file


def main():
    frame=pd.read_csv(require_file(ESNP_REPLICATION_DIR/'esnp_replication_summary.csv','TRACECB_ESNP_REPLICATION_DIR'))
    meta=json.loads(Path(METADATA_FILE).read_text())
    expected={(q,r,m) for q in meta['QTDids'] for r in ['hum0197','hum0343','CIMA'] for m in meta['method_name']}
    assert set(frame[['QTDid','replicate','method']].itertuples(index=False,name=None))==expected
    assert not frame[['QTDid','replicate','method']].duplicated().any()
    np.testing.assert_allclose(frame.same_sign_proportion,frame.same_sign_count/frame.sign_evaluable_intersection_count,equal_nan=True)
    np.testing.assert_allclose(frame.esnp_overlap_proportion_of_my_data,frame.esnp_intersection_count/frame.my_esnp_count,equal_nan=True)
    plt.rcParams['font.family']='DejaVu Sans'
    fig,axes=plt.subplots(3,3,figsize=(15,10),sharex=True)
    titles={'hum0197':'hum0197: matched cell type','hum0343':'hum0343: whole blood','CIMA':'CIMA: matched lead cis-eQTLs'}
    columns=[('esnp_intersection_count','Allele-harmonized significant pairs'),
             ('esnp_overlap_proportion_of_my_data','Overlap / discovery significant pairs'),
             ('same_sign_proportion','Same sign / sign-evaluable overlap')]
    x=np.arange(len(meta['QTDids']))
    for row,rep in enumerate(titles):
        for col,(value,label) in enumerate(columns):
            ax=axes[row,col]
            for method in meta['method_name']:
                data=frame[(frame.replicate==rep)&(frame.method==method)].set_index('QTDid').reindex(meta['QTDids'])
                ax.plot(x,data[value],marker='o',markersize=3,linewidth=1.3,label=method,color=meta['Colors'][method])
            ax.set_title(titles[rep],fontsize=10)
            ax.set_ylabel(label,fontsize=9)
            if col:ax.set_ylim(0,1.03)
            else:ax.set_ylim(bottom=0)
            ax.spines[['top','right']].set_visible(False)
            ax.set_xticks(x)
            ax.set_xticklabels([f'{meta["id2name"][q]}\n{meta["id2celltype"][q]}' for q in meta['QTDids']],rotation=65,ha='right',fontsize=7)
    axes[0,0].legend(frameon=False,fontsize=8)
    fig.tight_layout()
    for suffix in ['pdf','png']:
        fig.savefig(ESNP_REPLICATION_DIR/f'esnp_replication_comparison.{suffix}',dpi=300,bbox_inches='tight')
    plt.close(fig)


if __name__=='__main__':main()
