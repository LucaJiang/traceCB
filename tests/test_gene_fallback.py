from types import SimpleNamespace
import numpy as np
import pandas as pd
import pytest
from traceCB import run_gmm

@pytest.fixture
def prepared_gene(tmp_path):
    study=tmp_path/'QTD_TEST';n=120;rs=[f'rs{i}' for i in range(n)]
    frame=pd.DataFrame({'GENE':'gene1','RSID':rs,'BETA':np.linspace(.1,.3,n),'SE':.1,'Z':np.linspace(1,3,n),'PVAL':np.r_[np.full(12,1e-7),np.full(n-12,.2)],'N':100})
    for folder in ['TAR_target','AUX_target','Tissue']:
        (study/folder).mkdir(parents=True);frame.to_csv(study/folder/'chr22.csv',index=False)
    pd.DataFrame({'Cell_type':['target','other1','other2'],'Proportion':[30,35,35]}).to_csv(study/'celltype_proportion.csv',index=False)
    ld=pd.DataFrame({'CHR':22,'BP':np.arange(n),'SNP':rs,'CM':0.,'gene1':np.linspace(1,4,n)})
    out=study/'LDSC/LDSC_gene';out.mkdir(parents=True)
    for pop in ['pop1','pop2','te']:ld.to_csv(out/f'TAR_AUX_std_chr22_{pop}.gz',sep='\t',index=False,compression='gzip')
    return SimpleNamespace(studyid='QTD_TEST',celltype='target',main_dir=str(tmp_path)),study

@pytest.mark.parametrize('failure', ['main','tissue',None])
def test_invalid_fit_records_native_fallback_and_equal_cell_proportions(prepared_gene,monkeypatch,failure):
    args,study=prepared_gene;calls=[];kernels=[]
    omega=np.array([[.2,.05],[.05,.3]]);aux=np.array([[.3,.12],[.12,.25]])
    def ldsc(*a):
        stage='main' if not calls else 'tissue';calls.append(stage)
        if failure==stage:raise ValueError('LDSC working variances must be finite and positive')
        return (omega if stage=='main' else aux).copy(),np.full((2,2),.001)
    def kernel(*a):
        kernels.append(a)
        return np.column_stack([a[5]]*2),np.column_stack([a[6]]*2),np.column_stack([a[8]]*2),np.column_stack([a[9]]*2)
    monkeypatch.setattr(run_gmm,'Run_Cross_LDSC',ldsc);monkeypatch.setattr(run_gmm,'run_gmm_kernel',kernel)
    run_gmm.main(args,22)
    result=pd.read_csv(study/'GMM/chr22/summary.csv').iloc[0]
    assert result.NSNP==120 and result.TAR_SeSNP==12
    if failure=='main':
        assert not result.RUN_GMM and result.LDSC_STATUS=='invalid_main'
        assert not list((study/'GMM/chr22').glob('*.parquet'))
    elif failure=='tissue':
        assert result.RUN_GMM and result.LDSC_STATUS=='invalid_tissue'
        assert kernels[0][1] is False
    else:
        assert result.LDSC_STATUS=='ok'
        # Two distinct equally prevalent other cell types contribute twice .35².
        expected=.25-.3**2*.3-(2*.3+2*.35*.35/.7)*(.12-.3*.3)
        assert kernels[0][3]==pytest.approx(expected)
