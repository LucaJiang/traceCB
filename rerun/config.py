"""Explicit fresh cohort environments for isolated downstream computations."""
from pathlib import Path
import os

REPO=Path(__file__).resolve().parents[1]
ROOT=Path(os.environ.get('TRACECB_RUN_ROOT', '/home/wjiang49/traceCB_core_rerun_20261002')).resolve()
DATA=Path('/home/wjiang49/group/wjiang49/data')
R_BIN='/opt/anaconda3/envs/r4/bin/Rscript'


def environment(cohort='EAS_eQTLGen'):
    pop,tissue=cohort.split('_')
    e=os.environ.copy()
    for key in list(e):
        if key.startswith('TRACECB_') or key in ['TARGET_POPULATION','TISSUE_SOURCE']:
            del e[key]
    e['PATH']='/opt/anaconda3/envs/py312/bin:/opt/anaconda3/envs/r4/bin:'+e['PATH']
    e.update(TARGET_POPULATION=pop,TISSUE_SOURCE=tissue,PYTHONPATH=str(REPO/'src'),
             PYTHONDONTWRITEBYTECODE='1',PYTHONUNBUFFERED='1',MPLBACKEND='Agg',
             OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',
             NUMEXPR_NUM_THREADS='1',NUMBA_NUM_THREADS='1',POLARS_MAX_THREADS='1',
             ARROW_NUM_THREADS='1',R_LIBS_USER=str(ROOT/'envs/R_figures'),
             R_LIBS=str(ROOT/'envs/R_figures')+':/opt/anaconda3/envs/r4/lib/R/library:/opt/anaconda3/envs/r412/lib/R/library',
             R_PROFILE_USER='/dev/null',R_ENVIRON_USER='/dev/null',
             TMPDIR=str(ROOT/'tmp'),XDG_CACHE_HOME=str(ROOT/'cache'),
             NUMBA_CACHE_DIR=str(ROOT/'cache/numba'),MPLCONFIGDIR=str(ROOT/'cache/matplotlib'))
    paths={
      'REPO_ROOT':REPO,'DATA_ROOT':DATA,'OUTPUT_ROOT':ROOT/'results/real_data',
      'STUDY_ROOT':ROOT/'results/real_data','STUDY_DIR':ROOT/'results/real_data'/cohort,
      'FIGURE_DIR':ROOT/'results/figures'/cohort,'FIGURE_METADATA':REPO/'src/figures/metadata.json',
      'GTEX_GENE_ANNOTATION':DATA/'GTEx/gencode.v26.GRCh38.genes.gtf',
      'GTEX_LOOKUP':DATA/'GTEx/GTEx_Analysis_2017-06-05_v8_WholeGenomeSeq_838Indiv_Analysis_Freeze.lookup_table2017.48.22.txt.gz',
      'ONEK1K_FILE':DATA/'traceCB/onek1k_supp/onek1k_esnp.csv',
      'OASIS_DIR':DATA/'hum0197/eQTL_summary_statistics',
      'CIMA_DIR':DATA/'CIMA','CIMA_LEAD_EQTL':DATA/'CIMA/xQTL/CIMA_Lead_cis-xQTL.csv',
      'CIMA_CELL_TYPES':DATA/'CIMA/Cell_Atlas/CIMA_Cell_Type_Level_and_Marker.xlsx',
      'REPLICATION_EGENES':DATA/'hum0343/hum0343_eGene.csv',
      'REPLICATION_ESNPS':DATA/'hum0343/hum0343_eSNP.csv',
      'CELL_PROPORTIONS':DATA/'traceCB/cell_type_proportion/ind_celltype_proportion.csv',
      'AFR_STUDY_DIR':ROOT/'results/real_data'/f'AFR_{tissue}',
      'AFR_FIGURE_DIR':ROOT/'results/figures'/f'AFR_{tissue}'/'afr',
      'ESNP_REPLICATION_DIR':ROOT/'results/figures'/cohort/'esnp_replication',
      'TIMING_FILE':ROOT/'results/figures'/cohort/'summary_timing.csv',
      'COLOC_INPUT_DIR':DATA/'traceCB/coloc',
      'COLOC_DIR':ROOT/'results/real_data'/cohort/'coloc',
      'COLOC_GENES':DATA/'traceCB/coloc/bcx/bcx_mon.closest.protein_coding.bed',
      'COLOC_REPLICATION':ROOT/'results/downstream/replication.csv',
      'COLOC_FIGURE_DIR':ROOT/'results/figures'/cohort/'coloc',
      'LOCUS_GWAS':DATA/'traceCB/coloc/bcx/bcx_mon_GWAS.csv',
      'LOCUS_EQTL_DIR':ROOT/'results/downstream/locus_exports'/cohort,
      'LOCUS_LD_DIR':ROOT/'results/downstream/locus_ld'/cohort,
      'LOCUS_TRACK_DIR':ROOT/'cache/locuszoom',
      'ENRICHMENT_DIR':ROOT/'results/enrichment'/cohort,
    }
    e.update({f'TRACECB_{k}':str(v) for k,v in paths.items()})
    return e
