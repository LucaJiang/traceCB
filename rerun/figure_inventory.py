"""Explicit current-scope manuscript entry-point inventory."""
import csv
from pathlib import Path
from config import ROOT,REPO
from manuscript import COHORTS,BASIC
rows=[]
for c in COHORTS:
    scripts=BASIC+['esnp_replication_plot','coloc_transitions','coloc_heatmap','ternary_bcx','ternary_bbj','ternary_monocyte_all','ternary_monocyte_specific']
    if c.startswith('EAS'):scripts+=['manhattan_locuszoom']
    for stem in scripts:
        status='pending';reason=''
        if stem in ['oasis_pathway_egenes','cima_pathway_replication'] and c!='EAS_eQTLGen':
            status='excluded';reason='Current authorization restricts every pathway/enrichment analysis to EAS_eQTLGen.'
        elif (stem=='afr_effective_sample_size' and c.startswith('EAS')) or (stem=='effective_sample_size_violin' and c.startswith('AFR')):
            status='not_applicable';reason='Population-specific panel uses the other ancestry.'
        path=REPO/'src/figures'/f'{stem}.py'
        if not path.exists():path=path.with_suffix('.R')
        assert path.exists(),path
        rows.append(dict(figure_id=c+'_'+stem,cohort=c,script=str(path),status=status,artifacts='',inputs='',blocker=reason))
for stem in ['cell_type_proportions','ternary_illustration','locuszoom_tracks']:
    p=REPO/'src/figures'/f'{stem}.py'
    if not p.exists():p=p.with_suffix('.R')
    rows.append(dict(figure_id='shared_'+stem,cohort='shared',script=str(p),status='pending',artifacts='',inputs='',blocker=''))
with (ROOT/'manuscript_figure_manifest.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
print('Manuscript entries:',len(rows))
