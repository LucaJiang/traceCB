"""Disambiguate sibling figure workflows sharing a cohort output directory."""
import json
from pathlib import Path
from config import ROOT
from identity import atomic
from manuscript import MIN_IMAGES,refresh

def main():
    coloc={'coloc_transitions','coloc_heatmap','ternary_bcx','ternary_bbj','ternary_monocyte_all','ternary_monocyte_specific'}
    changes=[]
    for p in (ROOT/'control/figures').glob('*.json'):
        s=json.loads(p.read_text());stem=Path(s['script']).stem
        if s['status']!='success' or s['cohort']=='shared':continue
        folder=Path(s['inputs']['TRACECB_COLOC_FIGURE_DIR'])
        def belongs(value):
            p=Path(value);is_locus=p.name.endswith('_manhattan_LD.pdf')
            if stem=='manhattan_locuszoom':return is_locus
            if is_locus:return False
            inside=p.is_relative_to(folder)
            return inside if stem in coloc else not inside
        removed=[a for a in s.get('validated_images',[]) if not belongs(a)]
        if not removed:continue
        s['validated_images']=[a for a in s['validated_images'] if belongs(a)]
        s['artifacts']=[a for a in s['artifacts'] if belongs(a)]
        s['image_count']=len(s['validated_images'])
        if stem not in ['utils','esnp_replication']:assert s['image_count']>=MIN_IMAGES.get(stem,1)
        atomic(p,s);changes.append(dict(task_id=s['task_id'],removed_cross_workflow_attributions=removed,remaining_images=s['image_count']))
    record=ROOT/'provenance/figure_artifact_scope_audit.json'
    previous=json.loads(record.read_text()).get('changes',[]) if record.exists() else []
    atomic(record,dict(status='complete',changes=previous+changes,note='Parallel basic, locus and coloc workflows share a cohort directory. Attribute coloc-subdirectory and manhattan_LD files only to their actual renderers; preserve every image file.'))
    refresh();print('Corrected',len(changes),'artifact records')

if __name__=='__main__':main()
