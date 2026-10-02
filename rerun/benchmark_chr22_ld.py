"""Measure the executed column-first LD lookup on actual formal chr22 inputs."""
import hashlib
import json
import time
import numpy as np
import pandas as pd
from config import ROOT, REPO
from identity import atomic


def main():
    base=ROOT/'results/simulation/chr22/inputs/chr22_eqtl'
    path=base/'ld_harmonized/TAR_AUX_std_chr22_pop1.gz'
    frame=pd.read_table(path)
    mapping=pd.read_table(base/'chr22.snp_gene_500kb.tsv',usecols=['snp','gene_id'])
    genes=json.loads((ROOT/'provenance/simulation/chr22_genes.json').read_text())
    selected=[genes[i][0] for i in np.linspace(0,len(genes)-1,32,dtype=int)]
    snp_rows={s:i for i,s in enumerate(frame.SNP.astype(str))}
    inputs=[(g,[snp_rows[s] for s in mapping.loc[mapping.gene_id.eq(g),'snp']]) for g in selected]
    def row_first():
        return [frame.iloc[rows][g].to_numpy(dtype=np.float64) for g,rows in inputs]
    def column_first():
        return [frame[g].iloc[rows].to_numpy(dtype=np.float64) for g,rows in inputs]
    old=row_first();new=column_first()
    assert all(np.array_equal(a,b) for a,b in zip(old,new))
    measurements={}
    for name,fn in [('row_first',row_first),('column_first',column_first)]:
        elapsed=[]
        for _ in range(5):
            start=time.perf_counter();values=fn();elapsed.append(time.perf_counter()-start)
            assert all(np.array_equal(a,b) for a,b in zip(old,values))
        measurements[name]=dict(seconds=elapsed,median_seconds=float(np.median(elapsed)))
    source=REPO/'src/simulation/chr22/simulate.py'
    result=dict(status='passed',input=str(path),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
                input_shape=list(frame.shape),genes=selected,snp_counts=[len(rows) for _,rows in inputs],
                repetitions=5,exact_array_equality=True,measurements=measurements,
                median_speedup=measurements['row_first']['median_seconds']/measurements['column_first']['median_seconds'],
                scope='32 evenly spaced configured genes, actual pop1 LD table; warmed selection only, excludes file loading; not whole-pipeline speedup')
    atomic(ROOT/'provenance/chr22_ld_lookup_benchmark.json',result)
    print(json.dumps(result,indent=2),flush=True)


if __name__=='__main__':main()
