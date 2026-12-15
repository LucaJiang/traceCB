#  summarize single-ancestry cis-heritability fits (Supplementary Table 4)
from pathlib import Path

import pandas as pd
from scipy.stats import norm


def main(*, result_dir, output_dir):
    """Summarize single-ancestry cis-heritability fits for the manuscript table.

    Upstream fits use Run_Single_LDSC with intercept 1 and ancestry-matched
    reference LD. Counts are recalculated using one-sided Wald p < 0.05.
    """
    result_dir, output_dir = Path(result_dir), Path(output_dir)
    rows = []
    for ancestry, dataset in [("EAS", "BBJ_eQTL"), ("EUR", "OneK1K")]:
        for cell_type in ["B_cells", "CD4+T_cells", "CD8+T_cells", "Monocytes", "NK_cells"]:
            files = sorted((result_dir / ancestry / "gene_h2_by_chr" / dataset / cell_type).glob("chr*.csv"))
            if len(files) != 22:
                raise ValueError(f"Expected 22 chromosomes for {dataset}/{cell_type}; found {len(files)}")
            data = pd.concat([pd.read_csv(path) for path in files], ignore_index=True)
            data["one_sided_p"] = norm.sf(data.H2 / data.H2_SE)
            data = data.sort_values(["GENE", "CHR", "one_sided_p"]).drop_duplicates("GENE")
            valid = data.STATUS.eq("ok") & data.NSNP_LDSC.ge(100) & data.H2_SE.gt(0)
            rows.append({"Dataset": dataset, "Reference": ancestry, "Cell type": cell_type,
                         "Total genes": len(data), "Tested genes": int(valid.sum()),
                         "Significant genes": int((valid & data.one_sided_p.lt(.05)).sum())})
    table = pd.DataFrame(rows)
    output_dir.mkdir(parents=True, exist_ok=True)
    table.to_csv(output_dir / "single_ancestry_heritability.csv", index=False)
    return table
