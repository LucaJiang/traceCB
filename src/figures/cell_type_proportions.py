#  plot boxplot of cell type proportion
# %%
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import os
from figures.utils import REPO_ROOT, label_name_shorten, meta_data, save_path
from figures.paths import CELL_PROPORTIONS, require_file

map_dict = {
    "B_cells": ["B cells naive", "B cells memory"],
    "CD4+T_cells": [
        "T cells CD4 naive",
        "T cells CD4 memory resting",
        "T cells CD4 memory activated",
        "T cells follicular helper",
        "T cells regulatory (Tregs)",
    ],
    "CD8+T_cells": ["T cells CD8"],
    "NK_cells": ["NK cells resting", "NK cells activated"],
    "Monocytes": ["Monocytes"],
}

def main(*, input_path=None, output_dir=None, draw=True):
    """Aggregate donor-level LM22 fractions into the five manuscript cell types."""
    from pathlib import Path
    source = require_file(input_path or CELL_PROPORTIONS, "TRACECB_CELL_PROPORTIONS")
    destination = Path(output_dir or save_path)
    destination.mkdir(parents=True, exist_ok=True)
    raw = pd.read_csv(source)
    raw.columns = [column.replace(".", " ") for column in raw.columns]
    fractions = pd.DataFrame({cell: raw[columns].sum(axis=1) for cell, columns in map_dict.items()})
    fractions.index = raw["Mixture"] if "Mixture" in raw else raw.iloc[:, 0]
    if fractions.index.duplicated().any() or not fractions.ge(0).all().all():
        raise ValueError("Invalid donor-level proportions")
    means = fractions.mean().mul(100).rename("Mean proportion (%)").to_frame()
    means.index.name = "Cell type"
    means.to_csv(destination / "cell_type_proportion_means.csv")
    outputs = []
    if draw:
        frame = fractions.melt(var_name="Cell Type", value_name="Proportion")
        frame["Cell Type"] = frame["Cell Type"].map(label_name_shorten)
        palette = {label_name_shorten[key]: value for key, value in meta_data["celltype_colors"].items()}
        fig, ax = plt.subplots(figsize=(6, 4))
        sns.violinplot(data=frame, x="Cell Type", y="Proportion", hue="Cell Type", palette=palette, cut=0, linewidth=1, ax=ax)
        ax.set_title(f"GTEx whole blood: {len(fractions):,} donors")
        fig.tight_layout()
        path = destination / "cell_type_proportions.pdf"
        fig.savefig(path, bbox_inches="tight")
        plt.close(fig)
        outputs.append(path)
    return {"figures": outputs, "table": means.round(8)}


if __name__ == "__main__":
    main()
