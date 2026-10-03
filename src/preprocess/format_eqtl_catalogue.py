"""Format eQTL Catalogue studies as chromosome-level traceCB inputs."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


STUDY_SAMPLE_SIZES = {
    "QTD000021": 191,
    "QTD000031": 167,
    "QTD000066": 277,
    "QTD000067": 290,
    "QTD000069": 286,
    "QTD000073": 262,
    "QTD000081": 420,
    "QTD000115": 247,
    "QTD000371": 280,
    "QTD000372": 269,
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--studies",
        nargs="+",
        choices=tuple(STUDY_SAMPLE_SIZES),
        default=list(STUDY_SAMPLE_SIZES),
    )
    return parser.parse_args()


def format_study(path: Path, output_dir: Path, sample_size: int) -> None:
    frame = pd.read_csv(path, sep="\t", compression="gzip", dtype={"chromosome": str})
    frame = frame.loc[(frame["chromosome"] != "X") & (frame["type"] == "SNP")].copy()
    frame["chromosome"] = frame["chromosome"].astype(int)
    frame["n"] = sample_size

    for chromosome in range(1, 23):
        chromosome_frame = (
            frame.loc[frame["chromosome"] == chromosome]
            .sort_values("molecular_trait_id")
            .drop_duplicates(subset=["rsid", "gene_id"])
            .copy()
        )
        chromosome_frame["z"] = chromosome_frame["beta"] / chromosome_frame["se"]
        result = chromosome_frame[
            [
                "chromosome",
                "rsid",
                "gene_id",
                "position",
                "alt",
                "ref",
                "beta",
                "se",
                "pvalue",
                "z",
                "n",
            ]
        ].copy()
        result.columns = [
            "CHR",
            "RSID",
            "GENE",
            "POS",
            "A1",
            "A2",
            "BETA",
            "SE",
            "PVAL",
            "Z",
            "N",
        ]
        result.to_csv(output_dir / f"chr{chromosome}.csv", index=False)


def main(*, summary_path=None, data_source="eQTL Catalogue", output_dir=None):
    """Format source data, or summarize its retained manuscript input inventory."""
    if summary_path is not None:
        import json
        frame = pd.read_csv(summary_path)
        if not {"num_genes", "num_snps", "avg_snps_per_gene"}.issubset(frame.columns):
            raise ValueError("Input inventory lacks gene/SNP counts")
        if data_source == "eQTL Catalogue":
            metadata = json.loads((Path(__file__).parents[1] / "figures/metadata.json").read_text())
            frame = frame.loc[frame.celltype.isin(STUDY_SAMPLE_SIZES)].copy()
            frame["Study"] = frame.celltype.map(metadata["id2name"])
            frame["Cell type"] = frame.celltype.map(metadata["id2celltype"])
            frame["Sample size"] = frame.celltype.map(STUDY_SAMPLE_SIZES)
            frame["Quantification"] = frame.celltype.map(lambda x: "bulk RNA-seq" if x in {"QTD000021", "QTD000031"} else "microarray")
            frame.rename(columns={"celltype": "Study ID"}, inplace=True)
        elif data_source == "BBJ":
            sizes = {"B_cells": 104, "CD4+T_cells": 103, "CD8+T_cells": 103, "Monocytes": 105, "NK_cells": 104}
            frame["Sample size"] = frame.celltype.map(sizes)
            frame.rename(columns={"celltype": "Cell type"}, inplace=True)
        elif data_source in {"GTEx", "eQTLGen", "AFR"}:
            if data_source == "AFR":
                if frame[["num_genes", "num_snps", "avg_snps_per_gene"]].drop_duplicates().shape[0] != 1:
                    raise ValueError("AFR input counts differ across cell types")
                frame = frame.iloc[:1].drop(columns="celltype").copy()
            frame["Sample size"] = {"GTEx": 670, "eQTLGen": 31684, "AFR": 80}[data_source]
        else:
            raise ValueError(f"Unknown manuscript data source: {data_source}")
        frame.rename(columns={"num_genes": "Genes", "num_snps": "SNPs", "avg_snps_per_gene": "Mean SNPs per gene"}, inplace=True)
        frame.insert(0, "Data source", data_source)
        if data_source in {"BBJ", "eQTL Catalogue"}:
            average = frame.select_dtypes("number").mean().to_dict()
            average["Data source"] = "Average"
            frame = pd.concat([frame, pd.DataFrame([average])], ignore_index=True).fillna("—")
        frame = frame.round(2)
        destination = Path(output_dir); destination.mkdir(parents=True, exist_ok=True)
        frame.to_csv(destination / (data_source.replace(" ", "_") + "_input_inventory.csv"), index=False)
        return frame
    args = parse_args()
    for study in args.studies:
        source = args.input_dir / f"{study}.all.tsv.gz"
        if not source.exists():
            raise FileNotFoundError(source)
        study_output = args.output_dir / study
        study_output.mkdir(parents=True, exist_ok=True)
        format_study(source, study_output, STUDY_SAMPLE_SIZES[study])
        print(f"Prepared {study}")


if __name__ == "__main__":
    main()
