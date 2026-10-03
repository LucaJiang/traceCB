# Plot correlation density for all studies combined
from figures.utils import *
import warnings

warnings.filterwarnings("ignore")

# target_qtdids to include
target_qtdids = [
    "QTD000021",
    "QTD000031",
    "QTD000066",
    "QTD000067",
    "QTD000069",
    "QTD000073",
    "QTD000081",
    "QTD000115",
    "QTD000371",
    "QTD000372",
]


def plot_cor_density_all_studies(summary_df_all, summary_sign_df_all):
    """
    Plot correlation density for all studies combined.
    Applies the same filtering logic as individual studies.
    """
    # Apply filtering: only include genes with significant H1 and H2 heritability
    z_threshold = p2z(0.1)
    target_summary_df = summary_df_all.copy()

    # Filter for significant heritability
    target_summary_df.loc[:, "H1_SIGN"] = (
        target_summary_df.H1SQ / target_summary_df.H1SQSE
    ) > z_threshold
    target_summary_df.loc[:, "H2_SIGN"] = (
        target_summary_df.H2SQ / target_summary_df.H2SQSE
    ) > z_threshold
    both_sign_index = (
        target_summary_df.H1_SIGN
        & target_summary_df.H2_SIGN
        & (target_summary_df.H1SQ > 1e-12)
        & (target_summary_df.H2SQ > 1e-12)
    )
    target_summary_df = target_summary_df.loc[both_sign_index, :]

    # Use all correlation significant data (no additional filtering needed)
    target_summary_sign_df = summary_sign_df_all.copy()

    # Add group labels
    target_summary_df.loc[:, "Type"] = "Heritability Significant"
    target_summary_sign_df.loc[:, "Type"] = "Correlation Significant"

    # Merge data
    combined_df = pd.concat(
        [target_summary_df, target_summary_sign_df], ignore_index=True
    )

    print(f"Heritability Significant genes: {len(target_summary_df)}")
    print(target_summary_df.COR_X_ORI.describe())
    print(f"\nCorrelation Significant genes: {len(target_summary_sign_df)}")
    print(target_summary_sign_df.COR_X_ORI.describe())

    print(f"Combined data points: {len(combined_df)}")

    # Use displot and add rug
    g = sns.displot(
        data=combined_df,
        x="COR_X_ORI",
        hue="Type",
        kind="hist",
        bins=200,
        stat="count",
        kde=True,
        alpha=0.5,
        palette={
            "Heritability Significant": "#120eff",
            "Correlation Significant": "#db1717f8",
        },
        hue_order=["Heritability Significant", "Correlation Significant"],
        height=4,
        aspect=2.0,
    )

    # Set legend
    sns.move_legend(
        g,
        "upper left",
        bbox_to_anchor=(0.16, 0.85),
        title="Significance Type",
        frameon=True,
        fontsize=8,
        title_fontsize=8,
    )

    g.set_axis_labels("Genetic Correlation", "Count")
    g.fig.suptitle("All Studies Combined")
    g.despine(top=False, right=False)

    plt.tight_layout()
    plt.savefig(
        os.path.join(save_path, "single_study", "f3cor_density_all_studies.pdf"),
        bbox_inches="tight",
    )
    plt.close()
    print(f"Saved: {save_path}/single_study/f3cor_density_all_studies.pdf")



def main(cohort=None, *, draw=True):
    """Summarize heritability/covariance support and plot original correlations."""
    from figures.paths import check_cohort, POPULATION, TISSUE_SOURCE
    from figures import case_study, combine_correlation_density
    import tempfile
    global save_path
    cohort = cohort or f"{POPULATION}_{TISSUE_SOURCE}"
    check_cohort(cohort)
    significant, data = load_all_summary()
    h2 = ((data.H1SQ / data.H1SQSE > norm.isf(.05)) &
          (data.H2SQ / data.H2SQSE > norm.isf(.05)) &
          (data.H1SQ > 1e-12) & (data.H2SQ > 1e-12))
    heritable = data.loc[h2].copy()
    rows = []
    for study in meta_data["QTDids"]:
        supported = significant.loc[significant.QTDid == study]
        rows.append({"Study": meta_data["id2name"][study],
                     "Total genes": int((data.QTDid == study).sum()),
                     "Heritability significant": int((heritable.QTDid == study).sum()),
                     "Co-heritability significant": len(supported),
                     "Median correlation": supported.COR_X_ORI.median(),
                     "Median absolute correlation": supported.COR_X_ORI.abs().median()})
    table = pd.DataFrame(rows).set_index("Study")
    if cohort == "AFR_eQTLGen":
        table = table.iloc[:, :3]
    table.loc["Average"] = table.mean()
    destination = Path(save_path)
    table.to_csv(destination / "heritability_summary.csv")
    outputs = []
    if draw:
        if cohort != "EAS_eQTLGen":
            raise ValueError("The manuscript correlation-density figure uses EAS_eQTLGen")
        original_path, case_path = save_path, case_study.save_path
        with tempfile.TemporaryDirectory(prefix="density_", dir=destination.parent) as work:
            try:
                save_path = case_study.save_path = work
                (Path(work) / "single_study").mkdir()
                plot_cor_density_all_studies(data, significant)
                for study in target_qtdids:
                    case_study.plot_cor_density(heritable.loc[heritable.QTDid == study].copy(),
                                                significant.loc[significant.QTDid == study].copy(), study)
                combine_correlation_density.input_path = str(Path(work) / "single_study")
                combine_correlation_density.output_path = str(destination)
                combine_correlation_density.combine_cor_density_figures()
                outputs = [destination / "f3cor_density_combined.pdf"]
            finally:
                save_path, case_study.save_path = original_path, case_path
                plt.close("all")
    if cohort == "AFR_eQTLGen":
        table = table.iloc[:, :3]
    return {"figures": outputs, "table": table.round(2)}

if __name__ == "__main__":
    main()
