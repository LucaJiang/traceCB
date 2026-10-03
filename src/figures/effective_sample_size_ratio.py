from figures.utils import *
from figures.effective_sample_size_violin import remove_outliers
from adjustText import adjust_text
from scipy import stats


# Calculate regression confidence interval
def prediction_interval(x, y, new_x, confidence=0.95):
    """Calculate prediction interval"""
    n = len(x)
    x_mean = np.mean(x)
    y_mean = np.mean(y)

    # Calculate standard error
    sxx = np.sum((x - x_mean) ** 2)
    sxy = np.sum((x - x_mean) * (y - y_mean))
    syy = np.sum((y - y_mean) ** 2)

    s = np.sqrt((syy - sxy**2 / sxx) / (n - 2))

    # t-distribution critical value
    t_val = stats.t.ppf((1 + confidence) / 2, n - 2)

    # Confidence interval
    se = s * np.sqrt(1 / n + (new_x - x_mean) ** 2 / sxx)
    margin = t_val * se

    return margin


def f3neff_ratio_samplesize(summary_sign_df):
    """
    x=true sample size of the AUX, y=TAR_CNEFF / TAR_SNEFF, color=cell type
    """
    print("Beginning to plot sample size vs TAR_CNEFF_SNEFF_RATIO...")
    ## group by QTDid and get the mean of TAR_CNEFF_SNEFF_RATIO
    samplesize_df = (
        summary_sign_df.groupby("QTDid")
        .agg(
            SAMPLE_SIZE=("SAMPLE_SIZE", "mean"),
            TAR_CNEFF_SNEFF_RATIO=("TAR_CNEFF_SNEFF_RATIO", "mean"),
        )
        .reset_index()
        .copy()
    )
    samplesize_df.loc[:, "CELL_TYPE"] = samplesize_df.QTDid.map(
        meta_data["id2celltype"]
    )
    samplesize_df.loc[:, "NAME"] = samplesize_df.QTDid.map(meta_data["id2name"])

    print("Sample size plot data:")
    print(samplesize_df)

    # plot
    fig, ax = plt.subplots(figsize=(6, 4))
    # Add regression line and confidence interval, exclude qtdid == "BLUEPRINT(191)" or "BLUEPRINT(167)"
    blueprint_rows = samplesize_df.QTDid.isin(["QTD000021", "QTD000031"]) if os.environ.get("TARGET_POPULATION", "EAS") == "EAS" else pd.Series(False, index=samplesize_df.index)
    x = samplesize_df.loc[~blueprint_rows, "SAMPLE_SIZE"]
    y = samplesize_df.loc[~blueprint_rows, "TAR_CNEFF_SNEFF_RATIO"]

    # Calculate regression line
    slope, intercept, r_value, p_value, std_err = stats.linregress(x, y)
    line_x = np.linspace(
        samplesize_df.SAMPLE_SIZE.min(), samplesize_df.SAMPLE_SIZE.max(), 100
    )
    line_y = slope * line_x + intercept
    margin = prediction_interval(x, y, line_x, confidence=0.95)
    print(
        f"Regression line: y = {slope:.4f} * x + {intercept:.4f}, R^2 = {r_value**2:.4f}"
    )

    # Plot regression line
    ax.plot(
        line_x,
        line_y,
        color="black",
        linewidth=2,
        linestyle="--",
        alpha=0.5,
    )

    # Plot confidence interval
    ax.fill_between(
        line_x,
        line_y - margin,
        line_y + margin,
        color="gray",
        alpha=0.1,
    )
    sns.scatterplot(
        x="SAMPLE_SIZE",
        y="TAR_CNEFF_SNEFF_RATIO",
        hue="CELL_TYPE",
        data=samplesize_df,
        ax=ax,
        palette=meta_data["celltype_colors"],
        s=50,  # Slightly increase point size
        alpha=1,
        edgecolor="gray",
        linewidth=0.5,
    )

    # Use adjustText for automatic avoidance
    texts_upper = []
    for i, row in samplesize_df.iterrows():
        texts_upper.append(
            ax.text(
                row.SAMPLE_SIZE,
                row.TAR_CNEFF_SNEFF_RATIO,
                row.NAME,
                fontsize=10,
                color="black",
                ha="right",
                va="bottom",
            )
        )

    # Configure label repulsion
    adjust_text(
        texts_upper,
        ax=ax,
        ha="center",
        va="center",
        force_text=(4.0, 4.0),  # Increase repulsion between labels
        force_points=(0.5, 0.5),  # Increase repulsion between labels and points
        force_objects=(0.5, 0.5),
        expand_text=(1.5, 1.5),  # Expand the area around labels
        expand_points=(1.5, 1.5),  # Expand the area around points
        expand_objects=(1.5, 1.5),  # Expand the area around objects
        min_arrow_len=16,
        lim=8000,  # Increase the iteration limit
        precision=0.0001,  # Increase precision
        arrowprops=dict(
            arrowstyle="->",
            color="grey",
            lw=0.5,
            shrinkA=4,  # Increase arrow-to-label spacing
            shrinkB=2,  # Increase arrow-to-point spacing
        ),
    )
    ax.set_xlabel("Sample Size of Study")
    ax.set_ylabel(
        f"Mean Effective Sample Size ({meta_data['method_name'][1]} / {meta_data['method_name'][0]})"
    )

    handles, labels = ax.get_legend_handles_labels()
    shortened_labels = [label_name_shorten.get(label, label) for label in labels]
    ax.legend(
        handles=handles,
        labels=shortened_labels,
        title="Cell Type",
        loc="lower right",
    )

    plt.tight_layout()
    plt.savefig(f"{save_path}/f3neff_ratio_samplesize.pdf", bbox_inches="tight")
    print(f"Sample size plot saved to: {save_path}/f3neff_ratio_samplesize.pdf")


def f3neff_ratio_celltype_proportion(summary_sign_df):
    """
    x=cell type proportion, y=TAR_TNEFF / TAR_CNEFF, color=cell type
    """
    print("Beginning to plot cell type proportion vs TAR_TNEFF_CNEFF_RATIO...")
    ## group by QTDid and get the mean of TAR_TNEFF_CNEFF_RATIO
    celltype_proportion_df = (
        summary_sign_df.groupby("QTDid")
        .agg(
            TAR_TNEFF_CNEFF_RATIO=("TAR_TNEFF_CNEFF_RATIO", "mean"),
        )
        .reset_index()
        .copy()
    )
    celltype_proportion_df.loc[:, "CELL_TYPE"] = celltype_proportion_df.QTDid.map(
        meta_data["id2celltype"]
    )
    celltype_proportion_df.loc[:, "CELL_TYPE_PROP"] = (
        celltype_proportion_df.CELL_TYPE.map(meta_data["celltype_proportion"])
    )
    celltype_proportion_df.loc[:, "NAME"] = celltype_proportion_df.QTDid.map(
        meta_data["id2name"]
    )

    print("Celltype proportion plot data:")
    print(celltype_proportion_df)

    # plot
    fig, ax = plt.subplots(figsize=(6, 4))
    # Add the regression line and confidence interval
    x_lower = celltype_proportion_df["CELL_TYPE_PROP"]
    y_lower = celltype_proportion_df["TAR_TNEFF_CNEFF_RATIO"]

    # Compute the regression line
    slope_lower, intercept_lower, r_value_lower, p_value_lower, std_err_lower = (
        stats.linregress(x_lower, y_lower)
    )
    line_x_lower = np.linspace(x_lower.min(), x_lower.max(), 100)
    line_y_lower = slope_lower * line_x_lower + intercept_lower
    margin_lower = prediction_interval(x_lower, y_lower, line_x_lower, confidence=0.95)
    print(
        f"Regression line: y = {slope_lower:.4f} * x + {intercept_lower:.4f}, R^2 = {r_value_lower**2:.4f}"
    )

    # Draw the regression line
    ax.plot(
        line_x_lower,
        line_y_lower,
        color="black",
        linewidth=2,
        linestyle="--",
        alpha=0.5,
    )

    # Draw the confidence interval
    ax.fill_between(
        line_x_lower,
        line_y_lower - margin_lower,
        line_y_lower + margin_lower,
        color="gray",
        alpha=0.1,
    )
    sns.scatterplot(
        x="CELL_TYPE_PROP",
        y="TAR_TNEFF_CNEFF_RATIO",
        hue="CELL_TYPE",
        data=celltype_proportion_df,
        ax=ax,
        palette=meta_data["celltype_colors"],
        s=50,  # Slightly increase marker size
        alpha=1,
        edgecolor="gray",
        linewidth=0.5,
    )

    # Use diagonal label offsets
    texts_lower = []
    for i, row in celltype_proportion_df.iterrows():
        texts_lower.append(
            ax.text(
                row.CELL_TYPE_PROP,
                row.TAR_TNEFF_CNEFF_RATIO,
                row.NAME,
                fontsize=10,
                color="black",
                ha="right",
                va="bottom",
            )
        )
    adjust_text(
        texts_lower,
        ax=ax,
        ha="center",
        va="center",
        force_text=(4.0, 4.0),  # Increase repulsion between labels
        force_points=(0.5, 0.5),  # Increase repulsion between labels and points
        force_objects=(0.5, 0.5),
        expand_text=(1.5, 1.5),  # Expand the area around labels
        expand_points=(1.5, 1.5),  # Expand the area around points
        expand_objects=(1.5, 1.5),  # Expand the area around objects
        lim=4000,  # Increase the iteration limit
        precision=0.0001,  # Increase precision
        min_arrow_len=12,
        arrowprops=dict(
            arrowstyle="->",
            color="grey",
            lw=0.5,
            shrinkA=4,  # Increase arrow-to-label spacing
            shrinkB=2,  # Increase arrow-to-point spacing
        ),
    )
    ax.set_xlabel("Cell Type Proportion (Mean)")
    ax.set_ylabel(
        f"Mean Effective Sample Size ({meta_data['method_name'][2]} / {meta_data['method_name'][1]})"
    )

    handles, labels = ax.get_legend_handles_labels()
    shortened_labels = [label_name_shorten.get(label, label) for label in labels]
    ax.legend(
        handles=handles,
        labels=shortened_labels,
        title="Cell Type",
        loc="lower right",
    )

    plt.tight_layout()
    plt.savefig(
        f"{save_path}/f3neff_ratio_celltype_proportion.pdf",
        bbox_inches="tight",
    )
    print(
        f"Cell type proportion plot saved to: {save_path}/f3neff_ratio_celltype_proportion.pdf"
    )



def main(cohort=None, *, relationship="both"):
    """Plot study-level effective sample size gains against auxiliary resources."""
    from figures.paths import check_cohort, POPULATION, TISSUE_SOURCE
    check_cohort(cohort or f"{POPULATION}_{TISSUE_SOURCE}")
    data, _ = load_all_summary()
    data = remove_outliers(data.copy())
    data["NAME"] = data.QTDid.map(meta_data["id2name"])
    data["SAMPLE_SIZE"] = data.NAME.str.extract(r"\((\d+)\)").astype(int)
    data["TAR_CNEFF_SNEFF_RATIO"] = data.TAR_CNEFF / data.TAR_SNEFF
    data["TAR_TNEFF_CNEFF_RATIO"] = data.TAR_TNEFF / data.TAR_CNEFF
    outputs = []
    if relationship in {"both", "sample_size"}:
        f3neff_ratio_samplesize(data.copy())
        outputs.append(Path(save_path) / "f3neff_ratio_samplesize.pdf")
    if relationship in {"both", "cell_proportion"}:
        f3neff_ratio_celltype_proportion(data.copy())
        outputs.append(Path(save_path) / "f3neff_ratio_celltype_proportion.pdf")
    if not outputs:
        raise ValueError(f"Unknown relationship: {relationship}")
    plt.close("all")
    return outputs

if __name__ == "__main__":
    main()
