from figures.utils import *
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

TAR_SAMPLE_SIZE = 103
REMOVE_RATIO = 0.01  # remove top of the effective sample size


def remove_outliers(df):
    """
    Remove outliers from the dataframe based on quantiles per QTDid group.
    Rows are removed if they are outliers in either TAR_CNEFF or TAR_TNEFF.
    """
    # Group by QTDid to calculate quantiles within each study
    for _, group in df.groupby("QTDid"):
        # Initialize mask for this group
        group_outlier_mask = pd.Series(False, index=group.index)

        for method in ["CNEFF", "TNEFF"]:
            col_name = f"TAR_{method}"
            values = group[col_name]

            lower_bound = values.quantile(REMOVE_RATIO)
            upper_bound = values.quantile(1 - REMOVE_RATIO)

            # Identify outliers
            is_outlier = (values < lower_bound) | (values > upper_bound)
            # set neff to na
            group_outlier_mask = group_outlier_mask | is_outlier

        # Set values to NA for rows identified as outliers in this group
        # Use index to avoid boolean series alignment issues with the full dataframe
        outlier_indices = group_outlier_mask[group_outlier_mask].index
        df.loc[outlier_indices, ["TAR_CNEFF", "TAR_TNEFF"]] = pd.NA

    return df


def f3violin(summary_sign_df):
    """
    Plot Fig. 3 violin plot to visual the effective sample size
    """
    # prepare data for plotting
    melt_df = (
        summary_sign_df.loc[:, ["NAME", "celltype", "TAR_CNEFF", "TAR_TNEFF"]]
        .rename(
            columns={
                "TAR_CNEFF": meta_data["method_name"][1],
                "TAR_TNEFF": meta_data["method_name"][2],
            }
        )
        .melt(
            id_vars=["NAME", "celltype"],
            value_vars=[meta_data["method_name"][1], meta_data["method_name"][2]],
            var_name="Method",
            value_name="Effective Sample Size",
        )
        .dropna(subset=["Effective Sample Size"])
    )
    # sort the x-axis by meta_data["Names"]
    melt_df["NAME"] = pd.Categorical(
        melt_df["NAME"], categories=meta_data["Names"], ordered=True
    )
    melt_df.sort_values("NAME", inplace=True)

    # plot violin plot
    plt.figure(figsize=(8, 5))  # Slightly increase width to accommodate annotations
    # Use boxenplot instead of catplot (catplot is a figure-level function)
    ax = sns.boxenplot(
        x="NAME",
        y="Effective Sample Size",
        hue="Method",
        data=melt_df,
        width=0.7,  # Increased width to reduce gaps
        dodge=True,  # Explicitly set dodge to True (default value)
        showfliers=False,
        palette=[
            meta_data["Colors"][meta_data["method_name"][1]],
            meta_data["Colors"][meta_data["method_name"][2]],
        ],
    )
    # Add horizontal line for BBJ sample size
    plt.axhline(TAR_SAMPLE_SIZE, color="red", linestyle="--")

    # Create a single legend with both elements
    handles, labels = ax.get_legend_handles_labels()
    handles.append(Line2D([0], [0], color="red", linestyle="--", label="BBJ (103)"))
    labels.append("BBJ (103)")
    plt.legend(handles=handles, labels=labels, title="Method", loc="upper right")

    y_limits = plt.ylim()
    plt.ylim(-5, 810)  # set y-limits lower bound to 0
    plt.xlim(-0.5, len(meta_data["Names"]) - 0.5)
    # plt.ylim(0, y_limits[1])  # set y-limits lower bound to 0
    plt.xticks(rotation=20, ha="right")
    plt.xlabel("")
    plt.ylabel("Effective Sample Size")

    # Add celltype background rectangles
    celltype_colors = meta_data["celltype_colors"]
    celltype_ranges = {  # (start index, coverage width)
        "Monocytes": (-0.5, 3),
        "CD4+T_cells": (2.5, 3),
        "CD8+T_cells": (5.5, 2),
        "B_cells": (7.5, 1),
        "NK_cells": (8.5, 1),
    }
    y_min, y_max = y_limits
    margin = 0.02
    for celltype, (x_start, width) in celltype_ranges.items():
        ax.add_patch(
            Rectangle(
                (x_start + margin, y_min),  # Bottom-left coordinate
                width - margin * 2,  # Width
                y_max - y_min,  # Height (covering the entire y-axis range)
                facecolor=celltype_colors[celltype],
                edgecolor="white",
                linewidth=0.2,
                alpha=0.3,
                zorder=0,  # Ensure it is at the bottom layer
            )
        )

        # Add celltype annotation line
        x_end = x_start + width
        ax.hlines(
            y=16,  # Located above the x-axis
            xmin=x_start + margin,
            xmax=x_end - margin,
            colors=celltype_colors[celltype],
            linewidth=13,
            linestyle="-",
            clip_on=False,
            zorder=5,
        )
    # Add celltype name
    for celltype, (x_start, width) in celltype_ranges.items():
        x_center = x_start + width / 2
        ax.text(
            x_center,
            25,  # Located above the annotation line
            cell_label_name[celltype],
            color="black",
            fontsize=11,
            ha="center",
            va="top",
            clip_on=False,
            zorder=8,
        )

    plt.tight_layout()
    plt.savefig(os.path.join(save_path, "f3violin.pdf"), bbox_inches="tight")
    print("Figure saved to:", os.path.join(save_path, "f3violin.pdf"))



def main(cohort=None):
    """Regenerate the EAS effective-sample-size distribution and study means."""
    from figures.paths import check_cohort, POPULATION, TISSUE_SOURCE
    cohort = cohort or f"{POPULATION}_{TISSUE_SOURCE}"
    check_cohort(cohort)
    if not cohort.startswith("EAS_"):
        raise ValueError("Use afr_effective_sample_size.main for the AFR cohort")
    data, _ = load_all_summary()
    data["NAME"] = data.QTDid.map(meta_data["id2name"])
    data["celltype"] = data.QTDid.map(meta_data["id2celltype"])
    means = data.groupby("NAME")[["TAR_CNEFF", "TAR_TNEFF"]].mean()
    means.columns = ["traceC", "traceCB"]
    means.index.name = "Auxiliary study"
    means.loc["Average"] = means.mean()
    means.to_csv(Path(save_path) / "effective_sample_size_means.csv")
    f3violin(remove_outliers(data.copy()))
    plt.close("all")
    return {"figures": [Path(save_path) / "f3violin.pdf"], "table": means.round(2)}

if __name__ == "__main__":
    main()
