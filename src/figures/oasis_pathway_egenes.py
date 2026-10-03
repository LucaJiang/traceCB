from figures.utils import *
from matplotlib.patches import Rectangle
from matplotlib.legend_handler import HandlerPatch
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
import matplotlib.colors as mcolors
from figures.paths import FIGURE_DIR, check_cohort
from pathlib import Path


def _generate():
    save_path = str(FIGURE_DIR)
    # %% plot eGene in Nuclear and Membrane Pathway







    # config, gene list obtain from onek1k paper
    save_path += "/pathway"
    os.makedirs(save_path, exist_ok=True)
    Nuclear_gene_list = [
        "ACTA2",
        "AHI1",
        "BACH2",
        "BATF3",
        "CCDC85B",
        "CENPU",
        "CENPW",
        "CTSW",
        "DDX6",
        "DGKQ",
        "DRAP1",
        "ETS1",
        "ETV7",
        "FIBP",
        "GATA3",
        "GPX1",
        "HHEX",
        "IRF7",
        "JAZF1",
        "LBH",
        "LYST",
        "MPHOSPH9",
        "NCKIPSD",
        "NUTF2",
        "PHF5A",
        "PLCL1",
        "PPP5C",
        "PRKCB",
        "RGS14",
        "RPS26",
        "SESN3",
        "SHMT1",
        "SKAP2",
        "SLC2A4RG",
        "SNRPC",
        "SP140",
        "UBASH3A",
        "UBE2L3",
        "ULK3",
        "XBP1",
        "ZFP36L1",
        "ZFP90",
        "ZNF652",
    ]  # Nuclear, cytoplasm or ER
    Membrane_genename_list = [
        "BLK",
        "BTN3A1",
        "CCR6",
        "CD247",
        "CD27",
        "CD37",
        "CD6",
        "CD63",
        "CD83",
        "CLEC2D",
        "CLECL1",
        "CRHR1",
        "CTLA4",
        "DSE",
        "FCRL3",
        "GNG8",
        "GPR18",
        "IFNGR2",
        "IL12RB2",
        "IL18R1",
        "IL2RA",
        "ITGA4",
        "LRRC37A2",
        "LY9",
        "MMEL1",
        "PTGIR",
        "RGS1",
        "SCAMP3",
        "SLC15A2",
        "SLC44A2",
        "TMEM258",
        "TNFRSF14",
        "UBE2D3",
    ]  # Membrane or surface
    pathways_gene_dict = {
        "Nuclear, Cytoplasm or ER": Nuclear_gene_list,
        "Membrane or Surface": Membrane_genename_list,
    }

    manual_annot_gene_dict = {
        "CD247": "ENSG00000198821",
        "CRHR1": "ENSG00000120088",
        "CTLA4": "ENSG00000163599",
        "GNG8": "ENST00000300873",
        "LRRC37A2": "ENSG00000277221",
        "BACH2": "ENSG00000112182",
        "CCDC85B": "ENSG00000175602",
        "CENPW": "ENSG00000203760",
        "DRAP1": "ENSG00000175550",
        "ETS1": "ENSG00000134954",
        "GATA3": "ENSG00000107485",
        "GPX1": "ENSG00000233276",
        "NUTF2": "ENSG00000102898",
        "PHF5A": "ENSG00000100410",
        "ZNF652": "ENSG00000198740",
    }

    oasis_summaries = load_oasis_summaries()
    gene_converter = geneid2name()
    gene_name_to_id = {
        gene: manual_annot_gene_dict.get(gene, gene_converter.get_gene_id(gene))
        for genes in pathways_gene_dict.values()
        for gene in genes
    }
    # %%
    # target_pathway = "Nuclear, Cytoplasm or ER"
    # target_pathway = "Membrane or Surface"
    for target_pathway in pathways_gene_dict.keys():
        pathway_genes = pathways_gene_dict[target_pathway]

        # B_Activated_PC15_MAF0.05_Cell.10_top_assoc_chr1_23.txt.gz
        # phenotype_id	gene	variant_id	tss_distance	qval	pval_nominal	slope	slope_se	af	pval_beta	erm	   pval_nominal_threshold	ar	shape1	   beta_shape2	   true_df	true_df	   ma_samples	   ma_count
        # ENSG00000237491	LINC01409	chr1_1597761_T_C	819014	0.6232720207072241	0.0001447026366666335	0.5944198	4522	   0.10204082	   0.07681332607755824	   0.07729227077292271	   8.072481827377521e-06	   1.0474911	.99605	      140.8349	      0.000609261769720873
        def get_egene_OASIS(egene_pval_threshold=5e-3):
            result_df = pd.DataFrame(
                0,
                index=pathway_genes,
                columns=["geneid"] + list(OASIS_celltype_dict.keys()),
            )
            # Resolve IDs independently of OASIS significance so genes absent from
            # OASIS can still be found in our results and displayed with a black x.
            result_df["geneid"] = result_df.index.map(gene_name_to_id)
            for celltype, df in oasis_summaries.items():
                significant_genes = df.loc[df["pval_nominal"] < egene_pval_threshold, "gene"]
                result_df.loc[result_df.index.isin(significant_genes), celltype] = 1
            return result_df

        def get_oasis_gene_availability():
            """Mark genes present in each matching OASIS cell-type summary."""
            result_df = pd.DataFrame(
                0,
                index=pathway_genes,
                columns=list(OASIS_celltype_dict.keys()),
            )
            for celltype, df in oasis_summaries.items():
                result_df.loc[result_df.index.isin(df["gene"]), celltype] = 1
            return result_df

        # OASIS retains both replication tiers; CIMA uses only the strict threshold.
        oasis_egene_df_1e5 = get_egene_OASIS(egene_pval_threshold=1e-5)
        oasis_egene_df_5e3 = get_egene_OASIS(egene_pval_threshold=5e-3)
        oasis_gene_available_df = get_oasis_gene_availability()
        for i, row in oasis_egene_df_1e5.iterrows():
            gene = row.name
            if gene in manual_annot_gene_dict:
                oasis_egene_df_1e5.at[gene, "geneid"] = manual_annot_gene_dict.get(gene)

        _, all_summary_df = load_all_summary()
        # columns: QTDid,GENE,NSNP,H1SQ,H1SQSE,H2SQ,H2SQSE,COV,COV_PVAL,TAR_SNEFF,TAR_CNEFF,TAR_TNEFF,TAR_SeSNP,TAR_CeSNP,TAR_TeSNP,AUX_SNEFF,AUX_CNEFF,AUX_TNEFF,AUX_SeSNP,AUX_CeSNP,AUX_TeSNP,TISSUE_SNEFF,TISSUE_SeSNP

        def get_egene_type(ns, nc, nt):
            """
            Get eGene type based on SeSNP, CeSNP, TeSNP counts.
            Returns a string indicating the eGene type.
            1: SeSNP>0
            2: SeSNP=0, CeSNP>0
            3: SeSNP=0, CeSNP=0, TeSNP>0
            0: SeSNP=0, CeSNP=0, TeSNP=0
            """
            if ns > 0:
                return 1
            elif nc > 0:
                return 2
            elif nt > 0:
                return 3
            return 0

        def get_egene_ours():
            result_df = pd.DataFrame(
                0, index=oasis_egene_df_1e5.index, columns=["geneid"] + meta_data["QTDids"]
            )
            result_df.geneid = oasis_egene_df_1e5.geneid
            for qtdid in meta_data["QTDids"]:
                qtd_df = all_summary_df[all_summary_df["QTDid"] == qtdid]
                for row in oasis_egene_df_1e5.itertuples():
                    gene = row.geneid
                    if gene in qtd_df["GENE"].values:
                        ns = qtd_df[qtd_df["GENE"] == gene]["TAR_SeSNP"].values[0]
                        nc = qtd_df[qtd_df["GENE"] == gene]["TAR_CeSNP"].values[0]
                        nt = qtd_df[qtd_df["GENE"] == gene]["TAR_TeSNP"].values[0]
                        result_df.loc[row.Index, qtdid] = get_egene_type(ns, nc, nt)

            return result_df

        gene_qtd_df = get_egene_ours()
        for column in gene_qtd_df.columns[1:]:
            gene_qtd_df.rename(columns={column: meta_data["id2name"][column]}, inplace=True)
        gene_qtd_df.drop(columns=["geneid"], inplace=True)
        oasis_egene_df_1e5.drop(columns=["geneid"], inplace=True)
        oasis_egene_df_5e3.drop(columns=["geneid"], inplace=True)
        # remove no info row
        remove_row = gene_qtd_df.max(axis=1) <= 1
        gene_qtd_df = gene_qtd_df[~remove_row]
        # sort row by its sum
        gene_qtd_df = gene_qtd_df.loc[
            gene_qtd_df.sum(axis=1).sort_values(ascending=False).index
        ]

        name2id = {v: k for k, v in meta_data["id2name"].items()}

        # 2. Create a replication-marker DataFrame with the same shape as gene_qtd_df
        replicate_df = pd.DataFrame(0, index=gene_qtd_df.index, columns=gene_qtd_df.columns)
        replicate_available_df = pd.DataFrame(
            0, index=gene_qtd_df.index, columns=gene_qtd_df.columns
        )
        for study_name in replicate_df.columns:
            study_id = name2id[study_name]
            cell_type = meta_data["id2celltype"][study_id]
            # Broadcast the matched cell-type values from oasis_egene_df_5e3 to replicate_df
            replicate_df[study_name] = oasis_egene_df_5e3[cell_type]
            # Mark as 2 when the gene is significant in that cell type in oasis_egene_df_1e5
            replicate_df.loc[oasis_egene_df_1e5[cell_type] > 0, study_name] = 2
            replicate_available_df[study_name] = oasis_gene_available_df[cell_type]

        # 3. Prepare plotting parameters
        colors_list = ["#edede9"] + list(meta_data["Colors"].values())
        # colors_list[3] = "#64c2f4"
        replicate_symbol_color = "#982536"
        missing_symbol_color = "#000000"
        title = f"eGenes of {target_pathway}"
        cmap = mcolors.ListedColormap(colors_list)
        bounds = [-0.5, 0.5, 1.5, 2.5, 3.5]
        norm = mcolors.BoundaryNorm(bounds, cmap.N)

        # 4. Draw the plot
        num_genes, num_qtds = gene_qtd_df.shape
        cell_size = 0.5
        plt.figure(figsize=(num_qtds * cell_size + 3, num_genes * cell_size + 1))

        ax = sns.heatmap(
            gene_qtd_df,
            cmap=cmap,
            norm=norm,
            cbar=False,
            linewidths=6,
            square=True,
            linecolor="white",
        )

        # Missing-in-OASIS markers take priority over replication symbols.
        for y, gene in enumerate(gene_qtd_df.index):
            for x, study_name in enumerate(gene_qtd_df.columns):
                if gene_qtd_df.iat[y, x] <= 0:
                    continue
                if replicate_available_df.iat[y, x] == 0:
                    ax.text(
                        x + 0.5,
                        y + 0.5,
                        "x",
                        ha="center",
                        va="center",
                        color=missing_symbol_color,
                        fontsize=10,
                        fontweight="normal",
                    )
                elif replicate_df.iat[y, x] == 2:
                    ax.text(
                        x + 0.5,
                        y + 0.5,
                        "++",
                        ha="center",
                        va="center",
                        color=replicate_symbol_color,
                        fontsize=8,
                        fontweight=800,
                    )
                elif replicate_df.iat[y, x] == 1:
                    ax.text(
                        x + 0.5,
                        y + 0.5,
                        "+",
                        ha="center",
                        va="center",
                        color=replicate_symbol_color,
                        fontsize=8,
                        fontweight=800,
                    )

        plotted_missing = ((gene_qtd_df > 0) & (replicate_available_df == 0)).sum().sum()
        print(f"{target_pathway}: {plotted_missing} plotted cells absent from OASIS")

        # Define the ranges of cell-type groups
        celltype_ranges = {
            "Monocytes": (0, 3),
            "CD4+T_cells": (3, 3),
            "CD8+T_cells": (6, 2),
            "B_cells": (8, 1),
            "NK_cells": (9, 1),
        }

        # Draw cell-type backgrounds and top borders
        margin = 0.10
        for celltype, (x_start, width) in celltype_ranges.items():
            ax.add_patch(
                Rectangle(
                    (x_start, 0),
                    width,
                    num_genes,
                    facecolor=meta_data["celltype_colors"][celltype],
                    edgecolor="none",
                    alpha=0.15,
                )
            )
            ax.hlines(
                y=-0.05,
                xmin=x_start + margin,
                xmax=x_start + width - margin,
                colors=meta_data["celltype_colors"][celltype],
                linewidth=6,
                clip_on=False,
                zorder=5,
            )
            # Add cell-type labels
            ax.text(
                x_start + width / 2,
                -0.15,
                label_name_shorten[celltype],
                color="#000000",
                fontsize=14,
                ha="center",
                va="bottom",
            )

        # 5. Create a custom legend
        class SymbolPatch(Patch):
            def __init__(self, symbol="", symbol_color="#000000", **kwargs):
                super().__init__(**kwargs)
                self.symbol = symbol
                self.symbol_color = symbol_color

        class SquareSymbolHandler(HandlerPatch):
            def create_artists(
                self,
                legend,
                orig_handle,
                xdescent,
                ydescent,
                width,
                height,
                fontsize,
                trans,
            ):
                # Draw the background square
                center = 0.5 * width, 0.5 * height
                size = min(width, height)
                rect = plt.Rectangle(
                    (center[0] - size / 2, center[1] - size / 2),
                    size,
                    size,
                    facecolor=orig_handle.get_facecolor(),
                    edgecolor=orig_handle.get_edgecolor(),
                    linewidth=orig_handle.get_linewidth(),
                    transform=trans,
                )

                artists = [rect]

                # Draw text if the symbol attribute is nonempty
                if orig_handle.symbol:
                    # Use the same text settings as the heatmap annotations
                    text_artist = plt.Text(
                        center[0],
                        center[1],
                        orig_handle.symbol,
                        ha="center",
                        va="center",
                        color=orig_handle.symbol_color,
                        fontsize=12,  # Match size in annot_kws
                        fontweight="normal" if orig_handle.symbol == "x" else 800,
                        transform=trans,
                    )
                    artists.append(text_artist)

                return artists

        # Use the same replication and missing-data symbols as the heatmap.
        legend_elements = [
            SymbolPatch(facecolor=colors_list[1], label=f"Identified by BBJ"),
            SymbolPatch(
                facecolor=colors_list[2],
                label=f"Newly Identified by {meta_data['method_name'][1]}",
            ),
            SymbolPatch(
                facecolor=colors_list[3],
                label=f"Newly Identified by {meta_data['method_name'][2]}",
            ),
            SymbolPatch(
                symbol="+",
                facecolor="white",
                edgecolor="white",
                label=r"Replicated in OASIS ($p < 5 \times 10^{-3}$)",
                symbol_color=replicate_symbol_color,
            ),
            SymbolPatch(
                symbol="++",
                facecolor="white",
                edgecolor="white",
                label=r"Replicated in OASIS ($p < 10^{-5}$)",
                symbol_color=replicate_symbol_color,
            ),
            SymbolPatch(
                symbol="x",
                facecolor="white",
                edgecolor="white",
                label="Not present in OASIS replicate summary",
                symbol_color=missing_symbol_color,
            ),
        ]

        plt.legend(
            handles=legend_elements,
            handler_map={Patch: SquareSymbolHandler(), SymbolPatch: SquareSymbolHandler()},
            loc="upper left",
            bbox_to_anchor=(1.02, 1),
            title="eGene Type",
            handlelength=1.5,
            handleheight=1.5,
            frameon=False,
        )

        # 6. Adjust and save the figure
        # plt.xlabel("Study", fontsize=12)
        plt.ylabel("Gene", fontsize=12)
        # ax.set_yticklabels(ax.get_yticklabels(), style="italic")
        GENE_LABEL_SIZE = 12  # Start with 12; increase to 13 or 14 if needed

        ax.tick_params(axis="y", labelsize=GENE_LABEL_SIZE)

        for tick in ax.get_yticklabels():
            tick.set_fontsize(GENE_LABEL_SIZE)
            tick.set_fontstyle("italic")
            tick.set_rotation(0)
        plt.title(title, fontsize=14, y=1.05)
        ax.set_xticklabels(
            ax.get_xticklabels(),
            rotation=45,
            ha="right",
            fontsize=10,
            rotation_mode="anchor",
        )
        ax.tick_params(axis="both", which="both", length=0)  # Remove ticks
        plt.tight_layout(rect=[0, 0, 0.85, 1])  # Reserve space for the legend
        plt.savefig(
            f"{save_path}/{title.replace(' ', '_').replace(',', '')}.pdf",
            dpi=300,
            bbox_inches="tight",
        )
        print(f"img save to {save_path}/{title.replace(' ', '_').replace(',', '')}.pdf")
        plt.close("all")

    # %%


def main(cohort="EAS_eQTLGen"):
    """Regenerate the manuscript oasis pathway egenes panels."""
    check_cohort(cohort)
    if cohort != "EAS_eQTLGen":
        raise ValueError("This manuscript experiment uses EAS_eQTLGen only")
    _generate()
    plt.close("all")
    return sorted((Path(save_path) / "pathway").glob("*.pdf"))


if __name__ == "__main__":
    main()
