import pandas as pd
from pathlib import Path
from utils import plot_bar, plot_scatter

name_converter = {
        "Positive Control": "P",
        "Negative Control": "N",
        "wildtype": "wild",
        "substitution": "sub",
        "substitution 1": "sub 1",
        "substitution 2": "sub 2",
        "synthetic": "syn"
    }


def get_name(col):
    return mutant_cmyb_df[col].map(name_converter).fillna(mutant_cmyb_df[col].astype(str))


if __name__ == "__main__":
    interface_confidences = "af3_interface_confidences.csv"
    af3_confidences_df = pd.read_csv(interface_confidences)
    df = af3_confidences_df[af3_confidences_df["model_number"] == 0].copy()  # use model 0 metrics

    df["ipTM_prot_dna_avg"] = df[["iptm_prot_dna1", "iptm_prot_dna2"]].mean(axis=1)
    df["min_min_pae"] = df[["pae_min_prot_dna1", "pae_min_prot_dna2"]].min(axis=1)

    # ==============================================================================
    # Plot 1: Plot ipTM for mutant c-Myb (Only Negative Control Sub 1)
    mutant_cmyb_df = df[(df["gene"] == "MIM1") & (df["protein_mutation"] != "substitution 2") &
                        (df["gene_mutation"] == "wildtype")].copy()

    mutant_cmyb_df["exp_name"] = (
            get_name("experiment_type")
            + " c-Myb: " + get_name("protein_mutation")
            + ", mim-1: " + get_name("gene_mutation")
    )

    exp_order = ["Positive Control", "Negative Control"]
    protein_mutation_order = ["wildtype", "substitution", "substitution 1", "substitution 2"]
    gene_mutation_order = ["wildtype", "synthetic"]

    for col, categories in [
        ("experiment_type", exp_order),
        ("protein_mutation", protein_mutation_order),
        ("gene_mutation", gene_mutation_order),
    ]:
        mutant_cmyb_df[col] = pd.Categorical(mutant_cmyb_df[col], categories=categories, ordered=True)

    mutant_cmyb_df = mutant_cmyb_df.sort_values(["experiment_type", "gene_mutation", "protein_mutation"])

    title = "Mutant Protein-DNA ipTM (Negative Control 1)"
    order = ["Full", "DBD", "R2R3"]

    x_label = "Protein Part"
    x_col = "protein_part"

    plot_bar(
        df=mutant_cmyb_df,
        x_col=x_col,
        y_col="ipTM_prot_dna_avg",
        title=title,
        x_label=x_label,
        y_label="Mean ipTM",
        tick_col="exp_name",
        color_col="exp_name",
        output_path=Path(f"figures/barplots/{title}"),
        order=order,
        display=False,
        save=True
    )

    # Plot 2: Plot min PAE for mutant c-Myb (Only Negative Control Sub 1)
    title = "Mutant Protein-DNA min PAE (Negative Control 1)"
    plot_bar(
        df=mutant_cmyb_df,
        x_col=x_col,
        y_col="min_min_pae",
        title=title,
        x_label=x_label,
        y_label="Min PAE",
        tick_col="exp_name",
        color_col="exp_name",
        output_path=Path(f"figures/barplots/{title}"),
        order=order,
        display=False,
        save=True
    )

    # ==============================================================================
    # Plot 3: Plot ipTM for mutant c-Myb (Only Negative Control 2)
    mutant_cmyb_df = df[(df["gene"] == "MIM1") & (df["protein_mutation"] != "substitution 1") &
                        (df["gene_mutation"] == "synthetic")].copy()

    mutant_cmyb_df["exp_name"] = (
            get_name("experiment_type")
            + " c-Myb: " + get_name("protein_mutation")
            + ", mim-1: " + get_name("gene_mutation")
    )

    exp_order = ["Positive Control", "Negative Control"]
    protein_mutation_order = ["wildtype", "substitution", "substitution 1", "substitution 2"]
    gene_mutation_order = ["wildtype", "synthetic"]

    for col, categories in [
        ("experiment_type", exp_order),
        ("protein_mutation", protein_mutation_order),
        ("gene_mutation", gene_mutation_order),
    ]:
        mutant_cmyb_df[col] = pd.Categorical(mutant_cmyb_df[col], categories=categories, ordered=True)

    mutant_cmyb_df = mutant_cmyb_df.sort_values(["experiment_type", "gene_mutation", "protein_mutation"])

    title = "Mutant Protein-DNA ipTM (Negative Control 2)"
    order = ["Full", "DBD", "R2R3"]

    x_label = "Protein Part"
    x_col = "protein_part"

    plot_bar(
        df=mutant_cmyb_df,
        x_col=x_col,
        y_col="ipTM_prot_dna_avg",
        title=title,
        x_label=x_label,
        y_label="Mean ipTM",
        tick_col="exp_name",
        color_col="exp_name",
        output_path=Path(f"figures/barplots/{title}"),
        order=order,
        display=False,
        save=True
    )

    # Plot 4: Plot min PAE for mutant c-Myb (Only Negative Control 2)
    title = "Mutant Protein-DNA min PAE (Negative Control 2)"
    plot_bar(
        df=mutant_cmyb_df,
        x_col=x_col,
        y_col="min_min_pae",
        title=title,
        x_label=x_label,
        y_label="Min PAE",
        tick_col="exp_name",
        color_col="exp_name",
        output_path=Path(f"figures/barplots/{title}"),
        order=order,
        display=False,
        save=True
    )

    # ==============================================================================
    # Plot 5: The difference in ipTM for mutant c-Myb
    # wide = mutant_cmyb_df.pivot_table(
    #     index=["gene", "binding_site_id", "protein_part"],
    #     columns="gene_mutation",
    #     values=["ipTM_prot_dna_avg", "min_min_pae"],
    # )
    #
    # diff_df = pd.DataFrame({
    #     "ipTM_diff": wide["ipTM_prot_dna_avg"]["wildtype"] - wide["ipTM_prot_dna_avg"]["substitution"],
    #     "pae_diff": wide["min_min_pae"]["wildtype"] - wide["min_min_pae"]["substitution"],
    # }).reset_index().dropna()
    #
    # title = "Mutant Protein-DNA ipTM difference"
    # plot_scatter(
    #     df=diff_df,
    #     x_col=x_col,
    #     y_col="ipTM_diff",
    #     title=title,
    #     x_label=x_label,
    #     y_label="Δ Mean ipTM (WT − mutant)",
    #     output_path=Path(f"figures/scatterplots/{title}"),
    #     order=order,
    #     median=True,
    #     display=False,
    #     save=True
    # )
    #
    # # Plot 6: The difference in min PAE for mutant c-Myb
    # title = "Mutant Protein-DNA min PAE difference"
    # plot_scatter(
    #     df=diff_df,
    #     x_col=x_col,
    #     y_col="pae_diff",
    #     title=title,
    #     x_label=x_label,
    #     y_label="Δ Min PAE (WT − mutant)",
    #     output_path=Path(f"figures/scatterplots/{title}"),
    #     order=order,
    #     median=True,
    #     display=False,
    #     save=True
    # )
