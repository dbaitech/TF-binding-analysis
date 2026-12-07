import pandas as pd
from pathlib import Path
from utils import plot_bar, plot_scatter

if __name__ == "__main__":
    interface_confidences = "af3_interface_confidences.csv"
    af3_confidences_df = pd.read_csv(interface_confidences)
    df = af3_confidences_df[af3_confidences_df["model_number"] == 0].copy()  # use model 0 metrics

    df["ipTM_prot_dna_avg"] = df[["iptm_prot_dna1", "iptm_prot_dna2"]].mean(axis=1)
    df["min_min_pae"] = df[["pae_min_prot_dna1", "pae_min_prot_dna2"]].min(axis=1)

    plt_df = df.query("experiment_type == 'Experimental Group' or protein_part == 'Not DBD'").copy()

    # ==============================================================================
    # Plot 1: Plot Negative control with mutant DNA (ipTM)
    mutant_dna_df = df.query("experiment_type == 'Negative Control' and gene_mutation == 'substitution'").copy()
    keys = mutant_dna_df[["gene", "binding_site_id"]].drop_duplicates()
    experimental_df = df.query("experiment_type == 'Experimental Group'").merge(keys,
                                                                                on=["gene", "binding_site_id"],
                                                                                how="inner")
    mutant_dna_df = pd.concat([mutant_dna_df, experimental_df], ignore_index=True)
    mutant_dna_df["gene_site"] = (mutant_dna_df["gene_mutation"].astype(str) + " " +
                                  mutant_dna_df["gene"].astype(str) + " " +
                                  mutant_dna_df["binding_site_id"].astype(str))
    mutation_rank = {"wildtype": 0, "substitution": 1}
    mutant_dna_df = mutant_dna_df.sort_values(
        ["gene", "binding_site_id", "gene_mutation"],
        key=lambda s: s.map(mutation_rank) if s.name == "gene_mutation" else s,
    )

    title = "Protein-Mutant DNA ipTM"
    order = ["Full", "DBD", "R2R3"]

    x_label = "Protein Part"
    x_col = "protein_part"

    plot_bar(
        df=mutant_dna_df,
        x_col=x_col,
        y_col="ipTM_prot_dna_avg",
        title=title,
        x_label=x_label,
        y_label="Mean ipTM",
        tick_col="gene_site",
        color_col="gene_site",
        output_path=Path(f"figures/barplots/{title}"),
        order=order,
        display=False,
        save=True
    )

    # Plot 2: Plot Negative control with mutant DNA (min PAE)
    title = "Protein-Mutant DNA min PAE"
    plot_bar(
        df=mutant_dna_df,
        x_col=x_col,
        y_col="min_min_pae",
        title=title,
        x_label=x_label,
        y_label="Min PAE",
        tick_col="gene_site",
        color_col="gene_site",
        output_path=Path(f"figures/barplots/{title}"),
        order=order,
        display=False,
        save=True
    )

    # ==============================================================================
    # Plot 3: The difference in ipTM for mutant DNA
    wide = mutant_dna_df.pivot_table(
        index=["gene", "binding_site_id", "protein_part"],
        columns="gene_mutation",
        values=["ipTM_prot_dna_avg", "min_min_pae"],
    )

    diff_df = pd.DataFrame({
        "ipTM_diff": wide["ipTM_prot_dna_avg"]["wildtype"] - wide["ipTM_prot_dna_avg"]["substitution"],
        "pae_diff": wide["min_min_pae"]["wildtype"] - wide["min_min_pae"]["substitution"],
    }).reset_index().dropna()

    title = "Protein-Mutant DNA ipTM difference"
    plot_scatter(
        df=diff_df,
        x_col=x_col,
        y_col="ipTM_diff",
        title=title,
        x_label=x_label,
        y_label="Δ Mean ipTM (WT − mutant)",
        output_path=Path(f"figures/scatterplots/{title}"),
        order=order,
        median=True,
        display=False,
        save=True
    )

    # Plot 4: The difference in min PAE for mutant DNA
    title = "Protein-Mutant DNA min PAE difference"
    plot_scatter(
        df=diff_df,
        x_col=x_col,
        y_col="pae_diff",
        title=title,
        x_label=x_label,
        y_label="Δ Min PAE (WT − mutant)",
        output_path=Path(f"figures/scatterplots/{title}"),
        order=order,
        median=True,
        display=False,
        save=True
    )
