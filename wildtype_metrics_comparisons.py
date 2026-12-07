import pandas as pd
from pathlib import Path
from utils import plot_bar_by_part, plot_scatter

if __name__ == "__main__":
    interface_confidences = "af3_interface_confidences.csv"
    af3_confidences_df = pd.read_csv(interface_confidences)
    df = af3_confidences_df[af3_confidences_df["model_number"] == 0].copy()  # use model 0 metrics

    df["ipTM_prot_dna_avg"] = df[["iptm_prot_dna1", "iptm_prot_dna2"]].mean(axis=1)
    df["min_min_pae"] = df[["pae_min_prot_dna1", "pae_min_prot_dna2"]].min(axis=1)

    # Plot 1: Comparison of Protein Part ipTM against 13 Binding Sites
    title = "Comparison of Protein Part ipTM against 13 Binding Sites"
    output_path = Path(f"figures/scatterplots/{title}")

    x_label = "Protein Part"
    x_col = "protein_part"

    plot_df = df.copy()
    plot_df = plot_df.query("experiment_type == 'Experimental Group' or protein_part == 'Not DBD'")
    order = ["Full", "DBD", "R2R3", "R1", "Not DBD"]

    plot_scatter(
        df=plot_df,
        x_col=x_col,
        y_col="ipTM_prot_dna_avg",
        title=title,
        x_label=x_label,
        y_label="Mean ipTM (Protein–DNA1 & DNA2)",
        output_path=output_path,
        order=order,
        median=True
    )

    # Plot 2: Comparison of Protein Part min PAE against 13 Binding Sites
    title = "Comparison of Protein Part min PAE against 13 Binding Sites"
    output_path = Path(f"figures/scatterplots/{title}")

    plot_scatter(
        df=plot_df,
        x_col=x_col,
        y_col="min_min_pae",
        title=title,
        x_label=x_label,
        y_label="Min Predicted Aligned Error",
        output_path=output_path,
        order=order,
        median=True
    )

    # Plot 3: ipTM by protein part
    title = "Protein-DNA ipTM by Gene and Binding Site"
    plot_bar_by_part(
        df=plot_df,
        y_col="ipTM_prot_dna_avg",
        title=title,
        y_label="Mean ipTM",
        output_path=Path(f"figures/barplots/{title}"),
        order=order,
    )

    # Plot 4: min PAE by protein part
    title = "Protein-DNA min PAE by Gene and Binding Site"
    plot_bar_by_part(
        df=plot_df,
        y_col="min_min_pae",
        title=title,
        y_label="Min PAE",
        output_path=Path(f"figures/barplots/{title}"),
        order=order,
        ascending=True
    )

    # Plot 5: Zoom in of plot 4
    title = "Enlarged comparison of Protein Part min PAE against 13 Binding Sites"
    output_path = Path(f"figures/scatterplots/{title}")

    zoom_df = plot_df.query("experiment_type == 'Experimental Group' and protein_part != 'R1'")
    order = ["Full", "DBD", "R2R3"]

    plot_scatter(
        df=zoom_df,
        x_col=x_col,
        y_col="min_min_pae",
        title=title,
        x_label=x_label,
        y_label="Min Predicted Aligned Error",
        output_path=output_path,
        order=order,
        median=True,
        display=True,
        save=True
    )