# TF Binding Analysis Project

This repository contains the data and code to generate plots for my analysis of AlphaFold3's prediction of protein-DNA binding for the human c-Myb transcription factor found in`TF_Binding_Analysis_Final_Report.pdf`.

## Guide:
`data`
- `cmyb_folds`: all AF3 predictions
- `comparison_of_cdk1_a_wt_to_mutant_dna`: files exported from the PDB Pairwise Structure Alignment tool
- `human_c_myb_protein.fasta` and `mouse_c_myb_protein.fasta` are just the protein sequences for human and mouse c-Myb

`figures`
- Contains the scatterplots and barplots presented in my paper

`read_data.py`
- This file reads in the data from `data/cmyb_folds` and creates `af3_interface_confidences.csv` which is used by the analysis files

`wildtype_metrics_comparisons.py`
- Creates the bar and scatter plots for the AF3 predictions on wildtype human c-Myb (including various truncations: full protein, DBD, R2R3, R1 and non-DBD) and thirteen wildtype binding sites (2 from CDK1 human promoter and 11 from PR264 human promoter)

`mutant_cmyb_analysis.py`
- Creates the bar and scatter plots from the AF3 predictions on mutant c-Myb (includes wildtype, positive and negative controls)

`mutant_dna_analysis.py`
- Creates the bar and scatter plots from the AF3 predictions on mutant DNA

`scrambled_dna_analysis.py`
- Creates the bar and scatter plots from the AF3 predictions on scrambled DNA

`results_analysis.ipynb`
- A Jupyter Notebook used for looking into specifics

`utils.py`
- Contains reusable bar and scatter plot functions
