"""
Reads in the summary_confidences.json files in the folders exported by AlphaFold3 to
collect confidence scores and export them into a centralized CSV.
"""

import os
import re
import json
import glob
import pandas as pd
from dotenv import load_dotenv

NAME_CONVERSION = {
    "exp": "Experimental Group",
    "positive": "Positive Control",
    "negative": "Negative Control",
    "cmyb": "c-Myb",
    "full": "Full",
    "dbd": "DBD",
    "notdbd": "Not DBD",
    "r1": "R1",
    "r2r3": "R2R3",
    "wt": "wildtype",
    "sub": "substitution",
    "sub1": "substitution 1",
    "sub2": "substitution 2",
    "scr": "scrambled",
    "syn": "synthetic",
    "cdk1": "CDK1",
    "pr264": "PR264",
    "1mse": "1MSE",
    "na": None
}

PATTERN = re.compile(
    r"^(?P<experiment_type>exp|positive|negative)"
    r"_(?P<protein>cmyb)"
    r"_(?P<protein_mutation>wt|sub|sub1|sub2)"
    r"_(?P<protein_part>full|dbd|notdbd|r1|r2r3)"
    r"_(?P<gene>cdk1|pr264|1mse|mim1)"
    r"_(?P<gene_mutation>wt|sub|scr|syn)"
    r"_(?P<binding_site_id>na|[a-z])$"
)

def parse_folder_names(root_folder: str) -> dict:
    m = PATTERN.match(root_folder)
    if not m:
        raise ValueError(f"Folder name does not align with expected format: {root_folder}")
    experiment_info = {
        col_name: NAME_CONVERSION.get(short_key, short_key.upper())
        for col_name, short_key in m.groupdict().items()
    }
    return experiment_info

def read_confidences(file_path: str) -> dict:
    with open(file_path) as f:
        content = json.load(f)

    chain_pair_ipTM = content["chain_pair_iptm"]
    chain_pair_pae_min = content["chain_pair_pae_min"]

    info = {
        "protein_iptm": content["chain_iptm"][0],
        "iptm_prot_dna1": chain_pair_ipTM[0][1],
        "iptm_prot_dna2": chain_pair_ipTM[0][2],
        "pae_min_prot_dna1": (chain_pair_pae_min[0][1] + chain_pair_pae_min[1][0]) / 2,
        "pae_min_prot_dna2": (chain_pair_pae_min[0][2] + chain_pair_pae_min[2][0]) / 2,
        "protein_ptm": content["chain_ptm"][0],
        "iptm": content["iptm"],
        "ptm": content["ptm"],
        "ranking_score": content["ranking_score"],
        "fraction_disordered": content["fraction_disordered"],
        "has_clash": content["has_clash"],
    }

    return info

def get_summary_confidences(root_folder: str) -> pd.DataFrame:
    rows = []
    for experiment_folder in sorted(os.listdir(root_folder)):
        exp_path = os.path.join(root_folder, experiment_folder)
        if not os.path.isdir(exp_path):
            continue

        exp_metadata = parse_folder_names(experiment_folder)
        exp_metadata["folder_name"] = experiment_folder

        summ_conf_files = glob.glob(os.path.join(exp_path, "*summary_confidences_*.json"))
        if not summ_conf_files:
            raise ValueError(f"No summary_confidences.json files found in {exp_path}")

        for conf_file in sorted(summ_conf_files):
            model_num = int(re.search(r"summary_confidences_(\d+)\.json$", conf_file)[1])
            rows.append({**exp_metadata, "model_number": model_num, **read_confidences(conf_file)})

    df = pd.DataFrame(rows)
    df.to_csv("af3_interface_confidences.csv", index=False)

    return df

if __name__ == "__main__":
    load_dotenv()
    # grab the folder containing AF3 export folders from all experiments
    af_folders_path = os.getenv("AF_EXPORT_PATH")

    if not af_folders_path:
        raise SystemExit("AF_EXPORT_PATH is not set in .env")

    get_summary_confidences(af_folders_path)