#!/usr/bin/env python3
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.preprocessing import MinMaxScaler
import os
import argparse

def process_sample(sample_id, variants_expression_path, purecn_path, output_dir):
    # Ensure output_dir is a string and strip whitespace
    output_dir = str(output_dir).strip()
    os.makedirs(output_dir, exist_ok=True)

    # Load data
    df1 = pd.read_csv(str(variants_expression_path).strip())
    df2 = pd.read_csv(str(purecn_path).strip())
    df2["chr_pos"] = df2["chr"].astype(str) + "_" + df2["start"].astype(str)

    # Merge
    merged_df = pd.merge(df1, df2, on="chr_pos", how="left").drop_duplicates()
    print(f"[{sample_id}] Rows after deduplication: {len(merged_df)}")

    # Visualize key columns
    cols_to_plot = ["transcript_expression", "binding_rank", "CELLFRACTION"]
    fig, axes = plt.subplots(1, len(cols_to_plot), figsize=(5 * len(cols_to_plot), 4))
    for ax, col in zip(axes, cols_to_plot):
        if col in merged_df.columns:
            data = merged_df[col].dropna()
            if col == "CELLFRACTION":
                data = data[(data >= 0) & (data <= 1)]
            ax.hist(data, bins=30, edgecolor="black", alpha=0.7)
            ax.set_title(f"{col} histogram")
            ax.set_xlabel("Value")
            ax.set_ylabel("Count")
    plt.tight_layout()
    plt.savefig(os.path.join(output_dir, f"{sample_id}_key_columns_hist.png"))
    plt.close()

    # Select columns
    cols_of_interest = [
        "chr_pos", "REF_x", "ALT_x", "gene_symbol", "sequence", "gene_id",
        "transcript_id", "protein_id", "variant_type", "hla_allele",
        "binding_affinity", "transcript_expression", "binding_rank", "CELLFRACTION"
    ]
    selected_df = merged_df[[c for c in cols_of_interest if c in merged_df.columns]].copy()

    # Variant filtering
    preferred_types = ["frameshift_variant", "inframe_deletion", "missense_variant"]
    filtered_df = selected_df[selected_df["variant_type"].isin(preferred_types)].copy()

    # Optional: Skip scoring if not needed
    # If you want to compute normalized features and scores, uncomment below
    # scaler = MinMaxScaler()
    # filtered_df[["transcript_expression_norm", "binding_rank_norm"]] = scaler.fit_transform(
    #     filtered_df[["transcript_expression", "binding_rank"]]
    # )
    # cf_notna = filtered_df["CELLFRACTION"].notna()
    # filtered_df.loc[cf_notna, "CELLFRACTION_norm"] = MinMaxScaler().fit_transform(
    #     filtered_df.loc[cf_notna, ["CELLFRACTION"]]
    # )
    # filtered_df["priority_score"] = np.where(
    #     filtered_df["CELLFRACTION"].notna(),
    #     filtered_df["transcript_expression_norm"]
    #     + filtered_df["CELLFRACTION_norm"]
    #     + (1 - filtered_df["binding_rank_norm"]),
    #     filtered_df["transcript_expression_norm"] + (1 - filtered_df["binding_rank_norm"]),
    # )

    # Save filtered variants
    filtered_df.to_csv(os.path.join(output_dir, f"{sample_id}_filtered_variants.csv"), index=False)
    print(f"[{sample_id}] Saved filtered variants to {output_dir}")


def main():
    parser = argparse.ArgumentParser(description="Process multiple samples")
    parser.add_argument("--samplesheet", required=True,
                        help="CSV file with columns: sample_id, variants_expression, purecn_path, output_dir")
    parser.add_argument("--sep", default=",", help="Separator for samplesheet CSV (default: ,)")
    args = parser.parse_args()

    # Force path columns to string to avoid float issues
    samples_df = pd.read_csv(
        args.samplesheet,
        sep=args.sep,
        dtype={
            "sample_id": str,
            "variants_expression": str,
            "purecn_path": str,
            "output_dir": str
        }
    )

    required_cols = {"sample_id", "variants_expression", "purecn_path", "output_dir"}
    missing = required_cols - set(samples_df.columns)
    if missing:
        raise ValueError(f"Samplesheet is missing required columns: {missing}")

    for _, row in samples_df.iterrows():
        sample_id = str(row["sample_id"]).strip()
        variants_expression_path = str(row["variants_expression"]).strip()
        purecn_path = str(row["purecn_path"]).strip()
        output_dir = str(row["output_dir"]).strip()
        process_sample(sample_id, variants_expression_path, purecn_path, output_dir)


if __name__ == "__main__":
    main()
