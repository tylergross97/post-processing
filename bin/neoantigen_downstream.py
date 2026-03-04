#!/usr/bin/env python3
import argparse
import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
import warnings

warnings.filterwarnings("ignore")


def load_data(variants_expression_path, binding_predictions_path):
    variants_expression = pd.read_csv(variants_expression_path)
    binding_predictions = pd.read_csv(binding_predictions_path, sep="\t")
    return variants_expression, binding_predictions


def plot_expression_density(df, outdir, suffix=""):
    plt.figure(figsize=(10, 6))
    sns.kdeplot(df["Expression"], fill=True)
    plt.title(f"Density Plot of Expression Levels{suffix}")
    plt.xlabel("Expression Level")
    plt.ylabel("Density")
    plt.savefig(
        os.path.join(outdir, f"expression_density{suffix}.png"),
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()


def plot_allele_frequency(df, outdir):
    plt.figure(figsize=(10, 6))
    sns.kdeplot(df["AF"], fill=True)
    plt.title("Density Plot of Allele Frequencies of PASSED variants")
    plt.xlabel("AF")
    plt.ylabel("Density")
    plt.savefig(
        os.path.join(outdir, "allele_frequency_passed.png"),
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()


def plot_consequence_count(df, outdir):
    plt.figure(figsize=(12, 8))
    sns.countplot(
        data=df,
        y="Consequence",
        order=df["Consequence"].value_counts().index,
    )
    plt.title("Count of Variants by Consequence (Filtered Data)")
    plt.xlabel("Count")
    plt.ylabel("Consequence")
    plt.savefig(
        os.path.join(outdir, "consequence_count.png"), dpi=300, bbox_inches="tight"
    )
    plt.close()


def plot_true_binders_rank(true_binders, outdir):
    plt.figure(figsize=(10, 6))
    sns.kdeplot(true_binders["rank"], fill=True)
    plt.title("Density Plot of Rank of True Binders")
    plt.xlabel("Rank")
    plt.ylabel("Density")
    plt.savefig(
        os.path.join(outdir, "true_binders_rank_density.png"),
        dpi=300,
        bbox_inches="tight",
    )
    plt.close()


def preprocess_variants_binding(variants_expression, binding_predictions):
    # Rename 'CHROM' to 'chr' if needed
    if "CHROM" in variants_expression.columns:
        variants_expression = variants_expression.rename(columns={"CHROM": "chr"})

    # Ensure 'chr' column starts with 'chr' prefix
    variants_expression["chr"] = variants_expression["chr"].apply(
        lambda x: "chr" + str(x).replace("chr", "") if pd.notnull(x) else x
    )
    variants_expression["POS_int"] = variants_expression["POS"].astype(int)

    binding_predictions["chr"] = binding_predictions["chr"].apply(
        lambda x: "chr" + str(x).replace("chr", "") if pd.notnull(x) else x
    )
    binding_predictions["pos_int"] = pd.to_numeric(
        binding_predictions["pos"], errors="coerce"
    ).astype("Int64")

    binding_predictions["chr"] = (
        binding_predictions["chr"].astype(str).str.replace(".0", "", regex=False)
    )

    variants_expression = variants_expression.drop("POS", axis=1)
    binding_predictions = binding_predictions.drop("pos", axis=1)

    variants_expression = variants_expression.rename(columns={"POS_int": "POS"})
    binding_predictions = binding_predictions.rename(columns={"pos_int": "POS"})

    # No need to rename 'CHROM' to 'chr' here; already done earlier

    return variants_expression, binding_predictions


def merge_and_clean(
    variants_expression_filtered,
    strong_true_binders,
    outdir,
    columns_to_keep_and_rename,
):
    # Merge
    merged_df = pd.merge(
        variants_expression_filtered,
        strong_true_binders,
        left_on="Gene",
        right_on="gene_symbol",
        how="inner",
    )
    merged_df.to_csv(os.path.join(outdir, "merged_df.csv"), index=False)

    # Redundant column checks and cleaning
    redundant_cols = []
    for i in range(len(merged_df.columns)):
        for j in range(i + 1, len(merged_df.columns)):
            col1 = merged_df.columns[i]
            col2 = merged_df.columns[j]
            if col1 != col2 and merged_df[col1].equals(merged_df[col2]):
                redundant_cols.append((col1, col2))

    redundant_cols_dtype_check = []
    cols = merged_df.columns
    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            col1_name = cols[i]
            col2_name = cols[j]
            if col1_name != col2_name:
                col1_values = merged_df[col1_name].astype(str)
                col2_values = merged_df[col2_name].astype(str)
                if col1_values.equals(col2_values):
                    redundant_cols_dtype_check.append(
                        (
                            col1_name,
                            col2_name,
                            str(merged_df[col1_name].dtype),
                            str(merged_df[col2_name].dtype),
                        )
                    )

    all_redundant_pairs = redundant_cols + [
        (pair[0], pair[1]) for pair in redundant_cols_dtype_check
    ]
    cols_to_drop = set()
    cols_to_keep = set()
    for col1, col2 in all_redundant_pairs:
        if (
            col1 not in cols_to_keep
            and col1 not in cols_to_drop
            and col2 not in cols_to_keep
            and col2 not in cols_to_drop
        ):
            cols_to_keep.add(col1)
            cols_to_drop.add(col2)
        elif col1 in cols_to_keep:
            cols_to_drop.add(col2)
        elif col2 in cols_to_keep:
            cols_to_drop.add(col1)
        elif col1 in cols_to_drop:
            cols_to_keep.add(col2)
            cols_to_drop.remove(col1)
        elif col2 in cols_to_drop:
            cols_to_keep.add(col1)
            cols_to_drop.remove(col2)
    cols_to_drop_list = list(cols_to_drop)
    merged_df_cleaned = merged_df.drop(columns=cols_to_drop_list)

    # Final column selection and renaming
    existing_cols = [
        col
        for col in columns_to_keep_and_rename.keys()
        if col in merged_df_cleaned.columns
    ]
    merged_df_final2 = merged_df_cleaned[existing_cols].rename(
        columns={col: columns_to_keep_and_rename[col] for col in existing_cols}
    )
    desired_order = [
        col
        for col in columns_to_keep_and_rename.values()
        if col in merged_df_final2.columns
    ]
    merged_df_final2 = merged_df_final2[desired_order]

    merged_df_final2.to_csv(os.path.join(outdir, "merged_df_final2.csv"), index=False)
    return merged_df_final2


def process_neoantigen_downstream(
    variants_expression_path, binding_predictions_path, outdir
):
    os.makedirs(outdir, exist_ok=True)
    variants_expression, binding_predictions = load_data(
        variants_expression_path, binding_predictions_path
    )

    # Rename CHROM to chr early so downstream code works
    if "CHROM" in variants_expression.columns:
        variants_expression.rename(columns={"CHROM": "chr"}, inplace=True)

    # --- VEP annotation check ---
    required_vep_columns = ["Gene", "Transcript_ID", "Consequence"]
    missing_vep = [
        col for col in required_vep_columns if col not in variants_expression.columns
    ]
    empty_vep = [
        col
        for col in required_vep_columns
        if col in variants_expression.columns
        and variants_expression[col].dropna().empty
    ]
    # Raise error if VEP annotation is missing or empty
    if missing_vep:
        raise ValueError(
            f"Input file '{variants_expression_path}' is not VEP annotated. "
            f"Missing columns: {', '.join(missing_vep)}; "
            f"Empty columns: {', '.join(empty_vep)}"
        )

    # Info
    variants_expression.info()
    binding_predictions.info()

    # Clean and filter
    nan_expression_count = variants_expression["Expression"].isnull().sum()
    print(
        f"Number of rows with NaN values in 'Expression' column: {nan_expression_count}"
    )

    variants_expression_cleaned = variants_expression.dropna(subset=["Expression"])
    print(
        "Number of rows after removing NaN values in 'Expression':",
        len(variants_expression_cleaned),
    )

    # --- SAVE UNFILTERED CLEANED TABLE ---
    variants_expression_cleaned.to_csv(
        os.path.join(outdir, "variants_expression_unfiltered.csv"), index=False
    )

    # ADD chr_pos BEFORE filtering so it stays in filtered df
    variants_expression_cleaned["chr_pos"] = (
        variants_expression_cleaned["chr"].astype(str)
        + "_"
        + variants_expression_cleaned["POS"].astype(str)
    )

    plot_expression_density(variants_expression_cleaned, outdir)

    variants_expression_filtered = variants_expression_cleaned[
        (variants_expression_cleaned["Filter"].str.contains("PASS"))
        & (variants_expression_cleaned["Expression"] != 0)
    ]
    print("Number of rows after filtering:", len(variants_expression_filtered))
    print(variants_expression_filtered.head())

    plot_expression_density(variants_expression_filtered, outdir, "_passed")
    plot_allele_frequency(variants_expression_filtered, outdir)
    plot_consequence_count(variants_expression_filtered, outdir)

    # Binding predictions
    print(binding_predictions.head())
    print(binding_predictions["binder"].value_counts())

    true_binders = binding_predictions[binding_predictions["binder"] == True]
    print(true_binders.head())
    true_binders.info()

    plot_true_binders_rank(true_binders, outdir)

    strong_true_binders = true_binders[true_binders["rank"] < 0.5]
    print(strong_true_binders.head())

    # Join and preprocess
    variants_expression, binding_predictions = preprocess_variants_binding(
        variants_expression, binding_predictions
    )

    # ADD chr_pos for binding_predictions here too
    binding_predictions["chr_pos"] = (
        binding_predictions["chr"].astype(str)
        + "_"
        + binding_predictions["POS"].astype(str)
    )

    # mygene lookup (optional)
    try:
        import mygene

        mg = mygene.MyGeneInfo()
        gene_ids = (
            strong_true_binders["gene"].dropna().str.split(".").str[0].unique().tolist()
        )
        gene_info = mg.querymany(
            gene_ids, scopes="ensembl.gene", fields="symbol", species="human"
        )
        gene_symbol_map = {g["query"]: g.get("symbol", "Unknown") for g in gene_info}
        strong_true_binders["gene_symbol"] = (
            strong_true_binders["gene"]
            .dropna()
            .str.split(".")
            .str[0]
            .map(gene_symbol_map)
        )
        print(strong_true_binders[["gene", "gene_symbol"]].head())
    except ImportError:
        print("mygene not installed; skipping gene symbol mapping.")

    # Detect sample-specific Mutect2 FORMAT columns (e.g. SAMPLE.GT, SAMPLE.AF)
    mutect2_format_fields = {"GT", "AD", "AF", "DP", "F1R2", "F2R1", "FAD", "SB"}
    sample_columns = {
        col: col
        for col in variants_expression_filtered.columns
        if "." in col and col.split(".")[-1] in mutect2_format_fields
    }

    columns_to_keep_and_rename = {
        "chr_pos": "chr_pos",
        "REF": "REF",
        "ALT": "ALT",
        "Filter": "Filter",
        "Gene": "gene_symbol",
        "sequence": "sequence",
        "gene": "gene_id",
        "Transcript_ID": "transcript_id",
        "proteins": "protein_id",
        "Consequence": "variant_type",
        "Expression": "transcript_expression",
        "gnomAD_AF": "gnomAD_AF",
        "refseq": "refseq",
        "uniprot": "uniprot",
        "synonymous": "synonymous",
        **sample_columns,
        "ROQ": "ROQ",
        "MMQ": "MMQ",
        "MBQ": "MBQ",
        "TLOD": "TLOD",
        "AS_SB_TABLE": "AS_SB_TABLE",
        "MPOS": "MPOS",
        "POPAF": "POPAF",
        "NALOD": "NALOD",
        "MFRL": "MFRL",
        "DP": "DP",
        "GERMQ": "GERMQ",
        "AS_FilterStatus": "AS_FilterStatus",
        "ECNT": "ECNT",
        "NLOD": "NLOD",
        "allele": "hla_allele",
        "rank": "binding_rank",
        "BA": "binding_affinity",
        "binder": "binder",
        "predictor": "predictor",
        "RPA": "RPA",
        "STRQ": "STRQ",
        "STR": "STR",
        "RU": "RU",
    }

    merged_df_final2 = merge_and_clean(
        variants_expression_filtered,
        strong_true_binders,
        outdir,
        columns_to_keep_and_rename,
    )
    print(merged_df_final2.head())
    return merged_df_final2

def main():
    parser = argparse.ArgumentParser(description="Neoantigen downstream analysis for multiple samples")
    parser.add_argument(
        "--samplesheet",
        required=True,
        help="Path to CSV file with columns: sample_id, variants_expression, binding_predictions, outdir"
    )
    parser.add_argument(
        "--sep",
        default=",",
        help="Delimiter for samplesheet (default is comma)"
    )
    args = parser.parse_args()

    # Load the samplesheet
    samples_df = pd.read_csv(args.samplesheet, sep=args.sep)

    # Check required columns
    required_cols = {"sample_id", "variants_expression", "binding_predictions", "outdir"}
    missing_cols = required_cols - set(samples_df.columns)
    if missing_cols:
        raise ValueError(f"Samplesheet is missing required columns: {missing_cols}")

    # Loop over each sample
    for _, row in samples_df.iterrows():
        sample_id = row["sample_id"]
        variants_expression_path = row["variants_expression"]
        binding_predictions_path = row["binding_predictions"]
        outdir = row["outdir"]
        if pd.isna(outdir) or outdir.strip() == "":
            outdir = f"./results/{sample_id}"
        outdir = os.path.join(outdir, sample_id)

        print(f"\n=== Processing sample: {sample_id} ===")
        process_neoantigen_downstream(
            variants_expression_path,
            binding_predictions_path,
            outdir
        )

if __name__ == "__main__":
    main()
