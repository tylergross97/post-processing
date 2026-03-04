process TERTIARY {
    tag "$sample_id"
    label 'process_low'

    conda "${moduleDir}/../../environment.yml"

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        "oras://community.wave.seqera.io/library/pandas_seaborn_scikit-learn_mygene:latest" :
        "community.wave.seqera.io/library/pandas_seaborn_scikit-learn_mygene:latest" }"

    input:
    tuple val(sample_id), path(merged_df), path(purecn_csv)

    output:
    tuple val(sample_id), path("${sample_id}_filtered_variants.csv"), emit: filtered_variants
    path "${sample_id}_key_columns_hist.png",                          emit: plots, optional: true

    script:
    """
    printf 'sample_id,variants_expression,purecn_path,output_dir\\n' > samplesheet.csv
    printf '${sample_id},${merged_df},${purecn_csv},.\\n' >> samplesheet.csv
    tertiary.py --samplesheet samplesheet.csv
    """
}
