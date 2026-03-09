process NEOANTIGEN_DOWNSTREAM {
    tag "$sample_id"
    label 'process_medium'

    publishDir "${params.outdir}/neoantigen_downstream", mode: 'copy'

    conda "${moduleDir}/../../environment.yml"

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        "oras://community.wave.seqera.io/library/python_pandas_numpy_matplotlib_pruned:a0f64479063f7592" :
        "community.wave.seqera.io/library/python_pandas_numpy_matplotlib_pruned:a0f64479063f7592" }"

    input:
    tuple val(sample_id), path(variants_expression), path(binding_predictions)

    output:
    tuple val(sample_id), path("${sample_id}/merged_df_final2.csv"), emit: merged_df
    path "${sample_id}/*.csv",                                        emit: csvs
    path "${sample_id}/*.png",                                        emit: plots, optional: true

    script:
    """
    printf 'sample_id,variants_expression,binding_predictions,outdir\\n' > samplesheet.csv
    printf '${sample_id},${variants_expression},${binding_predictions},.\\n' >> samplesheet.csv
    neoantigen_downstream.py --samplesheet samplesheet.csv
    """
}
