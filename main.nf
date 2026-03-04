#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

include { NEOANTIGEN_DOWNSTREAM } from './modules/local/neoantigen_downstream'
include { TERTIARY              } from './modules/local/tertiary'

workflow {

    // Parse samplesheet
    // Columns: sample_id, variants_expression, binding_predictions, purecn_path
    ch_input = Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            [
                row.sample_id,
                file(row.variants_expression,  checkIfExists: true),
                file(row.binding_predictions,   checkIfExists: true),
                file(row.purecn_path,           checkIfExists: true),
            ]
        }

    // Step 7: merge binding predictions with expression-annotated VCF
    NEOANTIGEN_DOWNSTREAM(
        ch_input.map { sample_id, ve, bp, pc -> [sample_id, ve, bp] }
    )

    // Step 8: join clonality (PureCN) with merged candidates, filter & prioritise
    ch_purecn = ch_input.map { sample_id, ve, bp, pc -> [sample_id, pc] }

    TERTIARY(
        NEOANTIGEN_DOWNSTREAM.out.merged_df.join(ch_purecn)
    )
}
