#!/usr/bin/env nextflow

// Biomarkers per case. TMB only for now; MSI and HRD will add their files to the BIOMARKERS_TO_JSON input.
// Called from workflows/common.nf only when params.tmb is true (solid and test profiles).

include { MOSDEPTH_CALLABLE        } from '../../modules/local/biomarkers/main'
include { CALLABLE_REGIONS         } from '../../modules/local/biomarkers/main'
include { TMB_CALC                 } from '../../modules/local/biomarkers/main'
include { BIOMARKERS_TO_JSON       } from '../../modules/local/filters/main'

workflow BIOMARKERS {
    take:
        tnscope_genome_vcf      // channel: [mandatory] [ val(group), val(meta), file(norm.uniq.pass.vcf.gz), file(tbi) ]  meta is a list (one entry per sample)
        cram_dedup              // channel: [mandatory] [ val(group), val(meta), file(cram), file(crai), file(bai) ]       one sample per item

    main:
        ch_versions = Channel.empty()

        // Callable regions: per-sample depth, then tumor ∩ normal per case. Paired cases only. //
        MOSDEPTH_CALLABLE ( cram_dedup )
        ch_versions = ch_versions.mix(MOSDEPTH_CALLABLE.out.versions.first())

        CALLABLE_REGIONS (
            MOSDEPTH_CALLABLE.out.quantized_bed
                .groupTuple(by: 0)
                .filter { group, meta, beds -> meta.size() >= 2 }
        )
        ch_versions = ch_versions.mix(CALLABLE_REGIONS.out.versions.first())

        // TMB: paired cases get their callable BEDs; tumor-only cases get [] and a null result //
        ch_vcf = tnscope_genome_vcf.branch { group, meta, vcf, tbi ->
            paired:     meta.size() >= 2
            tumor_only: true
        }
        TMB_CALC (
            ch_vcf.paired
                .join( CALLABLE_REGIONS.out.beds )
                .mix( ch_vcf.tumor_only.map { group, meta, vcf, tbi -> tuple(group, meta, vcf, tbi, [], []) } )
        )
        ch_versions = ch_versions.mix(TMB_CALC.out.versions.first())

        BIOMARKERS_TO_JSON ( TMB_CALC.out.tmb_json.map { group, json -> tuple(group, [json]) } )
        ch_versions = ch_versions.mix(BIOMARKERS_TO_JSON.out.versions.first())

    emit:
        tmb_json            = TMB_CALC.out.tmb_json                         // channel: [ val(group), file(tmb.json) ]
        tmb_tsv             = TMB_CALC.out.tmb_tsv                          // channel: [ val(group), file(tmb.variants.tsv) ]
        biomarkers_json     = BIOMARKERS_TO_JSON.out.biomarkers_json        // channel: [ val(group), file(bio.json) ]
        versions            = ch_versions                                   // channel: [ file(versions) ]
}
