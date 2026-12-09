process TNSCOPE {
    label 'process_alot'
    label 'scratch'
    label 'stage'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), file(cram), file(crai), file(bai), file(bqsr)

    output:
        tuple val(group), val(meta), file("${meta.id[tumor_idx]}.tnscope.vcf.gz"), emit: tnscope_vcf
        path "versions.yml", emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        def args    = task.ext.args     ?: ''
        def args2   = task.ext.args2    ?: ''
        def args3   = task.ext.args3    ?: ''
        def args4   = task.ext.args4    ?: ''

        if( meta.id.size() >= 2 ) {
            tumor_idx = meta.type.findIndexOf{ it == 'tumor' || it == 'T' }
            normal_idx = meta.type.findIndexOf{ it == 'normal' || it == 'N' }
            """
            sentieon driver -t ${task.cpus} $args \\
                -i ${cram[tumor_idx]} -q ${bqsr[tumor_idx]} \\
                -i ${cram[normal_idx]} -q ${bqsr[normal_idx]} \\
                $args2 \\
                --algo TNscope \\
                $args3 \\
                --tumor_sample ${meta.id[tumor_idx]} --normal_sample ${meta.id[normal_idx]} \\
                $args4 \\
                --min_tumor_allele_frac ${params.tnscope_var_freq_cutoff_p} \\
                ${meta.id[tumor_idx]}.tnscope.vcf.gz


            cat <<-END_VERSIONS > versions.yml
            "${task.process}":
                sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
            END_VERSIONS
            """
        }
        else if( meta.id.size() == 1 ) {
            """
            sentieon driver -t ${task.cpus} $args \\
                -i ${cram} -q ${bqsr} \\
                --algo TNscope \\
                $args2 \\
                $args3 \\
                --tumor_sample ${meta.id[0]} \\
                $args4 \\
                --min_tumor_allele_frac ${params.tnscope_var_freq_cutoff_up} \\
                tnscope_${bed}.vcf.raw

            #filter_tnscope_unpaired.pl tnscope_${bed}.vcf.raw > tnscope_${bed}.vcf

            cat <<-END_VERSIONS > versions.yml
            "${task.process}":
                sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
            END_VERSIONS
            """
        }


    stub:

        if (meta.id.size() >= 2 ) {
            tumor_idx = meta.type.findIndexOf{ it == 'tumor' || it == 'T' }
            normal_idx = meta.type.findIndexOf{ it == 'normal' || it == 'N' }
            out_vcf = "${meta.id[tumor_idx]}.tnscope.vcf.gz"

            """
            touch ${out_vcf}

            cat <<-END_VERSIONS > versions.yml
            "${task.process}":
                sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
            END_VERSIONS
            """
        }
        else {

        }

}

process TNSCOPE_ML {
    label 'process_alot'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), file(cram), file(crai), file(bai), file(bqsr)

    output:
        tuple val(group), val(meta), file("${meta.id[tumor_idx]}.all.tnscope.vcf.gz"), emit: tnscope_vcf
        path "versions.yml", emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        def args    = task.ext.args     ?: ''
        def args2   = task.ext.args2    ?: ''
        def args3   = task.ext.args3    ?: ''
        def args4   = task.ext.args4    ?: ''
        def args5   = task.ext.args5    ?: ''
        def args6   = task.ext.args6    ?: ''
        def args7   = task.ext.args7    ?: ''
        def args8   = task.ext.args8    ?: ''

        tumor_idx = meta.type.findIndexOf{ it == 'tumor' || it == 'T' }

        if( meta.id.size() >= 2 ) {
            normal_idx = meta.type.findIndexOf{ it == 'normal' || it == 'N' }
            """
            sentieon driver -t ${task.cpus} $args $args2 \\
                -i ${cram[tumor_idx]} -q ${bqsr[tumor_idx]} \\
                -i ${cram[normal_idx]} -q ${bqsr[normal_idx]} \\
                $args3 \\
                --algo TNscope \\
                $args4 \\
                --tumor_sample ${meta.id[tumor_idx]} --normal_sample ${meta.id[normal_idx]} \\
                $args5  $args6 \\
                ${meta.id[tumor_idx]}.pre.tnscope.vcf.gz

            sentieon driver -t ${task.cpus}  $args --algo TNModelApply $args6 -v ${meta.id[tumor_idx]}.pre.tnscope.vcf.gz ${meta.id[tumor_idx]}.all.tnscope.vcf.gz

            cat <<-END_VERSIONS > versions.yml
            "${task.process}":
                sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
            END_VERSIONS
            """
        }
        else {
            """
            sentieon driver -t ${task.cpus} $args $args2 \\
                -i ${cram[tumor_idx]} -q ${bqsr[tumor_idx]} \\
                --algo TNhaplotyper2 \\
                $args4 \\
                --tumor_sample ${meta.id[tumor_idx]} \\
                --germline_vcf $args7 \\
                --pon $args8 \\
                ${meta.id[tumor_idx]}.pre.tnscope.vcf.gz

            sentieon driver -t ${task.cpus} $args $args2 \\
                -i ${cram[tumor_idx]} -q ${bqsr[tumor_idx]} \\
                --algo OrientationBias \\
                --tumor_sample ${meta.id[tumor_idx]} \\
                ${meta.id[tumor_idx]}.orientation.data

            sentieon driver -t ${task.cpus} $args $args2  \\
                -i ${cram[tumor_idx]} -q ${bqsr[tumor_idx]} \\
                --algo ContaminationModel --tumor_sample ${meta.id[tumor_idx]} --vcf $args7  --tumor_sample ${meta.id[tumor_idx]}.contamination.segments ${meta.id[tumor_idx]}.contamination.data

            sentieon driver -t ${task.cpus} $args \\
                --algo TNfilter \\
                --tumor_sample ${meta.id[tumor_idx]} \\
                -v ${meta.id[tumor_idx]}.pre.tnscope.vcf.gz \\
                --contamination ${meta.id[tumor_idx]}.contamination.data \\
                --tumor_segments ${meta.id[tumor_idx]}.contamination.segments \\
                --orientation_priors ${meta.id[tumor_idx]}.orientation.data \\
                ${meta.id[tumor_idx]}.all.tnscope.vcf.gz

            cat <<-END_VERSIONS > versions.yml
            "${task.process}":
                sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
            END_VERSIONS
            """
        }


    stub:

        tumor_idx = meta.type.findIndexOf{ it == 'tumor' || it == 'T' }
        out_vcf = "${meta.id[tumor_idx]}.all.tnscope.vcf.gz"

        """
        touch ${out_vcf}

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """

}


process TNSCOPE_FILTER {
    label "process_single"
    tag "$group"

    input:
        tuple val(group), val(meta), file(vcf)

    output:
        tuple val(group), val("tnscope"), file("*_tnscope.vcf.gz"), emit: tnscope_filtered_vcf
        // genome-wide PASS calls (before the regions_bed restriction), used for TMB and LOH
        tuple val(group), val(meta), file("*.norm.uniq.pass.vcf.gz"), file("*.norm.uniq.pass.vcf.gz.tbi"), emit: tnscope_genome_vcf
        path "versions.yml",                                        emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        def prefix  = task.ext.prefix              ?: "${group}"
        def args    = task.ext.args                ?: ''
        def args2   = task.ext.args2               ?: ''
        def args3   = task.ext.args3               ?: ''
        def args4   = task.ext.args4               ?: ''
        """

        bcftools norm $args ${vcf} |vcfuniq | bcftools filter $args2 -o ${prefix}.norm.uniq.pass.vcf.gz
        bcftools index -t ${prefix}.norm.uniq.pass.vcf.gz
        bedtools intersect -a ${prefix}.norm.uniq.pass.vcf.gz $args3 | bcftools view $args4 -o ${prefix}_tnscope.vcf.gz
        bcftools index -t ${prefix}_tnscope.vcf.gz

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            bcftools: \$(echo \$(bcftools --version 2>&1) | sed 's/bcftools //; s/ .*//')
        END_VERSIONS
        """
    stub:
        def prefix  = task.ext.prefix ?: "${group}"
        def args    = task.ext.args                ?: ''
        def args2   = task.ext.args2               ?: ''
        def args3   = task.ext.args3               ?: ''
        def args4   = task.ext.args4               ?: ''
        """
        touch arguments.txt
        echo $args $args2 $args3 $args4 > arguments.txt
        touch ${prefix}.norm.uniq.pass.vcf.gz
        touch ${prefix}.norm.uniq.pass.vcf.gz.tbi
        touch ${prefix}_tnscope.vcf.gz
        touch ${prefix}_tnscope.vcf.gz.tbi

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            bcftools: \$(echo \$(bcftools --version 2>&1) | sed 's/bcftools //; s/ .*//')
        END_VERSIONS
        """
}

process BWA_ALIGN_SHARD {
    label 'process_alot'
    tag "${shard}_${meta.id}"

    input:
        tuple val(shard), val(group), val(meta), file(r1), file(r2)

    output:
        tuple val(meta.id), val(group), val(meta), file("${out_bam}"), file("${out_bam}.bai"),  emit: shard_bam
        path "versions.yml",                                                                    emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        def args    = task.ext.args     ?: ''
        def args2   = task.ext.args2    ?: ''
        def args3   = task.ext.args3    ?: ''

       out_bam = meta.id+"."+shard+"."+meta.type+".bwa.sort.bam"

        if (meta.sub) {
            submbp = params.sample_val / 1000000
            submbp = submbp + "M"
            out_bam = shard+"."+meta.id+"."+meta.type+"."+submbp+".bwa.sort.bam"
        }

        """
        sentieon bwa mem -t ${task.cpus} ${args} '<sentieon fqidx extract ${args2} ${r1} ${r2}' | sentieon util sort $args3 -o ${out_bam} -t ${task.cpus} --sam2bam -i -

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
            bwa: \$(echo \$(sentieon bwa 2>&1) | sed 's/^.*Version: //; s/Contact:.*\$//')
        END_VERSIONS
        """

    stub:
        out_bam = shard+"."+meta.id+"."+meta.type+".bwa.sort.bam"

        if (meta.sub) {
            submbp  = params.sample_val / 1000000
            submbp  = submbp + "M"
            out_bam = meta.id+"."+meta.type+"."+submbp+".bwa.sort.bam"
        }

        """
        touch ${out_bam} ${out_bam}.bai

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
            bwa: \$(echo \$(sentieon bwa 2>&1) | sed 's/^.*Version: //; s/Contact:.*\$//')
        END_VERSIONS
        """
}

process BWA_MERGE_SHARDS {
    label 'process_alot'
    label 'scratch'
    label 'stage'
    tag "${meta.id}"

    input:
        tuple val(id), val(group), val(meta), file(shard_bams), file(shard_bams_bai)

    output:
        tuple val(group), val(meta), file("${prefix}.bwa.sort.bam"), file("${prefix}.bwa.sort.bam.bai"),  emit: merged_bam
        path "versions.yml",                                        emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        // group= meta.group.first()
        // meta2 = meta.unique() // should keep the original structure
        shard_bams = shard_bams.sort(false) { a, b -> a.getBaseName() <=> b.getBaseName() } .join(' ')
        // out_bam = meta.id.first()+"."+meta.type.first()+".bwa.sort.bam"
        prefix = task.ext.prefix ?: "${meta.id}.${meta.type}"

        """
        sentieon util merge -o ${prefix}.bwa.sort.bam ${shard_bams}

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
            bwa: \$(echo \$(sentieon bwa 2>&1) | sed 's/^.*Version: //; s/Contact:.*\$//')
        END_VERSIONS
        """

    stub:
        prefix = task.ext.prefix ?: "${meta.id}.${meta.type}"

        """
        touch ${prefix}.bwa.sort.bam ${prefix}.bwa.sort.bam.bai

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
            bwa: \$(echo \$(sentieon bwa 2>&1) | sed 's/^.*Version: //; s/Contact:.*\$//')
        END_VERSIONS
        """
}

process BAM_CRAM{
    label 'process_alot'
    label 'scratch'
    label 'stage'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), file(mergedbam), file(mergedbai)

    output:
        tuple val(group), val(meta), file("${prefix}.sort.cram"), file("${prefix}.sort.cram.crai"), file("${prefix}.sort.cram.bai"),    emit: cram_merged
        path "versions.yml",                                                                                                            emit: versions


    script:
        def args    = task.ext.args     ?: ''
        prefix = task.ext.prefix ?: "${meta.id}.${meta.type}"

        """
        sentieon driver -t ${task.cpus} -i ${mergedbam} ${args} ${prefix}.sort.cram

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
            bwa: \$(echo \$(sentieon bwa 2>&1) | sed 's/^.*Version: //; s/Contact:.*\$//')
        END_VERSIONS
        """
    stub:
        prefix = task.ext.prefix ?: "${meta.id}.${meta.type}"

        """
        touch ${prefix}.sort.cram
        touch ${prefix}.sort.cram.crai
        touch ${prefix}.sort.cram.bai

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
            bwa: \$(echo \$(sentieon bwa 2>&1) | sed 's/^.*Version: //; s/Contact:.*\$//')
        END_VERSIONS
        """

}

process MARKDUP {
    label 'process_very_high'
    label 'process_alot'
    label 'scratch'
    label 'stage'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), file(cram), file(crai), file(bai)

    output:
        tuple val(group), val(meta), file("${out_cram}"), file("${out_cram}.crai"),file("${out_cram}.bai"),                             emit: cram_bqsr
        tuple val(group), val(meta), file("*dedup_metrics.txt"),                                                                        emit: cram_metric
        path "versions.yml",                                                                                                            emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        def args    = task.ext.args     ?: ""
        def args2   = task.ext.args2    ?: ""
        def args3   = task.ext.args3    ?: ""

        out_cram = meta.id+"."+meta.type+".sort.dedup.cram"

        if (meta.sub) {
            submbp = params.sample_val / 1000000
            submbp = submbp + "M"
            out_cram = meta.id+"."+meta.type+".sort.dedup.cram"

        }
        """
        sentieon driver $args3 -t ${task.cpus} -i $cram --algo LocusCollector $args
        sentieon driver $args3 -t ${task.cpus} -i $cram --algo Dedup $args2 --metrics ${out_cram}.dedup_metrics.txt $out_cram

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """

    stub:
        def args    = task.ext.args     ?: ""
        def args2   = task.ext.args2    ?: ""
        def args3   = task.ext.args3    ?: ""

        out_cram = meta.id+"."+meta.type+".dedup.cram"

        if (meta.sub) {
            submbp = params.sample_val / 1000000
            submbp = submbp + "M"
            out_cram = meta.id+"."+meta.type+"."+submbp+".dedup.cram"
        }
        """
        touch ${out_cram}  ${out_cram}.crai ${out_cram}.bai ${out_cram}.dedup_metrics.txt

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """
}

process REALIGN_INDEL_BQSR {
    label 'process_alot'
    label 'scratch'
    label 'stage'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), file(cram), file(crai), file(bai)

    output:
        tuple val(group), val(meta), file("${out_cram}"), file("${out_cram}.crai"),file("${out_cram}.bai"),                         emit: cram_bqsr
        tuple val(group), val(meta), file("${out_cram}"), file("${out_cram}.crai"),file("${out_cram}.bai"), file("*.bqsr.table"),   emit: cram_varcall
        path "versions.yml",                                                                    emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        def args    = task.ext.args     ?: ""   // reference and common arguments for driver
        def args2   = task.ext.args2    ?: ""   // algo specific arguments
        def args3   = task.ext.args3    ?: ""   // algo specific arguments
        def prefix  = task.ext.prefix   ?: "${meta.id}"
        out_cram = meta.id+"."+meta.type+".sort.dedup.realign.cram"

        """
        sentieon driver $args -t ${task.cpus} -i $cram --algo Realigner $args2 $out_cram
        sentieon driver $args -t ${task.cpus} -i $out_cram --algo QualCal $args3 ${prefix}.bqsr.table

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """

    stub:
        out_cram = meta.id+"."+meta.type+".sort.dedup.realign.cram"
        """
        touch ${out_cram} ${out_cram}.crai ${out_cram}.bai
        touch ${out_cram}.bqsr.table

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """
}

process SENTIEON_QC {
    label 'process_medium'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), file(cram), file(crai), file(bai), file(dedup)

    output:
        tuple   val(group),
                val(meta),
                path("mq_metrics.txt"),
				path("qd_metrics.txt"),
                path("gc_summary.txt"),
                path("gc_metrics.txt"),
                path("aln_metrics.txt"),
                path("is_metrics.txt"),
                path("wgs_metrics.txt"),
                path("dedup_metrics.txt"),                                                          emit: qc
        tuple val(group), val(meta), file(cram), file(crai), file(bai), file("*_is_metrics.txt"),   emit: dedup_cram_is_metrices
        path "versions.yml",                                                                        emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        def args    = task.ext.args     ?: ""   // reference
        def prefix  = task.ext.prefix   ?: "${meta.id}"
        """
        sentieon driver $args \\
            -t ${task.cpus} -i ${cram} \\
            --algo MeanQualityByCycle mq_metrics.txt --algo QualDistribution qd_metrics.txt \\
            --algo GCBias --summary gc_summary.txt gc_metrics.txt --algo AlignmentStat aln_metrics.txt \\
            --algo InsertSizeMetricAlgo is_metrics.txt \\
            --algo WgsMetricsAlgo wgs_metrics.txt

        cp is_metrics.txt ${prefix}_is_metrics.txt
        cp ${dedup} dedup_metrics.txt

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """

    stub:
        def prefix  = task.ext.prefix   ?: "${meta.id}"
        """
        touch mq_metrics.txt
        touch qd_metrics.txt
        touch gc_summary.txt
        touch gc_metrics.txt
        touch aln_metrics.txt
        touch is_metrics.txt
        touch wgs_metrics.txt
        touch ${prefix}_${meta.type}.QC
        touch ${prefix}_is_metrics.txt
        cp ${dedup} dedup_metrics.txt

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """
}

process COLLECT_QC {
    label 'process_medium'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), path(mq), path(qd), path(gc), path(gc_metrices), path(aln), path(is), path(wgs), path (dedup)

    output:
        tuple val(group), val(meta), file("*_${meta.type}.aln.QC"),                    emit: alignment_qc
        path "versions.yml",                                                           emit: versions

    when:
        task.ext.when == null || task.ext.when
        assay_type = "wgs"

    script:
        def prefix  = task.ext.prefix   ?: "${meta.id}"
        """
        qc_sentieon_wgs.pl --SID  ${meta.id}_${meta.type} --type ${assay_type}  --align_metrics_file ${aln} --insert_file ${is} --dedup_metrics_file ${dedup} --metrics_file ${wgs}  --gcsummary_file ${gc} > ${prefix}_${meta.type}.aln.QC

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """

    stub:
        def prefix  = task.ext.prefix   ?: "${meta.id}"
        """
        touch ${meta.id}_${meta.type}.aln.QC

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """

}

process CRAM_TO_BAM {
    label 'process_alot'
    label 'scratch'
    label 'stage'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), file(cram), file(crai), file(bai)

    output:
        tuple val(group), val(meta), file("${out_bam}"), file("${out_bam}.bai"), emit: bam_bqsr
        path "versions.yml",                                                     emit: versions

    script:
        def args    = task.ext.args ?: ""
        out_bam = "${meta.id}.${meta.type}.sort.dedup.realign.bam"

        """
        samtools view $args -@ ${task.cpus} -o ${out_bam}  ${cram}
        samtools index -@ ${task.cpus} ${out_bam}

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            samtools: \$(echo \$(samtools 2>&1) | sed 's/.*Version: //; s/ .*//')
        END_VERSIONS
        """

    stub:
        out_bam = meta.id+"."+meta.type+".sort.dedup.realign.bam"

        """
        touch ${out_bam} ${out_bam}.bai

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            samtools: \$(echo \$(samtools 2>&1) | sed 's/.*Version: //; s/ .*//')
        END_VERSIONS
        """

}

// Used by ALIGN_BAM_CRAM to add a .bai alongside a user-supplied cram+crai:
// this pipeline's downstream sentieon/samtools calls expect a cram to travel
// with both index kinds, but a cram row in the samplesheet only carries a crai.
process CRAM_INDEX {
    label 'process_alot'
    label 'scratch'
    label 'stage'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), file(cram), file(crai)

    output:
        tuple val(group), val(meta), file(cram), file(crai), file("${cram}.bai"), emit: cram_bai
        path "versions.yml",                                                      emit: versions

    script:
        """
        samtools index -@ ${task.cpus} -b ${cram} ${cram}.bai

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            samtools: \$(echo \$(samtools 2>&1) | sed 's/.*Version: //; s/ .*//')
        END_VERSIONS
        """

    stub:
        """
        touch ${cram}.bai

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            samtools: \$(echo \$(samtools 2>&1) | sed 's/.*Version: //; s/ .*//')
        END_VERSIONS
        """
}

// Used by ALIGN_BAM_CRAM for a 'processed' (already dedup+realign+BQSR'd) bam/cram
// row: variant callers such as TNSCOPE_ML still need a BQSR table alongside the
// cram, so it's (re)generated here without repeating Realigner/Dedup.
process QUALCAL_ONLY {
    label 'process_alot'
    label 'scratch'
    label 'stage'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), file(cram), file(crai), file(bai)

    output:
        tuple val(group), val(meta), file(cram), file(crai), file(bai), file("${prefix}.bqsr.table"), emit: cram_varcall
        path "versions.yml",                                                                          emit: versions

    script:
        def args    = task.ext.args     ?: ""   // reference and common arguments for driver
        def args3   = task.ext.args3    ?: ""   // algo specific arguments
        prefix = task.ext.prefix ?: "${meta.id}"

        """
        sentieon driver $args -t ${task.cpus} -i $cram --algo QualCal $args3 ${prefix}.bqsr.table

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """

    stub:
        prefix = task.ext.prefix ?: "${meta.id}"
        """
        touch ${prefix}.bqsr.table

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """
}

// Used by ALIGN_BAM_CRAM for a 'processed' bam/cram row: there is no real Dedup
// step to report metrics from, but SENTIEON_QC (BAM_QC) inner-joins bam_dedup
// against dedup_metrics by [group, meta], so a placeholder file keeps that sample
// from silently dropping out of QC. Downstream QC parsers should treat this
// sample's dedup-rate figures as unavailable.
process DEDUP_METRICS_PLACEHOLDER {
    label 'process_single'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta)

    output:
        tuple val(group), val(meta), file("*dedup_metrics.txt"), emit: cram_metric
        path "versions.yml",                                     emit: versions

    script:
        """
        echo "# no Dedup metrics: ${meta.id}.${meta.type} resumed from an already-processed bam/cram" > ${meta.id}.${meta.type}.placeholder.dedup_metrics.txt

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """

    stub:
        """
        touch ${meta.id}.${meta.type}.placeholder.dedup_metrics.txt

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """
}

process DNASCOPE {
    label 'process_alot'
    label 'scratch'
    label 'stage'
    tag "${meta.id}"

    input:
        tuple val(group), val(meta), file(cram), file(crai), file(bai)

    output:
        tuple val(group), val(meta), file("${out_vcf}"), file("${out_vcf}.tbi"),        emit: dnascope_vcf
        path "versions.yml",                                                            emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        def args    = task.ext.args     ?: ""   // reference and common arguments for driver
        def args2   = task.ext.args2    ?: ""   // algo specific arguments
        def args3   = task.ext.args3    ?: ""   // algo specific arguments
        def prefix  = task.ext.prefix   ?: "${meta.id}"
        out_vcf     = meta.id+"."+meta.type+".dnascope.vcf.gz"

        """
        sentieon driver -t ${task.cpus} $args -i $cram $args2 --algo DNAscope $args3 $out_vcf

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """

    stub:
        out_vcf = meta.id+"."+meta.type+".dnascope.vcf.gz"
        """
        touch ${out_vcf} ${out_vcf}.tbi

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """
}

process GVCF_COMBINE {
    label 'process_medium'
    tag "$group"

    input:
        tuple val(group), val(meta), file(gvcf), file(tbi)

    output:
        tuple val(group), val(meta), file("${group}.germline.combined.vcf.gz"), file("${group}.germline.combined.vcf.gz.tbi"), emit: combined_vcf
        path "versions.yml", emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        def args    = task.ext.args ?: ""   // reference and common arguments for driver
        def gvcfs   = gvcf.collect{ "-v ${it}" }.join(' ')

        """
        sentieon driver -t ${task.cpus} $args --algo GVCFtyper $gvcfs ${group}.germline.combined.vcf.gz

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """

    stub:
        """
        touch ${group}.germline.combined.vcf.gz ${group}.germline.combined.vcf.gz.tbi

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            sentieon: \$(echo \$(sentieon driver --version 2>&1) | sed -e "s/sentieon-genomics-//g")
        END_VERSIONS
        """
}
