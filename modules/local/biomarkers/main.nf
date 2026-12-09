// Processes for the BIOMARKERS subworkflow (TMB for now; MSI and HRD later).

process MOSDEPTH_CALLABLE {
    label 'process_medium'
    tag "$meta.id"

    input:
        tuple val(group), val(meta), file(cram), file(crai), file(bai)

    output:
        tuple val(group), val(meta), file("*.quantized.bed.gz"),    emit: quantized_bed
        path "versions.yml",                                        emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        // args: --fasta, --mapq and --quantize 0:<min depth>: (min depth chosen by meta.type in the config)
        def args    = task.ext.args     ?: ''
        def prefix  = task.ext.prefix   ?: "${meta.id}"
        """
        export MOSDEPTH_Q0=LOW
        export MOSDEPTH_Q1=CALLABLE
        mosdepth -t ${task.cpus} --no-per-base $args ${prefix} ${cram}

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            mosdepth: \$(mosdepth --version 2>&1 | sed 's/^mosdepth //')
        END_VERSIONS
        """

    stub:
        def args    = task.ext.args     ?: ''
        def prefix  = task.ext.prefix   ?: "${meta.id}"
        """
        echo $args > arguments.txt
        touch ${prefix}.quantized.bed.gz

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            mosdepth: \$(mosdepth --version 2>&1 | sed 's/^mosdepth //')
        END_VERSIONS
        """
}

process CALLABLE_REGIONS {
    label 'process_single'
    tag "$group"

    input:
        tuple val(group), val(meta), file(beds)     // meta and beds are lists (tumor + normal) after groupTuple

    output:
        tuple val(group), file("${group}.callable.bed"), file("${group}.callable_cds.bed"),    emit: beds
        path "versions.yml",                                                                emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        // args: -b <blacklist>, args2: -b <CDS bed>
        def args    = task.ext.args     ?: ''
        def args2   = task.ext.args2    ?: ''
        tumor_idx   = meta.type.findIndexOf{ it == 'tumor' || it == 'T' }
        normal_idx  = meta.type.findIndexOf{ it == 'normal' || it == 'N' }
        """
        zcat ${beds[tumor_idx]}  | awk 'BEGIN{OFS="\\t"} \$4=="CALLABLE" {print \$1,\$2,\$3}' > tumor.callable.bed
        zcat ${beds[normal_idx]} | awk 'BEGIN{OFS="\\t"} \$4=="CALLABLE" {print \$1,\$2,\$3}' > normal.callable.bed

        bedtools intersect -a tumor.callable.bed -b normal.callable.bed \\
            | bedtools subtract -a - $args \\
            | awk '\$1 ~ /^([1-9]|1[0-9]|2[0-2]|X|Y)\$/' \\
            | sort -k1,1 -k2,2n \\
            | bedtools merge > ${group}.callable.bed

        bedtools intersect -a ${group}.callable.bed $args2 \\
            | sort -k1,1 -k2,2n \\
            | bedtools merge > ${group}.callable_cds.bed

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            bedtools: \$(bedtools --version | sed 's/^bedtools v//')
        END_VERSIONS
        """

    stub:
        tumor_idx   = meta.type.findIndexOf{ it == 'tumor' || it == 'T' }
        normal_idx  = meta.type.findIndexOf{ it == 'normal' || it == 'N' }
        """
        echo "tumor: ${beds[tumor_idx]} normal: ${beds[normal_idx]}" > arguments.txt
        touch ${group}.callable.bed
        touch ${group}.callable_cds.bed

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            bedtools: \$(bedtools --version | sed 's/^bedtools v//')
        END_VERSIONS
        """
}

process TMB_CALC {
    label 'process_single'
    tag "$group"

    input:
        // callable and callable_cds are [] for tumor-only cases
        tuple val(group), val(meta), file(vcf), file(tbi), file(callable), file(callable_cds)

    output:
        tuple val(group), file("*.tmb.json"),           emit: tmb_json
        tuple val(group), file("*.tmb.variants.tsv"),   emit: tmb_tsv
        path "versions.yml",                            emit: versions

    when:
        task.ext.when == null || task.ext.when

    script:
        // args: filter thresholds (--min-vaf, --min-alt, --min-dp-tumor, --min-dp-normal, --max-normal-vaf)
        def args    = task.ext.args     ?: ''
        def prefix  = task.ext.prefix   ?: "${group}"
        tumor_idx   = meta.type.findIndexOf{ it == 'tumor' || it == 'T' }
        normal_idx  = meta.type.findIndexOf{ it == 'normal' || it == 'N' }
        sample_args = normal_idx >= 0 ? "--normal-id ${meta.id[normal_idx]} --callable ${callable} --callable-cds ${callable_cds}" : "--tumor-only"
        purity      = meta.purity[tumor_idx] ? "--purity ${meta.purity[tumor_idx]}" : ''
        ffpe        = meta.ffpe[tumor_idx] ? '--ffpe' : ''
        """
        calculate_tmb.py \\
            --vcf ${vcf} \\
            --id ${group} \\
            --tumor-id ${meta.id[tumor_idx]} \\
            ${sample_args} ${purity} ${ffpe} \\
            ${args} \\
            --out-json ${prefix}.tmb.json \\
            --out-tsv ${prefix}.tmb.variants.tsv

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            calculate_tmb: \$(grep '^__version__' \$(command -v calculate_tmb.py) | cut -d'"' -f2)
            python: \$(python3 --version 2>&1 | sed 's/Python //')
        END_VERSIONS
        """

    stub:
        def prefix  = task.ext.prefix   ?: "${group}"
        tumor_idx   = meta.type.findIndexOf{ it == 'tumor' || it == 'T' }
        normal_idx  = meta.type.findIndexOf{ it == 'normal' || it == 'N' }
        sample_args = normal_idx >= 0 ? "--normal-id ${meta.id[normal_idx]} --callable ${callable} --callable-cds ${callable_cds}" : "--tumor-only"
        """
        echo "--tumor-id ${meta.id[tumor_idx]} ${sample_args}" > arguments.txt
        touch ${prefix}.tmb.json
        touch ${prefix}.tmb.variants.tsv

        cat <<-END_VERSIONS > versions.yml
        "${task.process}":
            python: \$(python3 --version 2>&1 | sed 's/Python //')
        END_VERSIONS
        """
}
