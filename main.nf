#!/usr/bin/env nextflow

process FASTQC {
    conda 'bioconda::fastqc'
    publishDir 'results/fastqc_raw', mode: 'copy'

    input:
    path reads1
    path reads2

    output:
    path "*.html"
    path "*.zip"

    script:
    """
    fastqc ${reads1} ${reads2}
    """
}

process TRIM {
    conda 'bioconda::fastp'
    publishDir 'results/trimmed', mode: 'copy'

    input:
    path reads1
    path reads2

    output:
    path "trimmed_1.fastq", emit: trimmed_r1
    path "trimmed_2.fastq", emit: trimmed_r2
    path "fastp_report.html"
    path "fastp_report.json"

    script:
    """
    fastp -i ${reads1} -I ${reads2} \
      -o trimmed_1.fastq -O trimmed_2.fastq \
      --html fastp_report.html --json fastp_report.json
    """
}

process INDEX {
    conda 'bioconda::bwa bioconda::samtools'
    publishDir 'results/index', mode: 'copy'

    input:
    path reference

    output:
    path "*.{amb,ann,bwt,pac,sa,fai}", emit: index_files

    script:
    """
    bwa index ${reference}
    samtools faidx ${reference}
    """
}

process ALIGN {
    conda 'bioconda::bwa'
    publishDir 'results/aligned', mode: 'copy'

    input:
    path reference
    path index_files
    path trimmed_r1
    path trimmed_r2

    output:
    path "aligned.sam", emit: sam

    script:
    """
    bwa mem ${reference} ${trimmed_r1} ${trimmed_r2} > aligned.sam
    """
}

process SORT_INDEX {
    conda 'bioconda::samtools'
    publishDir 'results/sorted', mode: 'copy'

    input:
    path sam

    output:
    path "aligned.sorted.bam", emit: bam
    path "aligned.sorted.bam.bai", emit: bai

    script:
    """
    samtools sort -o aligned.sorted.bam ${sam}
    samtools index aligned.sorted.bam
    """
}

process VARIANT_CALL {
    conda 'bioconda::bcftools'
    publishDir 'results/variants', mode: 'copy'

    input:
    path reference
    path index_files
    path bam
    path bai

    output:
    path "variants.vcf", emit: vcf

    script:
    """
    bcftools mpileup -f ${reference} ${bam} | bcftools call --ploidy 1 -mv -o variants.vcf
    """
}

workflow {
    if (!params.reads1 || !params.reads2 || !params.reference) error "Usage: nextflow run main.nf --reads1 R1 --reads2 R2 --reference ref.fasta"
    reads1_ch = Channel.fromPath(params.reads1, checkIfExists: true)
    reads2_ch = Channel.fromPath(params.reads2, checkIfExists: true)
    reference_ch = Channel.fromPath(params.reference, checkIfExists: true)

    FASTQC(reads1_ch, reads2_ch)
    TRIM(reads1_ch, reads2_ch)
    INDEX(reference_ch)

    ALIGN(
        reference_ch,
        INDEX.out.index_files,
        TRIM.out.trimmed_r1,
        TRIM.out.trimmed_r2
    )

    SORT_INDEX(ALIGN.out.sam)

    VARIANT_CALL(
        reference_ch,
        INDEX.out.index_files,
        SORT_INDEX.out.bam,
        SORT_INDEX.out.bai
    )
}
