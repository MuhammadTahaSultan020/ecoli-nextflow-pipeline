#!/usr/bin/env nextflow
/*
 * E. coli variant-calling pipeline (Nextflow DSL2)
 *
 * Verified end-to-end on REL7179B reads (SRR2584863, Lenski LTEE
 * generation 15,000) against the ancestral reference E. coli B REL606
 * (NC_012967.1). Haploid calling (--ploidy 1) plus an explicit
 * QUAL >= 30 / depth >= 10 filter. Tool versions are pinned in each
 * process's conda directive to the versions used for the verified run.
 */

params.reads1    = null
params.reads2    = null
params.reference = null
params.outdir    = 'results'
params.min_qual  = 30
params.min_depth = 10

process FASTQC {
    conda 'bioconda::fastqc=0.13.0'
    publishDir "${params.outdir}/fastqc_raw", mode: 'copy'

    input:
    path reads1
    path reads2

    output:
    path "*.html"

    script:
    """
    fastqc --outdir . ${reads1} ${reads2}
    rm -f *.zip
    """
}

process TRIM {
    conda 'bioconda::fastp=1.4.0'
    publishDir "${params.outdir}/trimmed", mode: 'copy',
               saveAs: { fn -> fn.endsWith('.fastq.gz') ? null : fn }

    input:
    path reads1
    path reads2

    output:
    path "trimmed_1.fastq.gz", emit: trimmed_r1
    path "trimmed_2.fastq.gz", emit: trimmed_r2
    path "fastp_report.html"
    path "fastp_report.json"

    script:
    """
    fastp -i ${reads1} -I ${reads2} \
      -o trimmed_1.fastq.gz -O trimmed_2.fastq.gz \
      --html fastp_report.html --json fastp_report.json
    """
}

process INDEX {
    conda 'bioconda::bwa=0.7.19 bioconda::samtools=1.25'
    publishDir "${params.outdir}/index", mode: 'copy'

    input:
    path reference

    output:
    // Index files only: emitting the reference FASTA itself here caused a
    // staging name collision in ALIGN/VARIANT_CALL (fixed after audit).
    path "*.{amb,ann,bwt,pac,sa,fai}", emit: index_files

    script:
    """
    bwa index ${reference}
    samtools faidx ${reference}
    """
}

process ALIGN {
    conda 'bioconda::bwa=0.7.19 bioconda::samtools=1.25'
    publishDir "${params.outdir}/aligned", mode: 'copy'

    input:
    path reference
    path index_files
    path trimmed_r1
    path trimmed_r2

    output:
    path "aligned.sorted.bam", emit: bam
    path "aligned.sorted.bam.bai", emit: bai

    script:
    """
    bwa mem -t ${task.cpus} ${reference} ${trimmed_r1} ${trimmed_r2} \
      | samtools sort -@ ${task.cpus} -o aligned.sorted.bam -
    samtools index aligned.sorted.bam
    """
}

process VARIANT_CALL {
    conda 'bioconda::bcftools=1.25'
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    path reference
    path index_files
    path bam
    path bai

    output:
    path "variants.raw.vcf.gz", emit: raw_vcf
    path "variants.raw.vcf.gz.csi", emit: raw_index

    script:
    // --ploidy 1: E. coli is haploid; bcftools defaults to diploid.
    """
    bcftools mpileup -f ${reference} -a FORMAT/AD,FORMAT/DP ${bam} \
      | bcftools call --ploidy 1 -mv -Oz -o variants.raw.vcf.gz
    bcftools index variants.raw.vcf.gz
    """
}

process FILTER_VARIANTS {
    conda 'bioconda::bcftools=1.25'
    publishDir "${params.outdir}/variants", mode: 'copy'

    input:
    path raw_vcf
    path raw_index

    output:
    path "variants.filtered.vcf.gz", emit: filtered_vcf
    path "variants.filtered.vcf.gz.csi", emit: filtered_index

    script:
    """
    bcftools filter -i 'QUAL>=${params.min_qual} && INFO/DP>=${params.min_depth}' \
      -Oz -o variants.filtered.vcf.gz ${raw_vcf}
    bcftools index variants.filtered.vcf.gz
    """
}

process STATS {
    conda 'bioconda::samtools=1.25 bioconda::bcftools=1.25'
    publishDir "${params.outdir}/stats", mode: 'copy'

    input:
    path bam
    path bai
    path raw_vcf
    path filtered_vcf

    output:
    path "flagstat.txt"
    path "coverage.txt"
    path "variants.raw.stats.txt"
    path "variants.filtered.stats.txt"

    script:
    """
    samtools flagstat ${bam} > flagstat.txt
    samtools coverage ${bam} > coverage.txt
    bcftools stats ${raw_vcf} > variants.raw.stats.txt
    bcftools stats ${filtered_vcf} > variants.filtered.stats.txt
    """
}

workflow {
    if (!params.reads1 || !params.reads2 || !params.reference) {
        error """
        Usage: nextflow run main.nf --reads1 R1.fastq.gz --reads2 R2.fastq.gz --reference ref.fasta [--outdir results]
        All three inputs are required; missing or non-existent files abort the run.
        """.stripIndent()
    }
    // checkIfExists makes a wrong path fail loudly instead of silently
    // producing an empty channel and a "successful" run with no outputs.
    reads1_ch    = Channel.fromPath(params.reads1, checkIfExists: true)
    reads2_ch    = Channel.fromPath(params.reads2, checkIfExists: true)
    reference_ch = Channel.fromPath(params.reference, checkIfExists: true)

    FASTQC(reads1_ch, reads2_ch)
    TRIM(reads1_ch, reads2_ch)
    INDEX(reference_ch)

    ALIGN(reference_ch, INDEX.out.index_files,
          TRIM.out.trimmed_r1, TRIM.out.trimmed_r2)

    VARIANT_CALL(reference_ch, INDEX.out.index_files,
                 ALIGN.out.bam, ALIGN.out.bai)

    FILTER_VARIANTS(VARIANT_CALL.out.raw_vcf, VARIANT_CALL.out.raw_index)

    STATS(ALIGN.out.bam, ALIGN.out.bai,
          VARIANT_CALL.out.raw_vcf, FILTER_VARIANTS.out.filtered_vcf)
}
