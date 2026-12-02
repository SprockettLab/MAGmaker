from os.path import splitext

rule index_contigs_bt2:
    input:
        contigs = lambda wildcards: get_contigs(wildcards.contig_sample,
                                                binning_df)
    output:
        temp(multiext("output/mapping/bowtie2/indexed_contigs/{contig_sample}",
                      ".1.bt2",
                      ".2.bt2",
                      ".3.bt2",
                      ".4.bt2",
                      ".rev.1.bt2",
                      ".rev.2.bt2"))
    log:
        "output/logs/mapping/bowtie2/indexed_contigs/{contig_sample}.log"
    benchmark:
        "output/benchmarks/mapping/bowtie2/indexed_contigs/{contig_sample}_benchmark.txt"
    conda:
        "../env/mapping.yaml"
    params:
        bt2b_command = config['params']['bowtie2']['bt2b_command'],
        extra = config['params']['bowtie2']['extra'],  # optional parameters
        indexbase = "output/mapping/bowtie2/indexed_contigs/{contig_sample}"
    threads:
        config['threads']['bowtie2_build']
    shell:
        """
        {params.bt2b_command} --threads {threads} \
        {input.contigs} {params.indexbase} 2> {log}
        """

rule map_reads_bt2:
    """
    Maps reads to contig files using bowtie2.
    """
    input:
        reads = lambda wildcards: nonhost_reads(wildcards.read_sample),
        db=rules.index_contigs_bt2.output
    output:
        aln=temp("output/mapping/bowtie2/mapped_reads/{read_sample}_Mapped_To_{contig_sample}.bam")
    params:
        ref="output/mapping/bowtie2/mapped_reads/{contig_sample}",
        bt2_command = config['params']['bowtie2']['bt2_command'],
        extra = config['params']['bowtie2']['extra'],  # optional parameters
    conda:
        "../env/mapping.yaml"
    threads:
        config['threads']['map_reads']
    benchmark:
        "output/benchmarks/mapping/bowtie2/mapped_reads/{read_sample}_Mapped_To_{contig_sample}.benchmark.txt"
    log:
        "output/logs/mapping/bowtie2/mapped_reads/{read_sample}_Mapped_To_{contig_sample}.log"
    shell:
        """
        # Map reads against reference genome
        {params.bt2_command} {params.extra} -p {threads} -x {params.ref} \
          -1 {input.reads[0]} -2 {input.reads[1]} \
          2> {log} | samtools view -bS - > {output.aln}

        """

rule index_contigs_minimap2:
    input:
        contigs = lambda wildcards: get_contigs(wildcards.contig_sample,
                                                binning_df)
    output:
        index = temp("output/mapping/minimap2/indexed_contigs/{contig_sample}.mmi")
    log:
        "output/logs/mapping/minimap2/indexed_contigs/{contig_sample}.log"
    benchmark:
        "output/benchmarks/mapping/minimap2/indexed_contigs/{contig_sample}_benchmark.txt"
    conda:
        "../env/mapping.yaml"
    threads:
        config['threads']['minimap2_index']
    # The 8 GB profile default killed minimap2 -d on every long-read and
    # hybrid assembly of WF18_Sprockett_2026 (1.2-2.2 Gbp drafts, 2026-11-25):
    # 10 of 110 rows never got an index. Escalates on retry like the mapping.
    retries:
        config['retries'].get('index_contigs_minimap2', 2)
    resources:
        mem_mb=mem_escalate('index_contigs_minimap2', base_default=32000),
        runtime=runtime_escalate('index_contigs_minimap2', base_default=240)
    shell:
        """
        minimap2 -d {output.index} {input.contigs} -t {threads} 2> {log}

        """

rule map_reads_minimap2:
    """
    Maps reads to contig files using minimap2.
    """
    input:
        reads = lambda wildcards: nonhost_reads(wildcards.read_sample),
        db=rules.index_contigs_minimap2.output.index
    output:
        aln=temp("output/mapping/minimap2/mapped_reads/{read_sample}_Mapped_To_{contig_sample}.bam")
    params:
        x=config['params']['minimap2']['x'],
        k=config['params']['minimap2']['k']
    conda:
        "../env/mapping.yaml"
    threads:
        config['threads']['minimap2_map_reads']
    benchmark:
        "output/benchmarks/mapping/minimap2/mapped_reads/{read_sample}_Mapped_To_{contig_sample}_benchmark.txt"
    log:
        "output/logs/mapping/minimap2/mapped_reads/{read_sample}_Mapped_To_{contig_sample}.log"
    retries:
        config['retries'].get('map_reads_minimap2', 2)
    resources:
        # Measured at 7972 MB against the 8000 MB default on a
        # 341-sample gut cohort -- 99.6%, the closest call in the
        # whole pipeline, across 4092 jobs. minimap2's index and
        # alignment buffers scale with assembly size, so a larger
        # reference crosses it.
        mem_mb=mem_escalate('map_reads_minimap2', base_default=12000),
        runtime=runtime_escalate('map_reads_minimap2', base_default=240)
    shell:
        """
        # Map reads against contigs
        minimap2 -a {input.db} {input.reads} -x {params.x} -K {params.k} -t {threads} \
        2> {log} | samtools view -bS - > {output.aln}

        """

rule sort_index_bam:
    """
    Sorts and indexes bam file.
    """
    input:
        aln="output/mapping/{mapper}/mapped_reads/{read_sample}_Mapped_To_{contig_sample}.bam"
    output:
        bam=temp("output/mapping/{mapper}/sorted_bams/{read_sample}_Mapped_To_{contig_sample}.bam"),
        index=temp("output/mapping/{mapper}/sorted_bams/{read_sample}_Mapped_To_{contig_sample}.bam.bai")
    conda:
        "../env/mapping.yaml"
    threads:
        config['threads']['sort_bam']
    benchmark:
        "output/benchmarks/mapping/{mapper}/sort_index_bam/{read_sample}_Mapped_To_{contig_sample}.txt"
    log:
        "output/logs/mapping/{mapper}/sort_index_bam/sort_index_bam/{read_sample}_Mapped_To_{contig_sample}.log"
    retries:
        config['retries'].get('sort_index_bam', 2)
    resources:
        # samtools sort -@ N defaults to ~768 MB per thread, so at 8
        # threads it sits just under the 8 GB default reservation
        # before any other overhead. Large BAMs cross it.
        mem_mb=mem_escalate('sort_index_bam', base_default=12000),
        runtime=runtime_escalate('sort_index_bam', base_default=480)
    shell:
        """
        # -m is per THREAD and samtools overshoots it, so this takes 60% of
        # the reservation and divides it by the thread count. Without -m,
        # samtools uses its 768 MB default however much memory the job was
        # given, and spills the remainder to temp files: at 8 threads that
        # is ~6 GB of a 24 GB reservation in RAM and everything else
        # written to shared storage, which is the resource that is actually
        # scarce here. Using the memory already reserved cuts the number of
        # temp chunks by roughly the same factor.
        MEM_PER_THREAD=$(( {resources.mem_mb} * 6 / 10 / {threads} ))
        samtools sort -m ${{MEM_PER_THREAD}}M \
            -o {output.bam} -@ {threads} {input.aln} 2> {log}
        samtools index -b -@ {threads} {output.bam} 2>> {log}
        """
