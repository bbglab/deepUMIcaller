process SPLITBAMCHROM {
    tag "$meta.id"
    label 'genomic_prep'
    
    conda "bioconda::samtools=1.20"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/samtools:1.20--h50ea8bc_1' :
        'biocontainers/samtools:1.20--h50ea8bc_1' }"

    input:
    tuple val(meta), path(bam), path(bai)

    output:
    tuple val(meta), path("*.chr*.bam")             , emit: chrom_bams
    tuple val(meta), path("*.chr*.bam.bai")         , emit: chrom_bais
    tuple val(meta), path("*.unknown.bam")          , emit: unknown_bam
    tuple val(meta), path("*.unknown.bam.bai")      , emit: unknown_bai
    tuple val(meta), path("*_filtering_stats.txt")  , emit: filtering_stats
    path "versions.yml"                             , emit: versions

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    # Single pass over the BAM index: contig, length, mapped, unmapped
    samtools idxstats ${bam} > ${prefix}.idxstats.tsv

    # Total reads in the input BAM (mapped + unmapped, from idxstats)
    total_reads=\$(awk '{sum += \$3 + \$4} END {print sum + 0}' ${prefix}.idxstats.tsv)

    echo "Chromosome Total_Reads Unpaired_Reads Paired_Reads Percentage_Unpaired((unpaired/unpaired+paired)*100) Percentage_Paired(paired/total)" > ${prefix}_filtering_stats.txt

    # Select the major chromosomes only: a single number (1-22) or a single letter
    # (X, Y, M/MT), optionally prefixed with "chr". Everything else (scaffolds,
    # unplaced/unlocalised contigs, HLA, decoys, alt loci) goes to the unknown BAM.
    # Output columns: <contig in BAM> <normalised name>
    awk -F'\\t' '\$3 > 0 {
        c = \$1
        n = c
        sub(/^chr/, "", n)
        if (n == "MT") n = "M"
        if (n ~ /^([0-9]+|[A-Za-z])\$/) print c "\\tchr" n
    }' ${prefix}.idxstats.tsv > ${prefix}.contigs.tsv

    # Split each major chromosome in a single pass over the BAM
    while read -r contig name; do
        [ -z "\$contig" ] && continue
        samtools view $args -@ $task.cpus -b ${bam} "\$contig" -o ${prefix}.\${name}.bam
        samtools index -@ $task.cpus ${prefix}.\${name}.bam

        # Read counts: total from idxstats, unpaired/paired from the split BAM
        chrom_total=\$(awk -v c="\$contig" '\$1 == c {print \$3 + \$4}' ${prefix}.idxstats.tsv)
        unpaired=\$(samtools view -@ $task.cpus -c -f 1 -F 2 ${prefix}.\${name}.bam)
        paired=\$(samtools view -@ $task.cpus -c ${prefix}.\${name}.bam)
        percentage_unpaired=\$(awk -v unpaired="\$unpaired" -v paired="\$paired" 'BEGIN {total = unpaired + paired; if (total > 0) printf "%.2f", (unpaired / total) * 100; else print "0.00"}')
        percentage_paired=\$(awk -v paired="\$paired" -v total="\$chrom_total" 'BEGIN {if (total > 0) printf "%.2f", (paired / total) * 100; else print "0.00"}')
        echo "\$name \$chrom_total \$unpaired \$paired \$percentage_unpaired \$percentage_paired" >> ${prefix}_filtering_stats.txt
    done < ${prefix}.contigs.tsv

    # Create unknown.bam with all remaining reads (scaffolds, decoys, HLA, alt loci, ...)
    awk -F'\\t' '\$3 > 0 {print \$1}' ${prefix}.idxstats.tsv | grep -vxF -f <(cut -f1 ${prefix}.contigs.tsv) > ${prefix}.unknown_refs.txt || true
    if [ -s ${prefix}.unknown_refs.txt ]; then
        samtools view $args -@ $task.cpus -b ${bam} \$(cat ${prefix}.unknown_refs.txt) -o ${prefix}.unknown.bam
        samtools index -@ $task.cpus ${prefix}.unknown.bam

        unknown_total=\$(awk 'NR == FNR {keep[\$1]; next} (\$1 in keep) {sum += \$3 + \$4} END {print sum + 0}' ${prefix}.unknown_refs.txt ${prefix}.idxstats.tsv)
        unpaired_unknown=\$(samtools view -@ $task.cpus -c -f 1 -F 2 ${prefix}.unknown.bam)
        paired_unknown=\$(samtools view -@ $task.cpus -c ${prefix}.unknown.bam)
        percentage_unpaired_unknown=\$(awk -v unpaired="\$unpaired_unknown" -v paired="\$paired_unknown" 'BEGIN {total = unpaired + paired; if (total > 0) printf "%.2f", (unpaired / total) * 100; else print "0.00"}')
        percentage_paired_unknown=\$(awk -v paired="\$paired_unknown" -v total="\$unknown_total" 'BEGIN {if (total > 0) printf "%.2f", (paired / total) * 100; else print "0.00"}')

        echo "unknown \$unknown_total \$unpaired_unknown \$paired_unknown \$percentage_unpaired_unknown \$percentage_paired_unknown" >> ${prefix}_filtering_stats.txt
    else
        touch ${prefix}.unknown.bam
        touch ${prefix}.unknown.bam.bai
        echo "unknown 0 0 0 0.00 0.00" >> ${prefix}_filtering_stats.txt
    fi

    #  Add total statistics
    total_unpaired=\$(awk 'NR > 1 {sum += \$3} END {print sum + 0}' ${prefix}_filtering_stats.txt)
    total_paired=\$(awk 'NR > 1 {sum += \$4} END {print sum + 0}' ${prefix}_filtering_stats.txt)
    percentage_total_unpaired=\$(awk -v unpaired="\$total_unpaired" -v paired="\$total_paired" 'BEGIN {total = unpaired + paired; if (total > 0) printf "%.2f", (unpaired / total) * 100; else print "0.00"}')
    percentage_total_paired=\$(awk -v paired="\$total_paired" -v total="\$total_reads" 'BEGIN {if (total > 0) printf "%.2f", (paired / total) * 100; else print "0.00"}')

    echo "Total \$total_reads \$total_unpaired \$total_paired \$percentage_total_unpaired \$percentage_total_paired" >> ${prefix}_filtering_stats.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.chr1.bam ${prefix}.chr1.bam.bai ${prefix}.chr2.bam ${prefix}.chr2.bam.bai ${prefix}.chrX.bam ${prefix}.chrX.bam.bai ${prefix}.chrY.bam ${prefix}.chrY.bam.bai ${prefix}.unknown.bam ${prefix}.unknown.bam.bai
    touch ${prefix}_filtering_stats.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(echo \$(samtools --version 2>&1) | sed 's/^.*samtools //; s/Using.*\$//')
    END_VERSIONS
    """
}