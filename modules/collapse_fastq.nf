// Collapsing the trimmed read FASTQ data
process COLLAPSE_FASTQ {

    tag "${sample_id}"
    //label 'big_cpu' 'big mem' - would I need to add either of these? 

publishDir(
    "${params.outputs}/collapsed_fastq", 
    mode: 'copy'
)

input:
tuple val( sample_id ), path ( read )

output:
tuple val( sample_id ), path("*.collapsed.fasta"), emit: collapsed

script: 
"""
base=\$(basename ${read})
base=\${base%%.*}

zcat ${read} | fastx_collapser -i - -o ${sample_id}_\${base}.collapsed.fasta
# read(0) ... write code adn change output name and then repeat read(1)
"""

}