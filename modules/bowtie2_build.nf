process BOWTIE2_BUILD {
    tag "${name}"
    label 'process_low'
    conda 'bioconda::bowtie2=2.5.4'

    input:
    tuple val(name), path(fasta)

    output:
    tuple val(name), path("bowtie2_index"), emit: index
    tuple val("${task.process}"), val('bowtie2'), eval("bowtie2 --version 2>&1 | head -n1 | grep -oE '[0-9]+(\\.[0-9]+)+' || true"), topic: versions

    script:
    """
    mkdir -p bowtie2_index
    bowtie2-build --threads ${task.cpus} ${fasta} bowtie2_index/${name}
    """

    stub:
    """
    mkdir -p bowtie2_index
    touch bowtie2_index/${name}.1.bt2
    """
}
