
rule genome_download:
    output:
        "resources/ref_genomes/{build}/genome_{build}.fa",
    log:
        "logs/rule/genome_download/{build}.log",
    benchmark:
        "logs/rule/genome_download/{build}.benchmark.txt"
    conda:
        "../envs/utils.yaml"
    params:
        link=config["genome"]["link"],
        build=config["genome"]["build"],
    shell:
        """
        exec > {log} 2>&1

        wget {params.link} -O {output}.gz
        gunzip {output}.gz
        """


rule mappability_download:
    output:
        "resources/ref_genomes/{build}/mappability_{build}.bed",
    log:
        "logs/rule/mappability_download/{build}.log",
    benchmark:
        "logs/rule/mappability_download/{build}.benchmark.txt"
    conda:
        "../envs/utils.yaml"
    params:
        link=mappabilityLink(),
    shell:
        """
        exec > {log} 2>&1
        trap 'rm -f {output}.download' EXIT

        wget {params.link} -O {output}.download
        if gzip -t {output}.download 2>/dev/null; then
            gunzip -c {output}.download > {output}
        else
            mv {output}.download {output}
        fi
        """


rule genome_build:
    input:
        rules.genome_download.output,
    output:
        multiext(
            "resources/ref_genomes/{build}/Bowtie2/genome_{build}",
            ".1.bt2",
            ".2.bt2",
            ".3.bt2",
            ".4.bt2",
            ".rev.1.bt2",
            ".rev.2.bt2",
        ),
    log:
        "logs/rule/genome_build/{build}.log",
    benchmark:
        "logs/rule/genome_build/{build}.benchmark.txt"
    conda:
        "../envs/preprocess.yaml"
    threads: 16
    params:
        extra="",
        name=lambda w, output: bowtie2Prefix(output[0]),
    shell:
        """
        exec > {log} 2>&1

        bowtie2-build --threads {threads} \
        {params.extra} \
        {input} \
        {params.name}
        """


rule genome_indexing:
    input:
        rules.genome_download.output,
    output:
        "resources/ref_genomes/{build}/genome_{build}.fa.fai",
    log:
        "logs/rule/genome_indexing/{build}.log",
    benchmark:
        "logs/rule/genome_indexing/{build}.benchmark.txt"
    conda:
        "../envs/preprocess.yaml"
    shell:
        """
        exec > {log} 2>&1

        samtools faidx {input}
        """


rule genome_index2ron:
    input:
        rules.genome_indexing.output,
    output:
        "resources/ref_genomes/{build}/genome_{build}.ron",
    log:
        "logs/rule/genome_index2ron/{build}.log",
    benchmark:
        "logs/rule/genome_index2ron/{build}.benchmark.txt"
    conda:
        "../envs/utils.yaml"
    params:
        script=scriptPath("idx2ron.py"),
    shell:
        "python3 {params.script} -i {input} -o {output} -l {log}"
