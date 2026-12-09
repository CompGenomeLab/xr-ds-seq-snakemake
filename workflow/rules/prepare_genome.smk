
rule genome_download:
    output:
        "resources/ref_genomes/{build}/genome_{build}.fa"
    params:
        link=config["genome"]["link"],
        build=config["genome"]["build"],
    log:
        "logs/rule/genome_download/{build}.log",
    benchmark:
        "logs/rule/genome_download/{build}.benchmark.txt",
    conda:
        "../envs/utils.yaml"
    shell:
        """
        (echo "`date -R`: Downloading {params.build} genome..." &&
        wget {params.link} -O {output}.gz &&
        gunzip {output}.gz &&
        echo "`date -R`: Success!" || 
        {{ echo "`date -R`: Process failed..."; exit 1; }} ) > {log} 2>&1
        """

rule mappability_download:
    output:
        "resources/ref_genomes/{build}/mappability_{build}.bed"
    params:
        link=mappabilityLink(),
    log:
        "logs/rule/mappability_download/{build}.log",
    benchmark:
        "logs/rule/mappability_download/{build}.benchmark.txt",
    conda:
        "../envs/utils.yaml"
    shell:
        """
        (echo "`date -R`: Downloading {wildcards.build} mappability file..." &&
        wget {params.link} -O {output}.download &&
        if gzip -t {output}.download 2>/dev/null; then
            gunzip -c {output}.download > {output}
        else
            mv {output}.download {output}
        fi &&
        rm -f {output}.download &&
        echo "`date -R`: Success!" ||
        {{ echo "`date -R`: Process failed..."; rm -f {output} {output}.download; exit 1; }} ) > {log} 2>&1
        """

rule genome_build:
    input:
        rules.genome_download.output,
    output:
        multiext(
        "resources/ref_genomes/{build}/Bowtie2/genome_{build}",
        ".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"),
    log: 
        "logs/rule/genome_build/{build}.log",
    benchmark:
        "logs/rule/genome_build/{build}.benchmark.txt",
    params:
        extra="",
        name=lambda w, output: bowtie2Prefix(output[0]),
    conda:
        "../envs/preprocess.yaml" 
    threads: 
        16
    shell: 
        """
        (echo "`date -R`: Building indexes..." &&
        bowtie2-build --threads {threads} \
        {params.extra} \
        {input} \
        {params.name} &&
        echo "`date -R`: Success! Indexes are build." || 
        {{ echo "`date -R`: Process failed..."; exit 1; }}  ) > {log} 2>&1
        """

rule genome_indexing:
    input:
        rules.genome_download.output,
    output:
        "resources/ref_genomes/{build}/genome_{build}.fa.fai",
    log: 
        "logs/rule/genome_indexing/{build}.log",
    benchmark:
        "logs/rule/genome_indexing/{build}.benchmark.txt",
    conda:
        "../envs/preprocess.yaml"
    shell:
        """
        (echo "`date -R`: Creating fai file..." &&
        samtools faidx {input} &&
        echo "`date -R`: Success!" || 
        {{ echo "`date -R`: Process failed..."; exit 1; }}  ) > {log} 2>&1
        """

rule genome_index2ron:
    input:
        rules.genome_indexing.output,
    output:
        "resources/ref_genomes/{build}/genome_{build}.ron",
    params:
        script=scriptPath("idx2ron.py"),
    log:
        "logs/rule/genome_index2ron/{build}.log",
    benchmark:
        "logs/rule/genome_index2ron/{build}.benchmark.txt",
    conda:
        "../envs/utils.yaml"
    shell:
        "python3 {params.script} -i {input} -o {output} -l {log}"
