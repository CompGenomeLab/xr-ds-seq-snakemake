
rule sra_se:
    output:
        "resources/samples/{samples}.fastq.gz",
    log:
        "logs/rule/sra_se/{samples}.log",
    benchmark:
        "logs/rule/sra_se/{samples}.benchmark.txt"
    wildcard_constraints:
        samples=getSRRSamples(config["meta"]),
    conda:
        "../envs/sra.yaml"
    threads: 6
    params:
        srr=lambda w: getSRR(w, config["meta"]),
        tmp=lambda w, output: f"{outDir(output[0])}/tmp/{w.samples}",
        script=scriptPath("sra_download.sh"),
    shell:
        """
        bash {params.script} single {params.srr} {params.tmp} \
        {threads} {output} > {log} 2>&1
        """


rule sra_pe:
    output:
        read1="resources/samples/{samples}_1.fastq.gz",
        read2="resources/samples/{samples}_2.fastq.gz",
    log:
        "logs/rule/sra_pe/{samples}.log",
    benchmark:
        "logs/rule/sra_pe/{samples}.benchmark.txt"
    wildcard_constraints:
        samples=getSRRSamples(config["meta"]),
    conda:
        "../envs/sra.yaml"
    threads: 6
    params:
        srr=lambda w: getSRR(w, config["meta"]),
        tmp=lambda w, output: f"{outDir(output.read1)}/tmp/{w.samples}",
        script=scriptPath("sra_download.sh"),
    shell:
        """
        bash {params.script} paired {params.srr} {params.tmp} \
        {threads} {output.read1} {output.read2} > {log} 2>&1
        """


rule sra_se_input:
    output:
        "resources/input/{samples}.fastq.gz",
    log:
        "logs/rule/sra_se_input/{samples}.log",
    benchmark:
        "logs/rule/sra_se_input/{samples}.benchmark.txt"
    wildcard_constraints:
        samples="|".join(getPossibleInputNames(config["meta"])),
    conda:
        "../envs/sra.yaml"
    threads: 6
    params:
        srr="{samples}",
        tmp=lambda w, output: f"{outDir(output[0])}/tmp/{w.samples}",
        script=scriptPath("sra_download.sh"),
    shell:
        """
        bash {params.script} single {params.srr} {params.tmp} \
        {threads} {output} > {log} 2>&1
        """


rule sra_pe_input:
    output:
        read1="resources/input/{samples}_1.fastq.gz",
        read2="resources/input/{samples}_2.fastq.gz",
    log:
        "logs/rule/sra_pe_input/{samples}.log",
    benchmark:
        "logs/rule/sra_pe_input/{samples}.benchmark.txt"
    wildcard_constraints:
        samples="|".join(getPossibleInputNames(config["meta"])),
    conda:
        "../envs/sra.yaml"
    threads: 6
    params:
        srr="{samples}",
        tmp=lambda w, output: f"{outDir(output.read1)}/tmp/{w.samples}",
        script=scriptPath("sra_download.sh"),
    shell:
        """
        bash {params.script} paired {params.srr} {params.tmp} \
        {threads} {output.read1} {output.read2} > {log} 2>&1
        """


rule rename_raw:
    input:
        r1="resources/samples/{samples}_R1.fastq.gz",
        r2="resources/samples/{samples}_R2.fastq.gz",
    output:
        r1="resources/samples/{samples}_1.fastq.gz",
        r2="resources/samples/{samples}_2.fastq.gz",
    log:
        "logs/rule/rename_raw/{samples}.log",
    benchmark:
        "logs/rule/rename_raw/{samples}.benchmark.txt"
    shell:
        """
        ln -f {input.r1} {output.r1}

        ln -f {input.r2} {output.r2}
        """


rule rename_raw_input:
    input:
        r1="resources/input/{samples}_R1.fastq.gz",
        r2="resources/input/{samples}_R2.fastq.gz",
    output:
        r1="resources/input/{samples}_1.fastq.gz",
        r2="resources/input/{samples}_2.fastq.gz",
    log:
        "logs/rule/rename_raw_input/{samples}.log",
    benchmark:
        "logs/rule/rename_raw_input/{samples}.benchmark.txt"
    shell:
        """
        ln -f {input.r1} {output.r1}

        ln -f {input.r2} {output.r2}
        """
