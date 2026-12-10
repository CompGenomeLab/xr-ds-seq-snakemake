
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
        name="{samples}",
        outdir=lambda w, output: outDir(output[0]),
    shell:
        """
        touch {params.outdir}/{params.name}.fastq
        touch {log}

        mkdir -p {params.outdir}/tmp

        srrList=$(echo {params.srr} | tr ":" "\\n")
        echo $srrList >> {log}

        if [ -z "$srrList" ]; then
            echo "`date -R`: No SRR id given..." >> {log}
            exit 1
        fi

        for srr in $srrList; do
            (echo "`date -R`: Downloading $srr files..." &&
            prefetch $srr \
            -O {params.outdir}/tmp &&
            vdb-validate {params.outdir}/tmp/$srr &&
            fastq-dump \
            {params.outdir}/tmp/${{srr}}/${{srr}}.sra \
            --outdir {params.outdir}/tmp &&
            echo "`date -R`: Download is successful!" ||
            {{ echo "`date -R`: Process failed..."; exit 1; }} ) \
            >> {log} 2>&1

            cat {params.outdir}/tmp/${{srr}}.fastq >> {params.outdir}/{params.name}.fastq

            rm {params.outdir}/tmp/${{srr}}.fastq ; done

        (echo "`date -R`: Zipping srr file..." &&
        gzip {params.outdir}/{params.name}.fastq &&
        [ -n "$(zcat {output} | head -c 1)" ] &&
        echo "`date -R`: Zipping is successful!" || 
        {{ echo "`date -R`: Process failed..."; rm {output}; exit 1; }} ) \
        >> {log} 2>&1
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
        name="{samples}",
        outdir=lambda w, output: outDir(output.read1),
    shell:
        """
        touch {params.outdir}/{params.name}_1.fastq
        touch {params.outdir}/{params.name}_2.fastq
        touch {log}
        echo "`date -R`: paired-end layout" >> {log}

        mkdir -p {params.outdir}/tmp

        srrList=$(echo {params.srr} | tr ":" "\\n")
        echo $srrList >> {log}

        if [ -z "$srrList" ]; then
            echo "`date -R`: No SRR id given..." >> {log}
            exit 1
        fi

        for srr in $srrList; do
            (echo "`date -R`: Downloading $srr files..." &&
            prefetch $srr \
            -O {params.outdir}/tmp/ &&
            vdb-validate {params.outdir}/tmp/$srr &&
            fastq-dump \
            {params.outdir}/tmp/${{srr}}/${{srr}}.sra \
            --outdir {params.outdir}/tmp/ \
            --split-files &&
            echo "`date -R`: Download is successful!" ||
            {{ echo "`date -R`: Process failed..."; exit 1; }}  ) \
            >> {log} 2>&1

            cat {params.outdir}/tmp/${{srr}}_1.fastq >> {params.outdir}/{params.name}_1.fastq
            cat {params.outdir}/tmp/${{srr}}_2.fastq >> {params.outdir}/{params.name}_2.fastq

            rm {params.outdir}/tmp/${{srr}}_1.fastq
            rm {params.outdir}/tmp/${{srr}}_2.fastq ; done

        (echo "`date -R`: Zipping srr file..." &&
        gzip {params.outdir}/{params.name}_1.fastq &&
        gzip {params.outdir}/{params.name}_2.fastq &&
        [ -n "$(zcat {output.read1} | head -c 1)" ] &&
        [ -n "$(zcat {output.read2} | head -c 1)" ] &&
        echo "`date -R`: Zipping is successful!" || 
        {{ echo "`date -R`: Process failed..."; rm -f {output}; exit 1; }}  ) \
        >> {log} 2>&1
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
        name="{samples}",
        outdir=lambda w, output: outDir(output[0]),
    shell:
        """
        touch {params.outdir}/{params.name}.fastq
        touch {log}

        srrList=$(echo {params.name} | tr ":" "\\n")
        echo "`date -R`: $srrList" >> {log}

        mkdir -p {params.outdir}/tmp

        for srr in $srrList; do
            (echo "`date -R`: Downloading $srr files..." &&
            prefetch $srr \
            -O {params.outdir}/tmp/ &&
            vdb-validate {params.outdir}/tmp/$srr &&
            fastq-dump \
            {params.outdir}/tmp/${{srr}}/${{srr}}.sra \
            --outdir {params.outdir}/tmp/ &&
            echo "`date -R`: Download is successful!" ||
            {{ echo "`date -R`: Process failed..."; exit 1; }} ) \
            >> {log} 2>&1

            cat {params.outdir}/tmp/${{srr}}.fastq >> {params.outdir}/{params.name}.fastq

            rm {params.outdir}/tmp/${{srr}}.fastq ; done

        (echo "`date -R`: Zipping srr file..." &&
        gzip {params.outdir}/{params.name}.fastq &&
        [ -n "$(zcat {output} | head -c 1)" ] &&
        echo "`date -R`: Zipping is successful!" || 
        {{ echo "`date -R`: Process failed..."; rm {output}; exit 1; }} ) \
        >> {log} 2>&1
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
        name="{samples}",
        outdir=lambda w, output: outDir(output.read1),
    shell:
        """
        touch {params.outdir}/{params.name}_1.fastq
        touch {params.outdir}/{params.name}_2.fastq
        touch {log}
        echo "`date -R`: paired-end layout" >> {log}

        mkdir -p {params.outdir}/tmp/

        srrList=$(echo {params.name} | tr ":" "\\n")
        echo "`date -R`: $srrList" >> {log}

        for srr in $srrList; do
            (echo "`date -R`: Downloading $srr files..." &&
            prefetch $srr \
            -O {params.outdir}/tmp/ &&
            vdb-validate {params.outdir}/tmp/$srr &&
            fastq-dump \
            {params.outdir}/tmp/${{srr}}/${{srr}}.sra \
            --outdir {params.outdir}/tmp/ \
            --split-files &&
            echo "`date -R`: Download is successful!" ||
            {{ echo "`date -R`: Process failed..."; exit 1; }}  ) \
            >> {log} 2>&1

            cat {params.outdir}/tmp/${{srr}}_1.fastq >> {params.outdir}/{params.name}_1.fastq
            cat {params.outdir}/tmp/${{srr}}_2.fastq >> {params.outdir}/{params.name}_2.fastq ; done

        (echo "`date -R`: Zipping srr file..." &&
        gzip {params.outdir}/{params.name}_1.fastq &&
        gzip {params.outdir}/{params.name}_2.fastq &&
        [ -n "$(zcat {output.read1} | head -c 1)" ] &&
        [ -n "$(zcat {output.read2} | head -c 1)" ] &&
        echo "`date -R`: Zipping is successful!" || 
        {{ echo "`date -R`: Process failed..."; rm -f {output}; exit 1; }}  ) \
        >> {log} 2>&1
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
