
rule plot_length:
    input:
        rules.length_distribution.output,
    output:
        report(
            "results/processed_files/{samples}_{build}_{method}_length_distribution.pdf",
            caption="../report/length_distribution.rst",
            category="Length Distribution",
        ),
    log:
        "logs/rule/plot_length/{samples}_{build}_{method}.log",
    benchmark:
        "logs/rule/plot_length/{samples}_{build}_{method}.benchmark.txt"
    conda:
        "../envs/plot_nuc.yaml"
    params:
        name="{samples}_{build}_{method}",
        script=scriptPath("lengthDistPlot.r"),
    shell:
        """
        Rscript {params.script} \
        -i {input} \
        -s {params.name} \
        -o {output} \
        -l {log}
        """


rule nucleotide_table:
    input:
        lambda w: input4rule(w, config["meta"], "nucleotide_table"),
    output:
        dinuc="results/{method}/{samples}/{samples}_{build}_sorted_dinucleotideTable.txt",
        nuc="results/{method}/{samples}/{samples}_{build}_sorted_nucleotideTable.txt",
    log:
        "logs/rule/nucleotide_table/{samples}_{build}_{method}.log",
    benchmark:
        "logs/rule/nucleotide_table/{samples}_{build}_{method}.benchmark.txt"
    conda:
        "../envs/utils.yaml"
    params:
        script=scriptPath("fa2kmerAbundanceTable.py"),
    shell:
        """
        (echo "`date -R`: Calculating dinucleotide abundance table..." &&
        python3 {params.script} \
        -i {input} \
        -k 2 \
        -o {output.dinuc} &&
        echo "`date -R`: Success! Dinucleotide abundance table is calculated." ||
        {{ echo "`date -R`: Dinucleotide abundace table cannot be calculated..."; rm {output.dinuc}; exit 1; }}  ) \
        > {log} 2>&1

        (echo "`date -R`: Calculating nucleotide abundance table..." &&
        python3 {params.script} \
        -i {input} \
        -k 1 \
        -o {output.nuc}  &&
        echo "`date -R`: Success! Nucleotide abundance table is calculated." ||
        {{ echo "`date -R`: Nucleotide abundace table cannot be calculated..."; rm {output.nuc}; exit 1; }}  ) \
        >> {log} 2>&1
        """


rule nucleotide_table_after_filt:
    input:
        lambda w: input4rule(w, config["meta"], "nucleotide_table", filtered=True),
    output:
        dinuc="results/{method}/{samples}/{samples}_{build}_sorted_filt_dinucleotideTable.txt",
        nuc="results/{method}/{samples}/{samples}_{build}_sorted_filt_nucleotideTable.txt",
    log:
        "logs/rule/nucleotide_table_after_filt/{samples}_{build}_{method}.log",
    benchmark:
        "logs/rule/nucleotide_table_after_filt/{samples}_{build}_{method}.benchmark.txt"
    conda:
        "../envs/utils.yaml"
    params:
        script=scriptPath("fa2kmerAbundanceTable.py"),
    shell:
        """
        (echo "`date -R`: Calculating dinucleotide abundance table..." &&
        python3 {params.script} \
        -i {input} \
        -k 2 \
        -o {output.dinuc} &&
        echo "`date -R`: Success! Dinucleotide abundance table is calculated." ||
        {{ echo "`date -R`: Dinucleotide abundace table cannot be calculated..."; rm {output.dinuc}; exit 1; }}  ) \
        > {log} 2>&1

        (echo "`date -R`: Calculating nucleotide abundance table..." &&
        python3 {params.script} \
        -i {input} \
        -k 1 \
        -o {output.nuc}  &&
        echo "`date -R`: Success! Nucleotide abundance table is calculated." ||
        {{ echo "`date -R`: Nucleotide abundace table cannot be calculated..."; rm {output.nuc}; exit 1; }}  ) \
        >> {log} 2>&1
        """


rule nucleotide_table_ds_sim:
    input:
        "results/{method}/{samples}/{samples}_{build}_ds_sim.fa",
    output:
        dinuc="results/{method}/{samples}/{samples}_{build}_DS_sim_dinucleotideTable.txt",
        nuc="results/{method}/{samples}/{samples}_{build}_DS_sim_nucleotideTable.txt",
    log:
        "logs/rule/nucleotide_table_ds_sim/{samples}_{build}_{method}.log",
    benchmark:
        "logs/rule/nucleotide_table_ds_sim/{samples}_{build}_{method}.benchmark.txt"
    conda:
        "../envs/utils.yaml"
    params:
        script=scriptPath("fa2kmerAbundanceTable.py"),
    shell:
        """
        (echo "`date -R`: Calculating dinucleotide abundance table..." &&
        python3 {params.script} \
        -i {input} \
        -k 2 \
        -o {output.dinuc} &&
        echo "`date -R`: Success! Dinucleotide abundance table is calculated." ||
        {{ echo "`date -R`: Dinucleotide abundace table cannot be calculated..."; rm {output.dinuc}; exit 1; }}  ) \
        > {log} 2>&1

        (echo "`date -R`: Calculating nucleotide abundance table..." &&
        python3 {params.script} \
        -i {input} \
        -k 1 \
        -o {output.nuc} &&
        echo "`date -R`: Success! Nucleotide abundance table is calculated." ||
        {{ echo "`date -R`: Nucleotide abundace table cannot be calculated..."; rm {output.nuc}; exit 1; }}  ) \
        >> {log} 2>&1
        """


rule nucleotide_table_xr_sim:
    input:
        "results/{method}/{samples}/{samples}_{build}_xr_sim.fa",
    output:
        dinuc="results/{method}/{samples}/{samples}_{build}_XR_sim_dinucleotideTable.txt",
        nuc="results/{method}/{samples}/{samples}_{build}_XR_sim_nucleotideTable.txt",
        filt="results/{method}/{samples}/{samples}_{build}_XR_sim_filt.fa",
    log:
        "logs/rule/nucleotide_table_xr_sim/{samples}_{build}_{method}.log",
    benchmark:
        "logs/rule/nucleotide_table_xr_sim/{samples}_{build}_{method}.benchmark.txt"
    conda:
        "../envs/utils.yaml"
    params:
        script=scriptPath("fa2kmerAbundanceTable.py"),
    shell:
        """
        len="$(awk 'BEGIN{{RS=">";ORS=""}}{{print length($2)"\\n"}}' {input} | sort -T "$(dirname {output.filt})" | uniq -c | sort -k1,1n | tail -1 | awk '{{print $2}}')"

        ( echo "`date -R`: Filtering by most occurred read length..." &&
        awk -v num="$len" \
        'BEGIN{{RS=">";ORS=""}}length($2)==num{{print ">"$0}}' \
        {input} > {output.filt} &&
        echo "`date -R`: Success!" ||
        {{ echo "`date -R`: Filtering is failed..."; exit 1; }} ) \
        > {log} 2>&1
        
        ( echo "`date -R`: Calculating dinucleotide abundance table..." &&
        python3 {params.script} \
        -i {output.filt} \
        -k 2 \
        -o {output.dinuc} &&
        echo "`date -R`: Success! Dinucleotide abundance table is calculated." ||
        {{ echo "`date -R`: Dinucleotide abundace table cannot be calculated..."; 
        exit 1; }} ) >> {log} 2>&1

        ( echo "`date -R`: Calculating nucleotide abundance table..." &&
        python3 {params.script} \
        -i {output.filt} \
        -k 1 \
        -o {output.nuc}  &&
        echo "`date -R`: Success! Nucleotide abundance table is calculated." ||
        {{ echo "`date -R`: Nucleotide abundace table cannot be calculated..."; \
        exit 1; }} ) >> {log} 2>&1
        """


rule plot_nuc:
    input:
        dinuc=rules.nucleotide_table.output.dinuc,
        nuc=rules.nucleotide_table.output.nuc,
    output:
        dinuc=report(
            "results/processed_files/{samples}_{build}_{method}_dinucleotideTable.pdf",
            caption="../report/dinucleotide.rst",
            category="Nucleotide Content",
        ),
        nuc=report(
            "results/processed_files/{samples}_{build}_{method}_nucleotideTable.pdf",
            caption="../report/nucleotide.rst",
            category="Nucleotide Content",
        ),
    log:
        "logs/rule/plot_nuc/{samples}_{build}_{method}.log",
    benchmark:
        "logs/rule/plot_nuc/{samples}_{build}_{method}.benchmark.txt"
    conda:
        "../envs/plot_nuc.yaml"
    params:
        motif=lambda w: getDinuc(w.samples, config["meta"][w.samples]["product"]),
        name="{samples}_{build}_{method}",
        script=scriptPath("nucleotidePlot.r"),
    shell:
        """
        Rscript {params.script} \
        -i {input.dinuc} \
        -k 2 \
        -s {params.name} \
        -f {params.motif} \
        -o {output.dinuc} \
        -l {log}

        Rscript {params.script} \
        -i {input.nuc} \
        -k 1 \
        -s {params.name} \
        -o {output.nuc} \
        -l {log}
        """


rule plot_nuc_after_filt:
    input:
        dinuc=rules.nucleotide_table_after_filt.output.dinuc,
        nuc=rules.nucleotide_table_after_filt.output.nuc,
    output:
        dinuc=report(
            "results/processed_files/{samples}_{build}_{method}_filt_dinucleotideTable.pdf",
            caption="../report/dinucleotide.rst",
            category="Nucleotide Content",
        ),
        nuc=report(
            "results/processed_files/{samples}_{build}_{method}_filt_nucleotideTable.pdf",
            caption="../report/nucleotide.rst",
            category="Nucleotide Content",
        ),
    log:
        "logs/rule/plot_nuc_after_filt/{samples}_{build}_{method}.log",
    benchmark:
        "logs/rule/plot_nuc_after_filt/{samples}_{build}_{method}.benchmark.txt"
    conda:
        "../envs/plot_nuc.yaml"
    params:
        motif=lambda w: getDinuc(w.samples, config["meta"][w.samples]["product"]),
        name="{samples}_{build}_{method}_filt",
        script=scriptPath("nucleotidePlot.r"),
    shell:
        """
        Rscript {params.script} \
        -i {input.dinuc} \
        -k 2 \
        -s {params.name} \
        -f {params.motif} \
        -o {output.dinuc} \
        -l {log}

        Rscript {params.script} \
        -i {input.nuc} \
        -k 1 \
        -s {params.name} \
        -o {output.nuc} \
        -l {log}
        """


rule plot_nuc_sim:
    input:
        dinuc="results/{method}/{samples}/{samples}_{build}_{method}_sim_dinucleotideTable.txt",
        nuc="results/{method}/{samples}/{samples}_{build}_{method}_sim_nucleotideTable.txt",
    output:
        dinuc=report(
            "results/processed_files/{samples}_{build}_{method}_sim_dinucleotideTable.pdf",
            caption="../report/dinucleotide.rst",
            category="Nucleotide Content",
        ),
        nuc=report(
            "results/processed_files/{samples}_{build}_{method}_sim_nucleotideTable.pdf",
            caption="../report/nucleotide.rst",
            category="Nucleotide Content",
        ),
    log:
        "logs/rule/plot_nuc_sim/{samples}_{build}_{method}.log",
    benchmark:
        "logs/rule/plot_nuc_sim/{samples}_{build}_{method}.benchmark.txt"
    conda:
        "../envs/plot_nuc.yaml"
    params:
        motif=lambda w: getDinuc(w.samples, config["meta"][w.samples]["product"]),
        name="{samples}_{build}_{method}_sim",
        script=scriptPath("nucleotidePlot.r"),
    shell:
        """
        Rscript {params.script} \
        -i {input.dinuc} \
        -k 2 \
        -s {params.name} \
        -f {params.motif} \
        -o {output.dinuc} \
        -l {log}

        Rscript {params.script} \
        -i {input.nuc} \
        -k 1 \
        -s {params.name} \
        -o {output.nuc} \
        -l {log}
        """
