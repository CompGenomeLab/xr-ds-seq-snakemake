
rule simulation_ds:
    input:
        bed=rules.comb_strands.output,
        genome=rules.genome_download.output,
        bowtie2="resources/ref_genomes/{build}/Bowtie2/genome_{build}.1.bt2",
        inp_file=lambda w: input4rule(w, config["meta"], "simulation_ds"),
    output:
        bed=temp("results/{method}/{samples}/{samples}_{build}_DS_sim_raw.bed"),  
        fa="results/{method}/{samples}/{samples}_{build}_ds_sim.fa",
    params:
        ref_genome=lambda w, input: bowtie2Prefix(input.bowtie2),
        script=scriptPath("simulation.sh"),
    threads: 16
    log:
        "logs/rule/simulation_ds/{samples}_{build}_{method}.log",
    benchmark:
        "logs/rule/simulation_ds/{samples}_{build}_{method}.benchmark.txt",
    conda:
        "../envs/preprocess.yaml"
    shell:
        """
        bash {params.script} \
        {input.bed} \
        {input.genome} \
        {input.inp_file} \
        {params.ref_genome} \
        {output.bed} \
        {output.fa} \
        {log}
        """

rule simulation_xr:
    input:
        bed=rules.sort_filter.output,
        genome=rules.genome_download.output,
        bowtie2="resources/ref_genomes/{build}/Bowtie2/genome_{build}.1.bt2", 
        inp_file=lambda w: input4rule(w, config["meta"], "simulation_xr"),
    output:
        bed=temp("results/{method}/{samples}/{samples}_{build}_XR_sim_raw.bed"),
        fa="results/{method}/{samples}/{samples}_{build}_xr_sim.fa",
    params:
        ref_genome=lambda w, input: bowtie2Prefix(input.bowtie2),
        script=scriptPath("simulation.sh"),
    threads: 16
    log:
        "logs/rule/simulation_xr/{samples}_{build}_{method}.log",
    benchmark:
        "logs/rule/simulation_xr/{samples}_{build}_{method}.benchmark.txt",
    conda:
        "../envs/preprocess.yaml"
    shell:
        """
        bash {params.script} \
        {input.bed} \
        {input.genome} \
        {input.inp_file} \
        {params.ref_genome} \
        {output.bed} \
        {output.fa} \
        {log}
        """
rule filter_sim:
    input:
        bed="results/{method}/{samples}/{samples}_{build}_{method}_sim_raw.bed",
        mappability=mappabilityInput,
    output:
        "results/{method}/{samples}/{samples}_{build}_{method}_sim.bed",
    params:
        filt=config["filter"],
        mappability_link=mappabilityLink(),
        script=scriptPath("filter_bed.sh"),
    log:
        "logs/rule/filter_sim/{samples}_{build}_{method}.log",
    benchmark:
        "logs/rule/filter_sim/{samples}_{build}_{method}.benchmark.txt",
    conda:
        "../envs/preprocess.yaml"
    shell:
        """
        (echo "`date -R`: Filtering simulated reads by chromosomes and mappability..." &&
        bash {params.script} {input.bed} {output} {params.filt} "{input.mappability}" &&
        echo "`date -R`: Success! Simulated reads are filtered." || 
        {{ echo "`date -R`: Process failed..."; rm -f {output}; exit 1; }} ) > {log} 2>&1
        """
