
rule simulation_ds:
    wildcard_constraints:
        sim="|_noinput",
    input:
        bed=rules.comb_strands.output,
        genome=rules.genome_download.output,
        bowtie2="resources/ref_genomes/{build}/Bowtie2/genome_{build}.1.bt2",
        inp_file=lambda w: input4rule(w, config["meta"], "simulation_ds"),
    output:
        bed="results/{method}/{samples}/{samples}_{build}_DS_sim{sim}.bed",  
        fa="results/{method}/{samples}/{samples}_{build}_ds_sim{sim}.fa",
    params:
        ref_genome="resources/ref_genomes/{build}/Bowtie2/genome_{build}",
    threads: 16
    log:
        "logs/rule/simulation_ds/{samples}_{build}_{method}{sim}.log",
    benchmark:
        "logs/rule/simulation_ds/{samples}_{build}_{method}{sim}.benchmark.txt",
    conda:
        "../envs/preprocess.yaml"
    shell:
        """
        workflow/scripts/simulation.sh \
        {input.bed} \
        {input.genome} \
        {input.inp_file} \
        {params.ref_genome} \
        {output.bed} \
        {output.fa} \
        {log}
        """

rule simulation_xr:
    wildcard_constraints:
        sim="|_noinput",
    input:
        bed=rules.sort_filter.output,
        genome=rules.genome_download.output,
        bowtie2="resources/ref_genomes/{build}/Bowtie2/genome_{build}.1.bt2", 
        inp_file=lambda w: input4rule(w, config["meta"], "simulation_xr"),
    output:
        bed="results/{method}/{samples}/{samples}_{build}_XR_sim{sim}.bed",
        fa="results/{method}/{samples}/{samples}_{build}_xr_sim{sim}.fa",
    params:
        ref_genome="resources/ref_genomes/{build}/Bowtie2/genome_{build}",
    threads: 16
    log:
        "logs/rule/simulation_xr/{samples}_{build}_{method}{sim}.log",
    benchmark:
        "logs/rule/simulation_xr/{samples}_{build}_{method}{sim}.benchmark.txt",
    conda:
        "../envs/preprocess.yaml"
    shell:
        """
        workflow/scripts/simulation.sh \
        {input.bed} \
        {input.genome} \
        {input.inp_file} \
        {params.ref_genome} \
        {output.bed} \
        {output.fa} \
        {log}
        """