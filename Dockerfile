FROM condaforge/miniforge3:26.9.4-2
LABEL io.github.snakemake.containerized="true"
LABEL io.github.snakemake.conda_env_hash="a88979c57960d50011a7dc6434746a11b10713290c968fa43e6db773dae82e0e"
# Conda environment:
#   source: workflow/envs/bedGraphToBigWig.yaml
#   prefix: /conda-envs/0671a1d531fae9081e0285c17d222623
#   name: bedGraphToBigWig
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::ucsc-bedgraphtobigwig ==482
RUN mkdir -p /conda-envs/0671a1d531fae9081e0285c17d222623
COPY workflow/envs/bedGraphToBigWig.yaml /conda-envs/0671a1d531fae9081e0285c17d222623/environment.yaml
# Conda environment:
#   source: workflow/envs/cutadapt.yaml
#   prefix: /conda-envs/8a4d4cd92016ec1f0ee17346f4344df1
#   name: cutadapt
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::cutadapt =5.1
RUN mkdir -p /conda-envs/8a4d4cd92016ec1f0ee17346f4344df1
COPY workflow/envs/cutadapt.yaml /conda-envs/8a4d4cd92016ec1f0ee17346f4344df1/environment.yaml
# Conda environment:
#   source: workflow/envs/deeptools.yaml
#   prefix: /conda-envs/14d79ffb2b16258d824ef0b8e4919df0
#   name: deeptools
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::deeptools ==3.5.6
RUN mkdir -p /conda-envs/14d79ffb2b16258d824ef0b8e4919df0
COPY workflow/envs/deeptools.yaml /conda-envs/14d79ffb2b16258d824ef0b8e4919df0/environment.yaml
# Conda environment:
#   source: workflow/envs/fastqc.yaml
#   prefix: /conda-envs/34f855d666837ffa532457bd2aa5fc0b
#   name: fastqc
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::fastqc ==0.12.1
RUN mkdir -p /conda-envs/34f855d666837ffa532457bd2aa5fc0b
COPY workflow/envs/fastqc.yaml /conda-envs/34f855d666837ffa532457bd2aa5fc0b/environment.yaml
# Conda environment:
#   source: workflow/envs/picard.yaml
#   prefix: /conda-envs/c92ecd4a61b641ee86e20e2718123db8
#   name: picard
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::picard =3.4.0
RUN mkdir -p /conda-envs/c92ecd4a61b641ee86e20e2718123db8
COPY workflow/envs/picard.yaml /conda-envs/c92ecd4a61b641ee86e20e2718123db8/environment.yaml
# Conda environment:
#   source: workflow/envs/plot_nuc.yaml
#   prefix: /conda-envs/e4125f0761c4bcb2ef9af4047590c1b3
#   name: plot_nuc
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - conda-forge::r-base ==4.3.3
#     - conda-forge::r-argparser ==0.7.2
#     - conda-forge::r-ggplot2 ==3.5.2
#     - conda-forge::r-dplyr ==1.1.4
#     - conda-forge::r-tidyr ==1.3.1
#     - conda-forge::r-logger ==0.4.0
RUN mkdir -p /conda-envs/e4125f0761c4bcb2ef9af4047590c1b3
COPY workflow/envs/plot_nuc.yaml /conda-envs/e4125f0761c4bcb2ef9af4047590c1b3/environment.yaml
# Conda environment:
#   source: workflow/envs/preprocess.yaml
#   prefix: /conda-envs/6579b1863dd84e43e8c35cd1e4480da9
#   name: preprocess
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::bedtools =2.31.1
#     - bioconda::bowtie2 =2.5.4
#     - bioconda::samtools =1.22.1
#     - bioconda::boquila =0.6.1
RUN mkdir -p /conda-envs/6579b1863dd84e43e8c35cd1e4480da9
COPY workflow/envs/preprocess.yaml /conda-envs/6579b1863dd84e43e8c35cd1e4480da9/environment.yaml
# Conda environment:
#   source: workflow/envs/sra.yaml
#   prefix: /conda-envs/4c62834d73d2a37192f2059b65519fe8
#   name: sra
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::sra-tools ==3.2.1
#     - conda-forge::pigz ==2.8
RUN mkdir -p /conda-envs/4c62834d73d2a37192f2059b65519fe8
COPY workflow/envs/sra.yaml /conda-envs/4c62834d73d2a37192f2059b65519fe8/environment.yaml
# Conda environment:
#   source: workflow/envs/utils.yaml
#   prefix: /conda-envs/e55d589b02ad86744925307042967892
#   name: utils
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - conda-forge::python =3.12
#     - conda-forge::wget ==1.25.0
#     - conda-forge::gzip ==1.14
RUN mkdir -p /conda-envs/e55d589b02ad86744925307042967892
COPY workflow/envs/utils.yaml /conda-envs/e55d589b02ad86744925307042967892/environment.yaml

RUN conda env create --prefix /conda-envs/0671a1d531fae9081e0285c17d222623 --file /conda-envs/0671a1d531fae9081e0285c17d222623/environment.yaml && \
    conda env create --prefix /conda-envs/8a4d4cd92016ec1f0ee17346f4344df1 --file /conda-envs/8a4d4cd92016ec1f0ee17346f4344df1/environment.yaml && \
    conda env create --prefix /conda-envs/14d79ffb2b16258d824ef0b8e4919df0 --file /conda-envs/14d79ffb2b16258d824ef0b8e4919df0/environment.yaml && \
    conda env create --prefix /conda-envs/34f855d666837ffa532457bd2aa5fc0b --file /conda-envs/34f855d666837ffa532457bd2aa5fc0b/environment.yaml && \
    conda env create --prefix /conda-envs/c92ecd4a61b641ee86e20e2718123db8 --file /conda-envs/c92ecd4a61b641ee86e20e2718123db8/environment.yaml && \
    conda env create --prefix /conda-envs/e4125f0761c4bcb2ef9af4047590c1b3 --file /conda-envs/e4125f0761c4bcb2ef9af4047590c1b3/environment.yaml && \
    conda env create --prefix /conda-envs/6579b1863dd84e43e8c35cd1e4480da9 --file /conda-envs/6579b1863dd84e43e8c35cd1e4480da9/environment.yaml && \
    conda env create --prefix /conda-envs/4c62834d73d2a37192f2059b65519fe8 --file /conda-envs/4c62834d73d2a37192f2059b65519fe8/environment.yaml && \
    conda env create --prefix /conda-envs/e55d589b02ad86744925307042967892 --file /conda-envs/e55d589b02ad86744925307042967892/environment.yaml && \
    conda clean --all -y
