FROM condaforge/miniforge3:26.9.4-2
LABEL io.github.snakemake.containerized="true"
LABEL io.github.snakemake.conda_env_hash="a5e0b719a4d24d78690ff745cb7718896b7952b10d41ce9b6f7c916a7a5a86bd"
# Conda environment:
#   source: workflow/envs/bedGraphToBigWig.yaml
#   prefix: /conda-envs/a1621308750efc560c7a877d4b3a5adc
#   name: bedGraphToBigWig
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::ucsc-bedgraphtobigwig ==482
RUN mkdir -p /conda-envs/a1621308750efc560c7a877d4b3a5adc
COPY workflow/envs/bedGraphToBigWig.yaml /conda-envs/a1621308750efc560c7a877d4b3a5adc/environment.yaml
# Conda environment:
#   source: workflow/envs/cutadapt.yaml
#   prefix: /conda-envs/4da4f8286185a2e37db92212cdac7eae
#   name: cutadapt
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::cutadapt =5.1
RUN mkdir -p /conda-envs/4da4f8286185a2e37db92212cdac7eae
COPY workflow/envs/cutadapt.yaml /conda-envs/4da4f8286185a2e37db92212cdac7eae/environment.yaml
# Conda environment:
#   source: workflow/envs/deeptools.yaml
#   prefix: /conda-envs/041215107b60238821e0cf49085cbed4
#   name: deeptools
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::deeptools ==3.5.6
RUN mkdir -p /conda-envs/041215107b60238821e0cf49085cbed4
COPY workflow/envs/deeptools.yaml /conda-envs/041215107b60238821e0cf49085cbed4/environment.yaml
# Conda environment:
#   source: workflow/envs/fastqc.yaml
#   prefix: /conda-envs/6ca0f7e50f39b9fc2d3dbd5a7387fc52
#   name: fastqc
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::fastqc ==0.12.1
RUN mkdir -p /conda-envs/6ca0f7e50f39b9fc2d3dbd5a7387fc52
COPY workflow/envs/fastqc.yaml /conda-envs/6ca0f7e50f39b9fc2d3dbd5a7387fc52/environment.yaml
# Conda environment:
#   source: workflow/envs/picard.yaml
#   prefix: /conda-envs/dd4f9b413aa4731d5e54c223bcae374f
#   name: picard
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::picard =3.4.0
RUN mkdir -p /conda-envs/dd4f9b413aa4731d5e54c223bcae374f
COPY workflow/envs/picard.yaml /conda-envs/dd4f9b413aa4731d5e54c223bcae374f/environment.yaml
# Conda environment:
#   source: workflow/envs/plot_nuc.yaml
#   prefix: /conda-envs/3eef5bf1cd7723ef6cb7db2e1940bcf1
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
RUN mkdir -p /conda-envs/3eef5bf1cd7723ef6cb7db2e1940bcf1
COPY workflow/envs/plot_nuc.yaml /conda-envs/3eef5bf1cd7723ef6cb7db2e1940bcf1/environment.yaml
# Conda environment:
#   source: workflow/envs/preprocess.yaml
#   prefix: /conda-envs/b551b31a6c65f5b3320cf303e8281c09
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
RUN mkdir -p /conda-envs/b551b31a6c65f5b3320cf303e8281c09
COPY workflow/envs/preprocess.yaml /conda-envs/b551b31a6c65f5b3320cf303e8281c09/environment.yaml
# Conda environment:
#   source: workflow/envs/sra.yaml
#   prefix: /conda-envs/2e37e81d0a8eaae4a89b0a887b7eb894
#   name: sra
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - bioconda::sra-tools ==3.2.1
RUN mkdir -p /conda-envs/2e37e81d0a8eaae4a89b0a887b7eb894
COPY workflow/envs/sra.yaml /conda-envs/2e37e81d0a8eaae4a89b0a887b7eb894/environment.yaml
# Conda environment:
#   source: workflow/envs/utils.yaml
#   prefix: /conda-envs/6a7d6342027eb72183070501ea02f6f0
#   name: utils
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - conda-forge::python =3.12
#     - conda-forge::wget ==1.25.0
#     - conda-forge::gzip ==1.14
RUN mkdir -p /conda-envs/6a7d6342027eb72183070501ea02f6f0
COPY workflow/envs/utils.yaml /conda-envs/6a7d6342027eb72183070501ea02f6f0/environment.yaml

RUN conda env create --prefix /conda-envs/a1621308750efc560c7a877d4b3a5adc --file /conda-envs/a1621308750efc560c7a877d4b3a5adc/environment.yaml && \
    conda env create --prefix /conda-envs/4da4f8286185a2e37db92212cdac7eae --file /conda-envs/4da4f8286185a2e37db92212cdac7eae/environment.yaml && \
    conda env create --prefix /conda-envs/041215107b60238821e0cf49085cbed4 --file /conda-envs/041215107b60238821e0cf49085cbed4/environment.yaml && \
    conda env create --prefix /conda-envs/6ca0f7e50f39b9fc2d3dbd5a7387fc52 --file /conda-envs/6ca0f7e50f39b9fc2d3dbd5a7387fc52/environment.yaml && \
    conda env create --prefix /conda-envs/dd4f9b413aa4731d5e54c223bcae374f --file /conda-envs/dd4f9b413aa4731d5e54c223bcae374f/environment.yaml && \
    conda env create --prefix /conda-envs/3eef5bf1cd7723ef6cb7db2e1940bcf1 --file /conda-envs/3eef5bf1cd7723ef6cb7db2e1940bcf1/environment.yaml && \
    conda env create --prefix /conda-envs/b551b31a6c65f5b3320cf303e8281c09 --file /conda-envs/b551b31a6c65f5b3320cf303e8281c09/environment.yaml && \
    conda env create --prefix /conda-envs/2e37e81d0a8eaae4a89b0a887b7eb894 --file /conda-envs/2e37e81d0a8eaae4a89b0a887b7eb894/environment.yaml && \
    conda env create --prefix /conda-envs/6a7d6342027eb72183070501ea02f6f0 --file /conda-envs/6a7d6342027eb72183070501ea02f6f0/environment.yaml && \
    conda clean --all -y
