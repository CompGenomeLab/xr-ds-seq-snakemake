#!/bin/env python

# The workflow itself lives in workflow/Snakefile, which is the standard
# Snakemake layout and the entry point to use when importing this pipeline from
# another workflow:
#
#   module xr_ds:
#       snakefile: "path/to/xr-ds-seq-snakemake/workflow/Snakefile"
#       config: config["xr_ds"]
#       prefix: "xr_ds"
#
#   use rule * from xr_ds exclude all as xr_ds_*
#
# This file only keeps `snakemake` working when it is called from the
# repository root.

# The `include:` directive restores the previous default target after reading
# the included file, which would leave this workflow without one. Calling
# workflow.include() directly is the same operation with that restore disabled,
# so `rule all` from workflow/Snakefile stays the default target.
workflow.include("workflow/Snakefile", overwrite_default_target=True)
