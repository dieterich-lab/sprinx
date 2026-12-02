"""__init__.py - Sprinzl-coordinate annotation for tRNAs

input:   tRNA sequences in FASTA, cytosolic or mitochondrial
output:  a per-position Sprinzl table, written by the CLI
usage:   import sprinx    (console script: sprinx)
env:     pixi or conda environment, which provides cmalign, cmstat and cmfetch
notes:   common.py parses structure and assigns labels; mito.py handles CM
         tiering, arm-loss diagnosis and armless rerouting; cyto.py picks a
         per-isotype CM; cli.py is the entry point. scripts/plot_sprinx.py
         renders cloverleaf plots and is outside the package
"""

__version__ = "0.6.0"
