# Sprinx

Sprinzl coordinates for tRNA sequences

[![Build](https://github.com/dieterich-lab/sprinx/actions/workflows/ci.yaml/badge.svg)](https://github.com/dieterich-lab/sprinx/actions/workflows/ci.yaml)
[![Cite](https://img.shields.io/badge/cite-this%20repository-blue)](CITATION.cff)

If you use Sprinx, please cite it with the metadata in [CITATION.cff](CITATION.cff).

Sprinzl numbering is the standard positional scheme for tRNA structure across
species: the same number is given to the same position in every tRNA,
whatever its length. Sprinx labels each nucleotide of a tRNA with its Sprinzl
position in three steps:

1. Each sequence is aligned to a covariance model (CM) with Infernal `cmalign`.
2. For mitochondrial tRNAs, a missing D-arm, T-arm or both are told apart from
   an arm that `cmalign` misthreaded. A sequence with a missing arm is
   rerouted, that is, realigned to a matching armless CM.
3. A Sprinzl label is assigned to every nucleotide and written to a TSV.

Sprinx can be run on its own or as a step of
[QutRNA2](https://github.com/dieterich-lab/QutRNA2). The repo contains two additional scripts:
one to draw the results as 2D structures and another to convert it to QutRNA2's format.

Intron-containing tRNAs are untested, and Sprinx is likely to fail on them.
All known limitations are listed in
[doc/method.md](doc/method.md#limitations).

## Contents

- [Quick start](#quick-start)
- [Requirements](#requirements)
- [Input](#input)
- [Models](#models)
- [Outputs](#outputs)
- [Plots and QutRNA2 format](#plots-and-qutrna2-format)
- [Sources](#sources)
- [Further reading](#further-reading)

## Quick start

Annotation writes a TSV of Sprinzl labels. Plotting draws that TSV as
cloverleaves. Annotation is tested on Linux x86-64. Plotting is supported on
Linux x86-64 only ([Requirements](#requirements)).

The commands below use `data/mito/readme_example.fa`. The file holds five
mitochondrial tRNAs: one for each arm-loss case and one that RNAfold
patches.

### Annotate

With [pixi](https://pixi.sh):

```bash
git clone https://github.com/dieterich-lab/sprinx
cd sprinx
pixi install
pixi run sprinx --scheme mito --fasta data/mito/readme_example.fa --out sprinzl_mapping.tsv
```

With conda, after the same `git clone` and `cd`:

```bash
conda env create -f environment.yml
conda activate sprinx
sprinx --scheme mito --fasta data/mito/readme_example.fa --out sprinzl_mapping.tsv
```

Either route installs Python, Infernal and Sprinx together.

### Plot

Pixi installs R2R and matplotlib into a second environment on the first
`pixi run plot`:

```bash
pixi run plot sprinzl_mapping.tsv cloverleaves.png --ncols 3
```

With conda, R2R and matplotlib are installed once:

```bash
conda install -c bioconda r2r matplotlib
python scripts/plot_sprinx.py sprinzl_mapping.tsv cloverleaves.png --ncols 3
```

### Install with pip

`cmalign` must already be on `PATH`. QutRNA2 installs a pinned commit this
way:

```bash
pip install git+https://github.com/dieterich-lab/sprinx.git@<commit>
```

The Annotate and Plot commands write this figure:

![Cloverleaves of five mitochondrial tRNAs with Sprinzl labels](doc/img/example_cloverleaves.png)

## Requirements

- [pixi](https://pixi.sh) or conda. The environment provides Python 3.10 or
  newer, Infernal 1.1.5 (`cmalign`), ViennaRNA and forgi. It is tested on
  Linux x86-64. The pixi lock also solves for Intel and Apple silicon macOS.
- [R2R](https://bioconda.github.io/recipes/r2r/README.html) and matplotlib,
  for `scripts/plot_sprinx.py` only. R2R is a bioconda package. Bioconda has
  no build for Apple silicon, and the Intel macOS build does not solve in
  pixi. The pixi `viz` environment is therefore Linux x86-64 only.

## Input

A FASTA of tRNA sequences, and a `--scheme`:

| scheme | tRNAs | steps |
|---|---|---|
| `mito` | mitochondrial | alignment, arm-loss diagnosis, labels |
| `euk`, `arch`, `bact` | cytosolic, of that domain | alignment, labels |

The amino acid and the anticodon are read from each header, in one of three
forms. The GtRNAdb-style form is recommended.

| form | example |
|---|---|
| GtRNAdb-style `tRNA-{AA}-{anticodon}`, anywhere in the header | `tRNA-Ala-TGC-1-1`, `mt-tRNA-Ala-TGC-1-1` |
| `id\|aa\|anticodon\|taxon` | `seq1\|Leu1\|UAA\|Mus_musculus` |
| an `anticodon=` tag | `seq1 anticodon=UAA` |

- The anticodon drives the choice between CMs and the arm-loss call. A header
  without one is still labelled, with a warning, and its anticodon arm is then
  placed less reliably.
- The amino acid selects the CM family alone: the per-amino-acid canonical and
  armless CMs for `mito`, the isotype CM for `euk`, `arch` and `bact`. In those
  three schemes, a sequence with an unmatched amino acid is skipped with a
  warning.
- In `mito`, a bare `Leu` or `Ser`, as every GtRNAdb-style name carries, matches
  both isoacceptor CMs (`Leu1` and `Leu2`, `Ser1` and `Ser2`). The one in which
  the anticodon is anchored is kept. The cytosolic databases hold one CM per
  isotype, and `Leu` or `Ser` maps to it directly.
- With `--cca-tail`, every sequence is read as ending in a CCA tail, and its
  last four bases are labelled 73 to 76. If any sequence does not end in CCA,
  the run stops with an error.

Every option and its default are listed by `sprinx --help`.

## Models

Sprinx bundles the default CMs used for each scheme mentioned here:

| scheme | default | override |
|---|---|---|
| `mito` | two canonical tiers, a bacterial CM and then per-amino-acid metazoan CMs, plus the armless library for rerouting | `--canonical-cm`, `--armless-cm-dir` |
| `euk`, `arch`, `bact` | the tRNAscan-SE per-isotype database of that domain | `--cyto-cm-db` |

- Each CM or directory given to `--canonical-cm` is one tier. Every tier is
  aligned, and the tier that anchors the anticodon with the most base pairs
  over all stems is kept. A tie goes to the tier that matched the anticodon
  triplet in a single loop, then to the earlier tier. Tier order also sets the
  fallback for an unanchored anticodon. The bacterial CM comes first, since
  mitochondria descend from bacteria.
- Tiers are compared by base pairing, and alignment scores are left out.
  [doc/method.md](doc/method.md#why-not-just-pick-the-best-scoring-model)
  gives the reason.
- The `mito` defaults cover metazoan mitochondrial tRNAs. For a different
  clade, its own CMs are supplied with `--canonical-cm` and `--armless-cm-dir`.
- The `euk`, `arch` and `bact` databases hold one CM per isotype and are
  general to each domain. `--cyto-cm-db` is needed only for a different
  database.
- For plant plastid or mitochondrial tRNAs, a eukaryotic CM can be placed
  between the two default tiers:
  ```bash
  sprinx \
      --scheme mito \
      --fasta plant_trnas.fa \
      --canonical-cm src/sprinx/data/mito_cm/canonical/TRNAinf-bact.cm data/mito/TRNAinf-euk.cm src/sprinx/data/mito_cm/canonical/mitofinder_models \
      --out sprinzl_mapping.tsv
  ```

## Outputs

One TSV row is written per nucleotide:

| column | content |
|---|---|
| `seq_id` | FASTA header |
| `seq_index` | position in the input sequence, from 0 |
| `nucleotide` | base at that position |
| `sprinzl_position` | Sprinzl label, e.g. `34`, `17A`, `60B` |
| `region` | structural region, e.g. `D_loop`, `T_stem_5`, `discriminator_CCA` |
| `cm_used` | the CM name used for the final alignment |
| `rerouted` | whether the sequence was rerouted to an armless CM |
| `arm_loss_call` | the arm-loss call, below; blank for `euk`, `arch` and `bact` |
| `structure` | dot-bracket symbol in the final structure |
| `cm_only_structure` | the symbol before an RNAfold patch; blank for unpatched sequences |
| `rnafold_only_structure` | the symbol with the whole sequence folded by RNAfold; blank for unpatched sequences |

### Arm-loss calls

One arm-loss call is made per `mito` sequence, on its alignment to the chosen
canonical tier. The call describes that alignment. The outcome is recorded in
`rerouted` and `cm_only_structure`.

The calls count stem-loops, the hairpins of the CM's consensus structure,
from 0 in 5' to 3' order, with the acceptor stem excluded. The D-arm is
stem-loop 0, the anticodon arm 1, and the T-arm the last. `slots=[...]` lists
stem-loop indices. A stem-loop fails the stem check when too few of its
columns pair ([doc/method.md](doc/method.md#--scheme-mito), step 3).

| call | alignment | outcome |
|---|---|---|
| `CANONICAL_NO_ARM_LOSS` | anticodon in stem-loop 1; every stem-loop passes | labelled as aligned |
| `T_OR_VAR_ARM_MISSING_slots=[i,..]` | anticodon in stem-loop 1; the listed stem-loops after it fail | with the last stem-loop listed: the T-arm is patched if RNAfold folds it, else rerouted. With middle stem-loops alone: a variable arm, labelled as aligned |
| `UPSTREAM_ARM_MISSING_slot=n` | anticodon in stem-loop 1; stem-loop `n`, the D-arm, fails | the D-arm is patched if RNAfold folds it, else rerouted |
| `UPSTREAM_ARM_MISSING_offset=n` | anticodon `n` stem-loops earlier than expected, in the D-arm's place | rerouted at once; the RNAfold check is skipped |
| `BOTH_ARMS_MISSING_slots=[d,t]` | anticodon in stem-loop 1; the D-arm and the T-arm both fail | rerouted to `armless_trn{AA}_wo_d_and_t.cm` |
| `UNANCHORED_fallback_structurally_absent=[i,..]` | anticodon unanchored: the triplet matched zero or several loops (e.g. an AT-rich triplet), or the header lacks an anticodon. Every failing stem-loop is listed | with the first and last listed: rerouted as missing both arms. Otherwise labelled as aligned. Less reliable |
| `UNEXPECTED_NEGATIVE_OFFSET=n` | anticodon `n` stem-loops later than expected; absent from the test data | labelled as aligned |

A patch is logged as "CM diagnosed X-arm missing against <cm> (...) but the
span folds as a hairpin (CM threading failure rather than arm loss); patching
via RNAfold". A patch in conflict with the existing structure is skipped and
logged at DEBUG level.

## Plots and QutRNA2 format

`scripts/plot_sprinx.py` draws one cloverleaf per sequence into a single file.
R2R computes the base coordinates. The format follows the extension of the
second argument: `.svg`, `.png` or `.pdf`. The script is outside the package.
A consumer of the TSV, such as QutRNA2, does not need R2R.

- The structures are those of Sprinx, including rerouting and RNAfold
  patches.
- Each arm is drawn at a fixed angle. R2R's default junction layout replaces
  it for a record whose fixed layout overlaps bases or fails.
- `--mark [RECORD@]POS[=SYMBOL][:COLOUR]` outlines a Sprinzl position.
  `SYMBOL` replaces the letter and can be any character, such as a Greek
  letter. `COLOUR` is a matplotlib colour, as a name or a hex code. A mark
  without a colour takes the next colour of a built-in palette. A `RECORD@`
  prefix restricts the mark to headers that contain `RECORD`. The flag can be
  repeated. In `--mark 34:tab:red --mark Phe@37=X:#D55E00`, position 34 is
  outlined in red in every record. Position 37 is outlined in orange and drawn
  as `X` in records whose header contains `Phe`.
- `--ncols N` sets the number of panels per row. The default is 4.
- `--plot-rnafold-patch` draws the RNAfold-patched sequences only. Each is
  drawn three times: with the final structure, with the structure from the
  covariance model alone (`cm_only_structure`), and with the structure from
  RNAfold on the whole sequence (`rnafold_only_structure`).
- `--model-names names.tsv` supplies display names for covariance models
  without a rule in the script. The file has two tab-separated columns,
  `model` and `name`.

The patch comparison below is made from the TSV of the Quick start:

```bash
pixi run plot sprinzl_mapping.tsv rnafold_patch.png --plot-rnafold-patch --ncols 3
```

![One RNAfold-patched tRNA drawn three ways](doc/img/example_rnafold_patch.png)

`scripts/convert_output_to_qutrna2-seq_to_sprinzl.py` writes QutRNA2's
`seq_to_sprinzl.tsv`, with the columns `sprinzl`, `seq_pos` and `id`:

- Each tRNA starts with a row `-1`, `-`, then has one row per label found in
  any tRNA of the input, in Sprinzl order.
- `seq_pos` is the 1-based sequence position, or `-` for a label absent from
  that tRNA.
- Labels are the `sprinzl_position` values of the Sprinx output.
- `id` is the FASTA header, unchanged.

```bash
python scripts/convert_output_to_qutrna2-seq_to_sprinzl.py sprinzl_mapping.tsv
```

The output is written to `sprinzl_mapping.seq_to_sprinzl.tsv`.

## Sources

Every bundled CM was taken from a published source. The `cm_used` column of
the output names the CM of each sequence:

| `cm_used` | source |
|---|---|
| `TRNAinf-bact.cm`, `TRNAinf-euk.cm`, and `euk-Ala`, `arch-Gly`, `bact-fMet` and the other `{domain}-{isotype}` models of the per-isotype databases | tRNAscan-SE 2.0. Chan et al. Nucleic Acids Res. 2021;49(16):9077-9096. [doi:10.1093/nar/gkab688](https://doi.org/10.1093/nar/gkab688) |
| `Metazoa_*.cm` | MiTFi, as distributed with MitoFinder. Juhling et al. Nucleic Acids Res. 2012;40(7):2833-2845. [doi:10.1093/nar/gkr1131](https://doi.org/10.1093/nar/gkr1131) |
| `armless_trn*_wo_{d,t,d_and_t}.cm` | Ozerova et al. Genome Biol Evol. 2024;16(11):evae232. [doi:10.1093/gbe/evae232](https://doi.org/10.1093/gbe/evae232) |

The test sequences in `data/mito/canonical.fa`, `D_armless.fa` and
`T_armless.fa`, and the `mtdbD` identifiers in
`data/mito/curation_metadata.tsv`, were taken from tRNAdb: Schmidt et al.
Nucleic Acids Res. 2026. [doi:10.1093/nar/gkag1130](https://doi.org/10.1093/nar/gkag1130)

Sprinx runs the following software:

| software | used for | source |
|---|---|---|
| Infernal 1.1 | `cmalign` alignment to the CMs | Nawrocki and Eddy. Bioinformatics. 2013;29(22):2933-2935. [doi:10.1093/bioinformatics/btt509](https://doi.org/10.1093/bioinformatics/btt509) |
| ViennaRNA Package 2.0 | structure conversion, free energies and MFE folds | Lorenz et al. Algorithms Mol Biol. 2011;6:26. [doi:10.1186/1748-7188-6-26](https://doi.org/10.1186/1748-7188-6-26)<br>Hofacker et al. Monatsh Chem. 1994;125(2):167-188. [doi:10.1007/BF00818163](https://doi.org/10.1007/BF00818163) |
| forgi | stems and loops of a structure | Thiel et al. F1000Research. 2019;8:287. [doi:10.12688/f1000research.18458.2](https://doi.org/10.12688/f1000research.18458.2) |
| R2R | base coordinates in `scripts/plot_sprinx.py` | Weinberg and Breaker. BMC Bioinformatics. 2011;12:3. [doi:10.1186/1471-2105-12-3](https://doi.org/10.1186/1471-2105-12-3) |

ViennaRNA is developed by its authors at the Institute for Theoretical
Chemistry of the University of Vienna.

## Further reading

- [doc/method.md](doc/method.md): each step of both schemes, the labelling
  conventions for short and long loops, the stem corrections, and the
  limitations.
- [doc/development.md](doc/development.md): the repository layout and the
  tests.

## License

Apache-2.0. See [LICENSE](LICENSE).
