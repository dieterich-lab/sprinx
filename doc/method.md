# How Sprinx assigns Sprinzl positions

Each step is linked to the function that implements it. Thresholds are
commented at their own definitions.

Terms used below:

- **CM**: a covariance model, the profile HMM with secondary structure
  that `cmalign` uses to align a sequence.
- **tier**: one CM, or one directory of per-amino-acid CMs, given to
  `--canonical-cm`.
- **stem-loop**: a hairpin of the CM's consensus structure, counted from 0 in
  5' to 3' order, with the acceptor stem excluded. The D-arm is stem-loop 0,
  the anticodon arm 1, and the T-arm the last.
- **anchored**: the anticodon from the header is placed in one stem-loop.
- **misthreaded**: an arm present in the sequence that `cmalign` aligned
  outside its own columns.
- **rerouted**: realigned to a matching armless CM.

## `--scheme mito`

1. Each sequence is aligned with `cmalign` against every canonical tier
   (`--notrunc --nonbanded -g`; default tiers: a bacterial whole-family CM,
   then per-AA metazoan CMs). Among the tiers that anchor the anticodon, the
   tier that has the most base-paired columns over all stems is kept. A tie
   goes to the tier that anchored by a single triplet match, then to the
   earlier tier. Without an anchoring tier, the first successful alignment is
   kept.
   [`select_cm_and_align`](../src/sprinx/mito.py#L486)
2. The anticodon triplet is searched in the loop of each stem-loop. A single
   match anchors it. Among several matches, the expected stem-loop 1 is taken
   when the CM has at least 3 stem-loops. The D-arm precedes the anticodon
   arm, and the variable arm and T-arm follow it. An anticodon anchored in
   stem-loop 0, where 1 is expected, marks the D-arm as missing.
   [`classify_arm_loss`](../src/sprinx/mito.py#L182)
3. Otherwise, each stem-loop gets the stem check. It fails with fewer than 3
   non-gap column pairs ([`MIN_STEM_PAIRS`](../src/sprinx/mito.py#L172)), or
   with fewer than 2 Watson-Crick or wobble pairs among them
   ([`MIN_COMPATIBLE_PAIRS`](../src/sprinx/mito.py#L175)). A failing D-arm,
   T-arm or both are candidates for a missing arm.
   [`absent`](../src/sprinx/mito.py#L215)
4. For a failing D-arm or T-arm, other than a D-arm found missing at step 2,
   the span is tested for enough sequence to close a hairpin: stem length +
   3 nt ([`MIN_HAIRPIN_LOOP`](../src/sprinx/mito.py#L164)). In a shorter span,
   the arm counts as missing. A long enough span is folded alone by RNAfold.
   If it folds, the arm was misthreaded and is patched in place with the
   fold. If it stays unfolded, the arm counts as missing. A sequence missing
   both arms skips this test.
   [`arm_span_has_enough_sequence`](../src/sprinx/mito.py#L323), then
   [`arm_is_threading_failure`](../src/sprinx/mito.py#L362), patched by
   [`patch_threading_failure_arm`](../src/sprinx/mito.py#L372)
5. A sequence with a missing arm is rerouted to the matching armless CM
   (Ozerova et al. 2024), with isoacceptor ties broken by anticodon. For an
   amino acid without an armless CM, the canonical alignment is kept with a
   warning. Any other sequence is labelled on the alignment already in hand.
   [`resolve_armless_cm`](../src/sprinx/mito.py#L444)

Why scores never decide between CMs of different structure is commented
above [`select_cm_and_align`](../src/sprinx/mito.py#L486). The evidence is
given under
[Why not just pick the best-scoring model?](#why-not-just-pick-the-best-scoring-model)

## `--scheme euk` / `arch` / `bact`

1. The aa field of the header is resolved to the matching CM in the combined
   per-isotype database of that domain (e.g. `euk-Ala`, `euk-iMet`,
   `euk-SeC`). `Ile2`, `iMet` and `fMet` are structurally distinct tRNAs that
   share an amino acid. The full field is matched exactly.
2. The sequence is aligned with `cmalign` against that one CM. Each domain's
   database holds one tRNAscan-SE CM per isotype, and a poor alignment is
   final.
3. Sprinzl labels are assigned on that alignment. Cytosolic and nuclear tRNAs
   keep their arms, unlike many mt-tRNAs, and the arm-loss step is skipped.

Steps 1 and 2 are implemented in
[`select_cyto_cm_and_align`](../src/sprinx/cyto.py#L87). The CM naming
convention is described in the module docstring of
[cyto.py](../src/sprinx/cyto.py).

## Labelling conventions

The CM can reserve more or fewer positions for a loop than the loop has
bases. The rules below are the same for every clade.

### Loops shorter than their Sprinzl positions

Bases that typically form tertiary interactions keep their positions. The
other positions stay empty, in this order:

- D-loop: 17, 20 and 16 first, then 19 and 18. The order follows the curated
  human mt-tRNAs of Suzuki et al. 2020 and keeps the conserved G18-G19 of
  Biela et al. 2023 longest.
- T-loop: 53A and 60A first, then 60, 54, 59 and 55. The core 56 to 58 is
  kept. 53A before 60A follows the human MT-TS2 reference. The rest is
  convention.
- Variable loop: 47 first. Positions 44, 45, 46 and 48 are kept: G26-A44,
  G10-C25-G45, C13-G22-G46 and the Levitt pair G15-C48 (Biela et al. 2023).
  Each interaction is mediated by a modified base. A loop that needs a second
  position emptied is labelled as the CM aligned it.

### Loops longer than their Sprinzl positions

Extra bases take the standard insertion positions: 20A, 20B and then 17A in
the D-loop, 53A and 60A in the T-loop. When these run out, Sprinx appends the
next uppercase letter to the last position used, as in 20C and 60B. Letters at
one position run A, B, C in order. 53A and 60A are numbered as T-loop
insertions, after Suzuki et al. 2020 and QutRNA2's
reference table. Kuhle et al. 2023 number the same bases as a sixth T-stem
pair.

### Introns

Sprinx checks the bases between consensus 37 and 38 of the CM's anticodon
loop:

- Five or more bases, and the anticodon found in the rest of the loop: the
  bases are an intron. The anticodon is located in the rest of the loop, and
  the intron bases are labelled 37iA, 37iB and onward, 5' to 3', with
  `intron` in the `region` column of the output TSV.
- Fewer than five bases, or the anticodon not in the rest of the loop: the bases
  are labelled as insertions, 37A onward or on the position the CM places
  them after.

Test records are in [data/cyto/introns.tsv](../data/cyto/introns.tsv).

The intron is unpaired in `structure`. `scripts/plot_sprinx.py --fold-intron`
(experimental) draws the anticodon arm folded by RNAfold with the stem and the
A-I pair, 32 with intron -3 ([doi:10.1016/j.jbc.2023.105138](https://doi.org/10.1016/j.jbc.2023.105138)), held.

### D-loop numbering

The D-loop is numbered from the conserved G18-G19: a GG that starts at the
4th, 5th or 6th loop base and has at most four bases after it. Without such a
GG, numbering starts at 14.

## Stem register (`--wc`)

A helix can be placed by the CM one position off its best pairing. Before
labelling, each internal stem is tested against the neighbouring unpaired
bases. The whole stem is moved on a strict gain in Watson-Crick or wobble
pairs. A short stem is the common case: a 2 bp D-stem moved onto adjacent
bases can become a 3 bp stem, which then needs no RNAfold patch.

With `--wc 1` (default), the adjacent register is tested; with `2`, one
position further as well; with `0`, the test is skipped. The anticodon stem
stays fixed, since the numbering is anchored to it. D- and T-stem labels
depend on this setting.

## Stem bulges (`--close-unstable-bulges`)

A gap inside one strand is left open by a stem move, since both strands move
together. Where a stem is threaded by the CM with a base skipped on one
strand, it is re-paired without the gap when three conditions hold:

1. fewer loop columns are filled by the sequence than are marked as match
   states in `ss_cons`;
2. the threaded structure has free energy >= 0 kcal/mol;
3. the same pairs without the gap have free energy < 0.

Energies are computed with `RNA.energy_of_struct` over the arm span. Loop
width is read per stem-loop from the chosen CM.

On by default. Over the bundled data it is applied to one arm, the human
mt-tRNA-Ala T-stem, and every cytosolic label stays the same.

## Limitations

- Potential introns outside 37-38 get insertion labels: letters on the
  position before them in the CM alignment, as 33A onward for the
  anticodon-stem intron of P. aerophilum Val-GAC-1-1
  ([Introns](#introns)). Group I and II introns are not supported.
- `mito` is tested on metazoan and S. pombe mitochondrial tRNAs. The default
  CM order, bacterial and then metazoan per amino acid, is a heuristic. Other
  clades need their own CMs (`--canonical-cm`, `--armless-cm-dir`).
- `euk`, `arch` and `bact` have no curated set of Sprinzl labels. Their labels
  are checked against bases conserved across GtRNAdb sequences, which are
  full length and well conserved in cytosolic tRNAs. T-loop shortening is
  tested on `mito` only ([test coverage](development.md#test-coverage)).
- The armless CMs (Ozerova et al. 2024) are truncated canonical CMs, not
  retrained on armless sequences. Highly divergent armless mt-tRNAs can be
  misaligned by them.
- A missing arm is told from a misaligned one by folding the arm span with
  RNAfold. The check is validated on spans of 13 to 20 nt. Below about 13 nt,
  competing folds may differ little in energy. A span shorter than stem
  length + 3 nt cannot close a hairpin, since a hairpin loop needs at least
  3 nt.
- With exactly three hairpins, the second is taken as the anticodon arm and
  the third as the T-arm. A variable arm next to a missing T-arm is then read
  as a cloverleaf without a variable arm. A warning is logged.
- Loops are numbered by the [labelling conventions](#labelling-conventions)
  above, the same for every clade.
- A sequence whose arm RNAfold refolded is labelled from the dot-bracket
  structure alone, through `sprinzl_map`. Its T-loop takes positions 54 to 60
  without 53A or 60A, and bulge closing and the `--cca-tail` check are
  skipped.

## Why not just pick the best-scoring model?

This was tested directly. Every canonical and armless CM was pressed with
`cmpress` into one database, each sequence was searched with `cmscan`, and
the best E-value hit was taken. On Ascaris and Habronattus mt-tRNAs,
wrong-isotype CMs outscored the correct one. For Ascaris Asn
(mtdbD00031155), the top two E-value hits are `armless_trnP_wo_t` (Pro) and
`H.seed25-1` (His); the Asn CM ranks below both.

An armless CM has fewer columns than a canonical one. Short mt-tRNA sequences
are scored well by it for reasons unrelated to isotype match. E-value is
corrected for database size alone, and the amount of structure a CM scores is
left out of it. Scores across CMs of different size are therefore
incomparable.

In Sprinx, the canonical tiers are compared by the base pairing of their
alignments, and armless CMs are used only after an arm is found missing:
[`select_cm_and_align`](../src/sprinx/mito.py#L486), with the reasoning
commented above it.
