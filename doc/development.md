# Development

## Layout

```text
src/sprinx/
  common.py         topology parsing and Sprinzl label assignment, both schemes
  mito.py           canonical-CM tiers, arm-loss diagnosis, armless-CM rerouting
  cyto.py           per-isotype CM selection for --scheme euk/arch/bact
  cli.py            argument parsing and per-record dispatch (console script `sprinx`)
  data/             bundled package data
    mito_cm/          canonical and armless CMs for --scheme mito
    cyto_cm/          per-isotype CM databases for --scheme euk/arch/bact
scripts/
  visualize_ss.py                               R2DT 2D structure plots
  convert_output_to_qutrna2-seq_to_sprinzl.py   QutRNA2 seq_to_sprinzl.tsv
  generate_synthetic_cyto_seqs.py               rebuilds data/cyto/{euk,arch,bact}.fa from the bundled CMs
  fetch_gtrnadb_seqs.py                         fetches GtRNAdb sequences into data/cyto/*_gtrnadb.fa
  make_euk_cm_labels.py                         builds tests/data/euk_gtrnadb_cm_labels.tsv from QutRNA2 labels
recipe/
  meta.yaml         conda recipe
conftest.py         pytest setup, loads .env and SPRINX_* variables for the integration tests
env.example         template for .env
data/
  mito/             FASTA fixtures and curation notes for --scheme mito; see data/mito/README.md
  cyto/             test sequences for --scheme euk/arch/bact; see data/cyto/README.md
tests/
  test_sprinx_unit.py          unit tests, run anywhere
  test_sprinx_integration.py   runs cmalign and RNAfold end to end
  test_readme_links.py         checks the links and line anchors of README.md and doc/
  data/
    test_data_bundle.txt       precomputed Stockholm alignments for the unit tests
    conserved_positions.tsv    nucleotides conserved across tRNAs, per Biela et al. 2023
    euk_gtrnadb_cm_labels.tsv  euk labels from QutRNA2's CM path
output/             example run artifacts (TSVs, PNGs), untracked
```

`scripts/visualize_ss.py` is kept outside the installable package, since R2DT
is run in a container.

## Tests

`pytest` is installed with the `test` extra.

```bash
uv run --extra test pytest tests/test_sprinx_unit.py
uv run --extra test pytest tests/test_sprinx_integration.py
uv run --extra test pytest tests/test_readme_links.py
```

The integration tests need `cmalign` on `PATH`. Most of them also read
`SPRINX_CANONICAL_CM` and `SPRINX_ARMLESS_CM_DIR`, set in `.env` (template
`env.example`) or exported in the shell; tests that need an unset variable are
skipped. Both paths must be absolute: `conftest.py` stops the run with a
`ValueError` on a relative one.
