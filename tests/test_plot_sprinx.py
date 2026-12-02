"""test_plot_sprinx.py - unit tests of the helpers in scripts/plot_sprinx.py

input:   small literals passed to the functions
output:  pytest results
usage:   pixi run -e viz test tests/test_plot_sprinx.py
env:     matplotlib (the tests skip without it); r2r is not called
"""
import importlib.util
from pathlib import Path

import pytest

pytest.importorskip("matplotlib")

SCRIPT = Path(__file__).resolve().parent.parent / "scripts" / "plot_sprinx.py"
spec = importlib.util.spec_from_file_location("plot_sprinx", SCRIPT)
plot = importlib.util.module_from_spec(spec)
spec.loader.exec_module(plot)


def test_fold_intron_pairs_32_with_intron_minus_3():
    """Anticodon arm of S. pombe Met-CAT-1-2 (data/cyto/euk_introns.fa)."""
    labs = [str(i) for i in range(27, 38)] + [f"37i{c}" for c in "ABCDEFG"] + \
        [str(i) for i in range(38, 44)]
    rec = {"seq": "UCCCUCUCAUAUAAUGACAGGGGA", "ss": "(((((..............)))))",
           "lab": labs, "reg": ["intron" if "i" in lab else "" for lab in labs]}
    assert (5, 15) in plot.pairs(plot.fold_intron(rec)["ss"])
    assert plot.fold_intron({**rec, "reg": [""] * 24})["ss"] == rec["ss"]


def test_pairs_nested_stems():
    assert plot.pairs("((..))") == [(1, 4), (0, 5)]


def test_pairs_ignores_an_unmatched_closing_bracket():
    assert plot.pairs(")(") == []


def test_crowding_is_positive_for_a_base_over_a_backbone_line():
    apart = [(0, 0), (2, 0), (4, 0), (2, 2)]
    over = [(0, 0), (2, 0), (4, 0), (1, 0.2)]
    assert plot.crowding(apart, "....") == 0
    assert plot.crowding(over, "....") > 0


def test_crowding_counts_a_base_over_a_pair_line():
    # the line from base 0 to base 3 passes through base 1
    xy = [(0, 0), (5, 0.2), (5, 8), (10, 0)]
    assert plot.crowding(xy, "(..)") - plot.crowding(xy, "....") == 1


def test_crowding_is_zero_for_a_straight_chain():
    assert plot.crowding([(i, 0) for i in range(6)], "." * 6) == 0


def test_place_free_ends_lays_a_3_prime_end_on_a_ray_away_from_the_rest():
    xy = [(0, 0), (1, 0), (2, 0), (3, 0), (1, 1), (0, 1), (-1, 1), (-2, 1)]
    out = plot.place_free_ends(xy, "(..)....")
    assert out[:4] == xy[:4]
    # the paired span is centred on (1.5, 0): the ray runs along +x
    for k, (x, y) in enumerate(out[4:], start=4):
        assert x == pytest.approx(k) and y == pytest.approx(0)
    assert plot.place_free_ends(xy[:7], "(..)...") == xy[:7]


def test_place_free_ends_lays_a_5_prime_end_on_a_ray_away_from_the_rest():
    xy = [(-2, 1), (-1, 1), (0, 1), (1, 1), (0, 0), (1, 0), (2, 0), (3, 0)]
    out = plot.place_free_ends(xy, "....(..)")
    assert out[4:] == xy[4:]
    for k, (x, y) in enumerate(out[:4]):
        assert x == pytest.approx(k - 4) and y == pytest.approx(0)


def test_relax_moves_an_unpaired_base_off_a_line_and_keeps_paired_bases():
    xy = [(0, 0), (1, 0), (2, 0), (3, 0), (0.5, 0.1)]
    relaxed = plot.relax(xy, ".....")
    assert plot.crowding(relaxed, ".....") < plot.crowding(xy, ".....")
    paired = plot.relax(xy, "(...)")
    assert paired[0] == xy[0] and paired[4] == xy[4]


def test_parse_marks_symbol_and_record_filter():
    marks = plot.parse_marks(["34", "tRNA-Phe@37=X"])
    assert marks[0][:3] == ("", "34", None)
    assert marks[1][:3] == ("tRNA-Phe", "37", "X")


def test_parse_marks_colour_after_the_symbol():
    marks = plot.parse_marks(["34:tab:red", "Phe@37=X:#D55E00"])
    assert marks[0] == ("", "34", None, "tab:red")
    assert marks[1] == ("Phe", "37", "X", "#D55E00")


def test_parse_marks_keeps_a_colon_in_the_record_filter():
    assert plot.parse_marks(["NC_1.1:5-9@37"])[0][:3] == ("NC_1.1:5-9", "37", None)


def test_parse_marks_unknown_colour_exits_with_a_message():
    with pytest.raises(SystemExit, match="not a matplotlib colour"):
        plot.parse_marks(["34:notacolour"])


def test_model_name_rule_and_override():
    unknown = set()
    assert plot.model_name("Metazoa_F.cm", {}, unknown) == (
        "Metazoan mitochondrial Phe model")
    assert plot.model_name("Metazoa_F.cm", {"Metazoa_F": "mine"}, unknown) == "mine"
    assert not unknown


def test_model_name_unknown_is_returned_as_written_and_recorded():
    unknown = set()
    assert plot.model_name("odd.cm", {}, unknown) == "odd"
    assert unknown == {"odd.cm"}


def test_heading_marks_a_mitochondrial_record():
    name, _ = plot.heading("x|Phe|GAA|Homo_sapiens", "Metazoa_F.cm")
    assert name == "Phe-GAA (mito)"


def test_heading_keeps_the_gene_numbers_of_a_gtrnadb_header():
    header = ("Homo_sapiens_tRNA-Cys-GCA-22-1 (tRNAscan-SE ID: chr7.trna11) "
              "Cys (GCA) 70 bp mature sequence Sc: 64.9")
    assert plot.heading(header, "euk-Cys") == (
        "Cys-GCA-22-1", "Homo sapiens")


def test_heading_keeps_the_gene_numbers_in_a_pipe_form_header():
    header = "mt-tRNA-Cys-GCA-1-1|Cys|GCA|Schizosaccharomyces_pombe"
    assert plot.heading(header, "Metazoa_C.cm")[0] == "Cys-GCA-1-1 (mito)"


def test_load_keeps_numeric_labels_as_text_in_sequence_order(tmp_path):
    """twelve bases, all labels numeric, listed out of order"""
    columns = sorted(plot.COLUMNS)
    lines = ["\t".join(columns)]
    for index in (10, 11, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9):
        row = dict.fromkeys(columns, "")
        row.update(seq_id="r", seq_index=str(index), nucleotide="A",
                   sprinzl_position=str(index + 1), structure=".")
        lines.append("\t".join(row[c] for c in columns))
    tsv = tmp_path / "labels.tsv"
    tsv.write_text("\n".join(lines) + "\n")
    args = type("Args", (), {"tsv": tsv, "model_names": None,
                             "plot_rnafold_patch": False})()
    recs, _ = plot.load(args)
    assert recs[0]["lab"] == [str(n) for n in range(1, 13)]


def test_layout_without_an_acceptor_stem_returns_none():
    assert plot.layout("GGG", "...", ["loop"] * 3, ".") is None
