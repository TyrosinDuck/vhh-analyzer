"""
Every Sanger read of a run, by protein and clonal family.

The analysis holds one entry per unique protein by default. The Sanger screen
writes, after each name, the reads that gave that protein,
`same_protein_reads=Nb1,Nb7`, and the clonal families tab turns them back
into one row per read with its protein and its family, and a figure drawn
from that table.
"""

from __future__ import annotations

import matplotlib
import pandas as pd
import pytest

import sanger as sg
import vhh_core as vc

matplotlib.use("Agg")

_VHH = ("QVQLQESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKG"
        "RFTISRDNAKNTVYLQMNSLKPEDTAVYYCAA{cdr3}WGQGTQVTVSS")
A = _VHH.format(cdr3="DRGYSSSWYDY")
B = _VHH.format(cdr3="DRGYSSSWYDF")
C = _VHH.format(cdr3="GLPKWTEQNAY")


def _run(reads, proteins):
    """A results table as `process_reads` leaves it, for these reads."""
    df = pd.DataFrame({"read": reads, "vhh_aa": proteins,
                       "usable": [True] * len(reads)})
    df["n_copies"] = df["vhh_aa"].map(df["vhh_aa"].value_counts())
    by = {}
    for read, aa in zip(reads, proteins):
        by.setdefault(aa, []).append(read)
    df["same_protein"] = [",".join(by[aa]) for aa in proteins]
    return df


# --------------------------------------------------------------------------- #
# Writing and reading the names
# --------------------------------------------------------------------------- #

def test_the_header_names_every_read_of_the_protein_even_unsent_ones():
    df = _run(["Nb1", "Nb2", "Nb3", "Nb4"], [A, B, A, A])
    sent = df[df["read"].isin(["Nb1", "Nb2"])]
    text = sg.reads_to_fasta(sent, only_usable=False, counts=True)
    assert [h for h in text.splitlines() if h.startswith(">")] == [
        ">Nb1 same_protein_reads=Nb1,Nb3,Nb4", ">Nb2 same_protein_reads=Nb2"]
    descriptions = vc.fasta_descriptions(text)
    assert sg.read_names(descriptions) == {"Nb1": ["Nb1", "Nb3", "Nb4"],
                                           "Nb2": ["Nb2"]}
    # the count is the number of names: one record, not two
    assert sg.identical_reads(descriptions) == {"Nb1": 3, "Nb2": 1}


def test_a_numeric_read_name_is_a_name_and_not_a_count():
    df = _run(["12", "13"], [A, B])
    text = sg.reads_to_fasta(df, counts=True)
    descriptions = vc.fasta_descriptions(text)
    assert sg.identical_reads(descriptions) == {"12": 1, "13": 1}
    assert sg.read_names(descriptions)["12"] == ["12"]


def test_a_name_that_cannot_be_listed_falls_back_to_the_bare_count():
    df = _run(["a,b", "c"], [A, A])
    header = sg.reads_to_fasta(df, counts=True).splitlines()[0]
    assert header == ">a,b identical_reads=2"


def test_the_bare_count_is_still_read():
    """Headers written before the names were, and session files holding them."""
    assert sg.identical_reads({"Nb1": "identical_reads=4"}) == {"Nb1": 4}
    assert sg.read_names({"Nb1": "identical_reads=4"}) == {}


def test_the_names_win_over_a_bare_count_on_the_same_header():
    found = sg.identical_reads({"Nb1": "identical_reads=9 "
                                       "same_protein_reads=Nb1,Nb2"})
    assert found == {"Nb1": 2}


@pytest.mark.parametrize("desc, expected", [
    ("same_protein_reads=Nb1,Nb2", ["Nb1", "Nb2"]),
    ("plate 2 same_protein_reads=Nb1", ["Nb1"]),
    ("same_protein_reads=Nb1,Nb1,Nb2", ["Nb1", "Nb2"]),
    ("same_protein_reads=Nb1,,Nb2", None),
    ("same_protein_reads=", None),
    ("same_protein_reads=Nb1,", None),
    ("my_same_protein_reads=Nb1", None),
])
def test_only_the_exact_tag_is_read(desc, expected):
    assert sg.read_names({"x": desc}).get("x") == expected


def test_process_reads_lists_the_reads_of_each_protein():
    df = _run(["Nb1", "Nb2", "Nb3"], [A, B, A])
    assert list(df["same_protein"]) == ["Nb1,Nb3", "Nb2", "Nb1,Nb3"]


# --------------------------------------------------------------------------- #
# The table
# --------------------------------------------------------------------------- #

def _assignment(names, families, loops):
    return pd.DataFrame({"name": names, "family": families, "cdr3": loops})


def test_one_row_per_read_with_its_protein_and_family():
    names = {"Nb1": ["Nb1", "Nb3", "Nb4"], "Nb2": ["Nb2"], "Nb5": ["Nb5"]}
    assignment = _assignment(["Nb1", "Nb2", "Nb5"], ["F01", "F01", "F02"],
                             ["X", "Y", "Z"])
    out = sg.family_reads(names, assignment, ["Nb1", "Nb2", "Nb5"])
    assert list(out.columns) == ["read", "protein", "family", "cdr3",
                                 "reads_of_protein"]
    assert list(out["read"]) == ["Nb1", "Nb3", "Nb4", "Nb2", "Nb5"]
    assert list(out["protein"]) == ["Nb1"] * 3 + ["Nb2", "Nb5"]
    assert list(out["family"]) == ["F01"] * 4 + ["F02"]
    assert list(out["reads_of_protein"]) == [3, 3, 3, 1, 1]


def test_a_duplicate_sent_with_its_original_lists_each_read_once():
    """Ticking a duplicate back on puts the same list on two entries."""
    names = {"Nb3": ["Nb1", "Nb3"], "Nb1": ["Nb1", "Nb3"]}
    assignment = _assignment(["Nb1", "Nb3"], ["F01", "F01"], ["X", "X"])
    out = sg.family_reads(names, assignment, ["Nb3", "Nb1"])
    assert list(out["read"]) == ["Nb1", "Nb3"]
    # the original stands for both, whatever the input order
    assert set(out["protein"]) == {"Nb1"}


def test_a_protein_with_no_cdr3_has_no_family_and_comes_last():
    names = {"Nb1": ["Nb1"], "Nb2": ["Nb2", "Nb3"]}
    assignment = _assignment(["Nb2"], ["F01"], ["X"])
    out = sg.family_reads(names, assignment, ["Nb1", "Nb2"])
    assert list(out["read"]) == ["Nb2", "Nb3", "Nb1"]
    assert out["family"].iloc[-1] == ""


def test_proteins_with_more_reads_come_first_inside_a_family():
    names = {"Nb1": ["Nb1"], "Nb2": ["Nb2", "Nb3", "Nb4"]}
    assignment = _assignment(["Nb1", "Nb2"], ["F01", "F01"], ["X", "Y"])
    out = sg.family_reads(names, assignment, ["Nb1", "Nb2"])
    assert list(out["protein"]) == ["Nb2", "Nb2", "Nb2", "Nb1"]


def test_no_names_no_rows():
    out = sg.family_reads({}, _assignment([], [], []))
    assert len(out) == 0 and "read" in out.columns


def test_the_table_from_the_real_clustering():
    seqs = {"Nb1": A, "Nb2": B, "Nb3": C}
    anns = {n: vc.annotate(s)[0] for n, s in seqs.items()}
    fam = vc.cluster_families(seqs, anns)
    names = {"Nb1": ["Nb1", "Nb4"], "Nb2": ["Nb2"], "Nb3": ["Nb3", "Nb5"]}
    out = sg.family_reads(names, fam["assignment"], list(seqs))
    assert len(out) == 5 and out["read"].is_unique
    family = dict(zip(fam["assignment"]["name"], fam["assignment"]["family"]))
    assert all(out["family"] == out["protein"].map(family))
    # A and B differ by one CDR3 residue, C is another lineage
    assert out.loc[out["read"] == "Nb4", "family"].item() == \
        out.loc[out["read"] == "Nb2", "family"].item()
    assert out.loc[out["read"] == "Nb5", "family"].item() != \
        out.loc[out["read"] == "Nb2", "family"].item()


# --------------------------------------------------------------------------- #
# The figure follows the table
# --------------------------------------------------------------------------- #

def test_the_figure_draws_one_bar_per_protein_as_long_as_its_reads():
    import matplotlib.pyplot as plt
    names = {"Nb1": ["Nb1", "Nb3", "Nb4"], "Nb2": ["Nb2"], "Nb5": ["Nb5"]}
    assignment = _assignment(["Nb1", "Nb2", "Nb5"], ["F01", "F01", "F02"],
                             ["X", "Y", "Z"])
    table = sg.family_reads(names, assignment)
    fig = sg.plot_family_reads(table)
    ax = fig.axes[0]
    bars = ax.containers[0]
    widths = [round(p.get_width()) for p in bars]
    expected = table.groupby("protein", sort=False).size()
    assert widths == expected.tolist()
    assert sum(widths) == len(table)
    # every protein is named on the axis, a protein read once included
    assert [t.get_text() for t in ax.get_yticklabels()] == list(expected.index)
    plt.close(fig)


def test_every_family_is_named_beside_its_rows():
    import matplotlib.pyplot as plt
    names = {"Nb1": ["Nb1", "Nb3"], "Nb2": ["Nb2"], "Nb5": ["Nb5"]}
    assignment = _assignment(["Nb1", "Nb2"], ["F01", "F02"], ["X", "Y"])
    fig = sg.plot_family_reads(sg.family_reads(names, assignment))
    said = [t.get_text() for t in fig.axes[0].texts]
    assert "F01\n2 reads" in said and "F02\n1 read" in said
    assert "not grouped\n1 read" in said
    plt.close(fig)


def test_no_reads_no_figure():
    assert sg.plot_family_reads(pd.DataFrame()) is None


def test_the_family_bands_tile_the_plot_so_white_and_shaded_match():
    """A shaded band covered its rows only, so a white family also took the
    gaps on either side and looked about twice as tall as a shaded one."""
    import matplotlib.pyplot as plt
    names = {f"Nb{i}": [f"Nb{i}"] for i in range(1, 5)}
    assignment = _assignment(list(names), ["F01", "F02", "F03", "F04"],
                             list("WXYZ"))
    fig = sg.plot_family_reads(sg.family_reads(names, assignment))
    ax = fig.axes[0]
    bands = sorted((min(p.get_y(), p.get_y() + p.get_height()),
                    abs(p.get_height())) for p in ax.patches
                   if p not in ax.containers[0])
    assert len(bands) == 2                     # F01 and F03 shaded
    height = bands[0][1]
    assert bands[1][1] == pytest.approx(height)
    # the white band between them is the same height, and there is no gap
    assert bands[1][0] - (bands[0][0] + height) == pytest.approx(height)
    low, high = sorted(ax.get_ylim())
    assert high - low == pytest.approx(4 * height)
    plt.close(fig)
