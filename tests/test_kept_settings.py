"""
A setting changed on one screen is still changed after a visit to another.

It was not. Streamlit discards a widget's state as soon as the widget is not
drawn, keyed or not, and leaving a screen is exactly that: the CDR3 identity
threshold of Clonal families, set to 90%, came back at 80% after a look at the
home page, and so did every other setting of every screen except the five that
the `keep_` prefix covered. Found by hand on Clonal families. Every setting now
goes through `shell.kept`, and `app.py` re-asserts the kept keys before any
screen draws.

The same change found a second defect, in Batch & QC: the molar mass and the
extinction coefficient are prefilled from the protein picked, and picking
another protein left the first one's numbers in the fields, under the new
name, because a keyed widget whose default changes keeps its value. Those
fields now follow the protein. Both are driven through the real app below.
"""

from __future__ import annotations

import ast
import re
from pathlib import Path

import pytest

pytest.importorskip("streamlit.testing.v1",
                    reason="this Streamlit is too old for AppTest")
from streamlit.testing.v1 import AppTest        # noqa: E402

import shell  # noqa: E402

pytestmark = pytest.mark.smoke

ROOT = Path(__file__).resolve().parent.parent
APP = str(ROOT / "app.py")
HOME = "🏠 Home"
ANALYSIS = "🔬 Sequence analysis"
BENCH = "⚗️ Batch & QC"


def _fresh(sequences: str | None = None):
    at = AppTest.from_file(APP, default_timeout=600)
    at.run()
    if sequences is not None:
        # The box filled and Analyze clicked: since 2026-12-08 the analysis
        # runs only on the text it was submitted with.
        at.session_state["seq_text"] = sequences
        at.session_state[shell.ANALYSIS_SUBMITTED] = sequences
        at.run()
    return at


def _click(at, label):
    at.button[[b.label for b in at.button].index(label)].click().run()


def _slider(at, label):
    return next(s for s in at.slider if s.label == label)


def _open_family(at, word):
    section = next(r for r in at.radio if r.label == "Section")
    section.set_value(next(o for o in section.options if word in o)).run()


def test_the_cdr3_threshold_survives_a_visit_to_home():
    """The case that found it, with the linkage and the length switch."""
    at = _fresh(shell.EXAMPLE)
    _click(at, ANALYSIS)
    _open_family(at, "Comparison")
    assert not at.exception
    _slider(at, "CDR3 identity threshold (%)").set_value(90).run()
    next(s for s in at.selectbox if s.label == "Linkage").set_value(
        "average").run()

    _click(at, HOME)
    _click(at, ANALYSIS)
    # The family is kept too, but opened again here so that what this test
    # asserts on is the threshold itself.
    _open_family(at, "Comparison")
    assert not at.exception
    assert _slider(at, "CDR3 identity threshold (%)").value == 90
    assert next(s for s in at.selectbox if s.label == "Linkage").value \
        == "average"


def test_a_screen_view_survives_a_visit_elsewhere():
    """The view selector of a screen is a setting like the others."""
    from sections import phage as phage_screen

    at = _fresh()
    _click(at, "🦠 Phage & panning")
    at.radio(key="phage_view").set_value(phage_screen.V_REPORT).run()
    _click(at, HOME)
    _click(at, "🦠 Phage & panning")
    assert at.radio(key="phage_view").value == phage_screen.V_REPORT


def _caption_mass(at) -> float:
    caption = next(c.value for c in at.caption if " Da · " in c.value)
    return float(re.search(r"· ([\d.]+) Da ·", caption).group(1))


def test_the_bench_fields_follow_the_protein_picked():
    """Another protein replaces the prefilled mass, it does not inherit one."""
    at = _fresh(shell.EXAMPLE)
    _click(at, BENCH)
    proteins = at.selectbox(key="bench_seq").options
    assert len(proteins) >= 2
    first_mass = at.number_input(key="q_mw").value
    assert first_mass == pytest.approx(_caption_mass(at), abs=0.05)

    at.selectbox(key="bench_seq").set_value(proteins[1]).run()
    assert not at.exception
    second_mass = at.number_input(key="q_mw").value
    assert second_mass != first_mass
    assert second_mass == pytest.approx(_caption_mass(at), abs=0.05)


def test_a_typed_mass_is_kept_until_the_protein_changes():
    at = _fresh(shell.EXAMPLE)
    _click(at, BENCH)
    proteins = at.selectbox(key="bench_seq").options
    at.number_input(key="q_mw").set_value(15000.0).run()
    at.number_input(key="q_a280").set_value(1.234).run()

    _click(at, HOME)
    _click(at, BENCH)
    assert at.number_input(key="q_mw").value == 15000.0
    assert at.number_input(key="q_a280").value == 1.234

    at.selectbox(key="bench_seq").set_value(proteins[1]).run()
    assert at.number_input(key="q_mw").value != 15000.0
    # The reading is not about the protein, it stays.
    assert at.number_input(key="q_a280").value == 1.234


# --------------------------------------------------------------------------
# `kept` itself, on a two-page script small enough to read whole.

SCRIPT = '''
import streamlit as st
import shell

shell.hold_kept()
page = st.radio("page", ["A", "B"], key="page")
names = st.session_state.get("names", ["x", "y", "z"])
basis = st.session_state.get("basis", 1.0)
if page == "A":
    st.selectbox("pick", names, key=shell.kept("pick", among=names))
    st.multiselect("many", names, key=shell.kept("many", names[:2], among=names))
    st.number_input("derived", 0.0, 1e6, step=1.0,
                    key=shell.kept("derived", basis * 10, follows=basis))
    st.slider("plain", 0, 100, key=shell.kept("plain", 50))
'''


def _script():
    at = AppTest.from_string(SCRIPT)
    at.run()
    return at


def _away_and_back(at):
    at.radio(key="page").set_value("B").run()
    at.radio(key="page").set_value("A").run()


def test_kept_values_survive_the_page_not_being_drawn():
    at = _script()
    at.slider(key="plain").set_value(80).run()
    at.selectbox(key="pick").set_value("z").run()
    _away_and_back(at)
    assert at.slider(key="plain").value == 80
    assert at.selectbox(key="pick").value == "z"


def test_among_keeps_a_choice_that_is_still_offered():
    at = _script()
    at.selectbox(key="pick").set_value("y").run()
    at.session_state["names"] = ["w", "x", "y"]
    at.run()
    assert at.selectbox(key="pick").value == "y"


def test_among_drops_a_choice_that_is_no_longer_offered():
    at = _script()
    at.selectbox(key="pick").set_value("z").run()
    at.session_state["names"] = ["w", "x", "y"]
    at.run()
    assert not at.exception
    assert at.selectbox(key="pick").value == "w"


def test_among_trims_a_multiselect_and_resets_it_when_nothing_is_left():
    at = _script()
    at.multiselect(key="many").set_value(["x", "z"]).run()
    at.session_state["names"] = ["x", "y"]
    at.run()
    assert at.multiselect(key="many").value == ["x"]
    at.session_state["names"] = ["p", "q", "r"]
    at.run()
    assert not at.exception
    assert at.multiselect(key="many").value == ["p", "q"]


def test_follows_resets_when_what_it_follows_changes():
    at = _script()
    at.number_input(key="derived").set_value(123.0).run()
    _away_and_back(at)
    assert at.number_input(key="derived").value == 123.0
    at.session_state["basis"] = 2.0
    at.run()
    assert at.number_input(key="derived").value == 20.0


def test_follows_resets_even_when_the_change_happens_elsewhere():
    """Changed while the page is not drawn, noticed when it is again."""
    at = _script()
    at.number_input(key="derived").set_value(123.0).run()
    at.radio(key="page").set_value("B").run()
    at.session_state["basis"] = 3.0
    at.run()
    at.radio(key="page").set_value("A").run()
    assert at.number_input(key="derived").value == 30.0


# --------------------------------------------------------------------------
# Every setting a screen draws is kept, so the next one added is too.

WIDGETS = {"slider", "number_input", "select_slider", "selectbox", "radio",
           "multiselect", "checkbox", "toggle", "text_input", "text_area"}
# What is not a setting, by key. The two sequence boxes are held by name in
# `app.py`, because other screens read them before theirs is ever drawn; the
# discard switch is an action to confirm, not a choice to remember.
NOT_SETTINGS = {'"seq_text"', '"gene_dna"', 'f"{_MINE}discard"'}


def test_every_setting_on_every_screen_is_kept():
    unkept = []
    for path in sorted((ROOT / "sections").glob("*.py")):
        source = path.read_text(encoding="utf-8")
        for node in ast.walk(ast.parse(source)):
            if not (isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Attribute)
                    and node.func.attr in WIDGETS):
                continue
            key = next((k.value for k in node.keywords if k.arg == "key"),
                       None)
            text = ast.get_source_segment(source, key) if key else None
            if text in NOT_SETTINGS:
                continue
            if not (isinstance(key, ast.Call)
                    and getattr(key.func, "id", None) == "kept"):
                unkept.append(f"{path.name}:{node.lineno} {node.func.attr}")
    assert not unkept, (
        "settings drawn without `kept`, which Streamlit will reset when the "
        "reader leaves the screen: " + ", ".join(unkept))


def test_no_kept_widget_also_gets_a_default_of_its_own():
    """The default goes to `kept`: a widget given both makes Streamlit warn."""
    defaults = {"value", "index", "default"}
    both = []
    for path in sorted((ROOT / "sections").glob("*.py")):
        source = path.read_text(encoding="utf-8")
        for node in ast.walk(ast.parse(source)):
            if not (isinstance(node, ast.Call)
                    and isinstance(node.func, ast.Attribute)
                    and node.func.attr in WIDGETS):
                continue
            key = next((k.value for k in node.keywords if k.arg == "key"),
                       None)
            if not (isinstance(key, ast.Call)
                    and getattr(key.func, "id", None) == "kept"):
                continue
            named = {k.arg for k in node.keywords} & defaults
            # The positional slot of the default: after min and max for the
            # numbers, after the options for the choices, after the label for
            # the rest.
            slot = {"slider": 3, "number_input": 3, "select_slider": 2,
                    "selectbox": 2, "radio": 2, "multiselect": 2}.get(
                        node.func.attr, 1)
            if named or len(node.args) > slot:
                both.append(f"{path.name}:{node.lineno}")
    assert not both, "default given to the widget and to `kept`: " + \
        ", ".join(both)


def test_a_reloaded_record_keeps_its_measured_mass():
    """Reloading does not change the protein, so the mass is not replaced.

    The measured mass follows the protein picked, and a record reloaded from
    its JSON file sets that field itself. The two must not fight: the
    record's mass is what the sheet shows until another protein is picked.
    """
    import json

    import bench as bn
    import vhh_core as vc
    from sections import bench as bench_screen

    at = _fresh(shell.EXAMPLE)
    _click(at, BENCH)
    at.radio(key="bench_view").set_value(bench_screen.V_BATCH).run()
    name = at.selectbox(key="bench_seq").value
    sequence = vc.parse_input(shell.EXAMPLE)[name]
    record = bn.batch_record(name, sequence, {"lot": "T-1"},
                             {"a280": 0.5, "dilution": 1.0, "path_cm": 1.0,
                              "measured_da": 13850.0}, True)
    at.file_uploader(key="b_record_in").set_value(
        [("record.json", json.dumps(record).encode(), "application/json")]
    ).run()
    assert not at.exception
    assert at.checkbox(key="b_ms").value is True
    assert at.number_input(key="b_mass").value == 13850.0

    _click(at, HOME)
    _click(at, BENCH)
    assert at.number_input(key="b_mass").value == 13850.0

    other = next(p for p in at.selectbox(key="bench_seq").options
                 if p != name)
    at.selectbox(key="bench_seq").set_value(other).run()
    assert at.number_input(key="b_mass").value != 13850.0


def test_the_sidebar_settings_survive_a_visit_elsewhere():
    """The three in the sidebar were the ones `kept` never covered.

    They are drawn on the analysis screen alone, so leaving it took the
    widgets away and Streamlit dropped their entries: a pH set to 6.0 and a
    profile window set to 15 were back at the defaults on return, while the
    manual promised a setting stays as you set it. Found by the December 2026
    audit, which measured exactly this trip.
    """
    at = _fresh(shell.EXAMPLE)
    _click(at, ANALYSIS)
    _slider(at, "pH for net charge").set_value(6.0).run()
    _slider(at, "Profile window (residues)").set_value(15).run()
    assert not at.exception

    _click(at, BENCH)
    _click(at, ANALYSIS)
    assert not at.exception
    assert _slider(at, "pH for net charge").value == 6.0
    assert _slider(at, "Profile window (residues)").value == 15
