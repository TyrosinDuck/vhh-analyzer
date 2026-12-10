"""
sections.analysis.screen - the screen itself: the input, open or folded,
the run that every family reads, and the dispatch to the chosen family.
"""

from __future__ import annotations

import pandas as pd
import streamlit as st

import generator as gn
import sanger as sg
import vhh_core as vc
from compute import (analyze_with_progress, annotations, classify_cached,
                     generate_cached, generator_matrix)
from shell import (ANALYSIS_INPUT_OPEN, ANALYSIS_SUBMITTED, EXAMPLE, FIT,
                   footer, go_to, kept, Settings, tabs_default, view_bar)

from ._shared import _construct_panel, _expand_constructs, _FAMILIES, Run
from .comparison_family import _compare
from .developability_family import _risk
from .identity_family import _identity
from .outputs_family import _outputs
from .repertoire_family import _repertoire
from .triage_family import _triage

__version__ = "2026.12.10a"


# --------------------------------------------------------------------------- #
# The input, open or folded
# --------------------------------------------------------------------------- #
#
# The input block (the text area, its buttons, the status line and the
# generator) took about 550 px at the top of the screen, above every family,
# measured in a 1400 px wide browser: on a laptop the results started below
# the fold on every change of family. Once **Analyze** has been clicked the
# block folds into one line naming the sequences, with a button that opens it
# again. It stays open while there is nothing to analyse or the text does not
# parse, so an error is never hidden behind a folded block. Sequences sent
# on purpose from another screen fold it too, since they run at once: until
# 2026-12-10 they ran with the input left open, which read as if Analyze
# had not been clicked. The key lives in shell, next to ANALYSIS_SUBMITTED,
# because `shell.send_to_analysis` sets both.
#
# Folding does not lose the text: `app.py` re-asserts ``seq_text`` on every
# run, which is what already kept it across a visit to another screen.
INPUT_OPEN = ANALYSIS_INPUT_OPEN


def _set_input_open(value: bool) -> None:
    st.session_state[INPUT_OPEN] = value


def _submit() -> None:
    """Analyze: run on the text now in the box, and fold the input.

    A callback, so it runs after the text area has committed what was just
    typed (clicking the button is what commits it) and before the script
    reads the box. See `shell.ANALYSIS_SUBMITTED`."""
    st.session_state[ANALYSIS_SUBMITTED] = st.session_state.get("seq_text", "")
    st.session_state[INPUT_OPEN] = False


def is_submitted(text: str) -> bool:
    """Whether the analysis may run on `text`: Analyze was clicked with
    exactly this text in the box, or another screen sent it on purpose."""
    return bool(text.strip()) and \
        st.session_state.get(ANALYSIS_SUBMITTED) == text


def input_summary(names: list[str], shown: int = 6) -> str:
    """The folded input's one line: how many sequences, and their names."""
    count = f"**{len(names)} sequence{'s' if len(names) != 1 else ''}**"
    if not names:
        return count
    listed = ", ".join(names[:shown])
    if len(names) > shown:
        listed += f" and {len(names) - shown} more"
    return f"{count}: {listed}"


# The folded input still shows the sequences, as a table of fixed height that
# scrolls past a handful of rows: folding was meant to give the results the
# top of the screen, not to hide what is being analysed. The rows are the
# sequences as submitted, before a multi-domain construct is cut into its
# domains, because this is a view of the input.
FOLDED_ROWS = 5
_ROW_PX, _HEADER_PX = 35, 38      # Streamlit's dataframe row and header heights


def folded_table(sequences: dict[str, str]) -> pd.DataFrame:
    """Name, length and sequence of each submitted sequence."""
    return pd.DataFrame({"Name": list(sequences),
                         "Length": [len(s) for s in sequences.values()],
                         "Sequence": list(sequences.values())})


def _folded_input(sequences: dict[str, str]):
    """The input folded to one line and a short table of the sequences;
    returns the status slot."""
    line, edit = st.columns([5, 1], vertical_alignment="center")
    line.markdown(input_summary(list(sequences)))
    edit.button("✏️ Edit sequences", key="analysis_edit_input", **FIT,
                on_click=_set_input_open, args=(True,))
    table = folded_table(sequences)
    # A gap, because the table's toolbar appears above its top right corner
    # on hover and sat on the Edit button.
    st.space("small")
    st.dataframe(
        table, hide_index=True, **FIT,
        height=_HEADER_PX + _ROW_PX * min(len(table), FOLDED_ROWS) + 2,
        # Widths in pixels for all three: "small" was ignored, and with only
        # the first two fixed the spare width was shared out among all the
        # columns, so the name and the length each still took a fifth of a
        # 1400 px browser and cut the sequence. A sequence wider than its
        # column scrolls the table sideways.
        column_config={
            "Name": st.column_config.TextColumn(width=160),
            "Length": st.column_config.NumberColumn(width=70,
                                                    help="Residues."),
            "Sequence": st.column_config.TextColumn(width=1100)})
    return st.empty()


def _input_panel():
    """The input open: text area, buttons, status line and the generator.
    Returns the text and the status slot."""
    col_in, col_act = st.columns([3, 1])
    with col_act:
        st.write("")
        if st.button("Load example", **FIT):
            st.session_state["seq_text"] = EXAMPLE
            st.rerun()
        if st.button("🗑️ Clear", **FIT,
                     help="Empty the sequence box.",
                     disabled=not st.session_state.get("seq_text", "").strip()):
            st.session_state["seq_text"] = ""
            st.session_state[INPUT_OPEN] = True
            # forget the last upload too, otherwise re-selecting the same file after
            # clearing does nothing: the uploader still considers it already handled
            st.session_state["last_upload"] = None
            st.rerun()
        uploaded = st.file_uploader("or upload FASTA", type=["fasta", "fa", "txt", "faa"])
        if uploaded is not None and uploaded.file_id != st.session_state.get("last_upload"):
            st.session_state["last_upload"] = uploaded.file_id
            st.session_state["seq_text"] = uploaded.read().decode("utf-8", errors="replace")
            st.rerun()
        st.caption(f"Up to {vc.DEFAULTS['max_sequences']} sequences, "
                   f"{vc.DEFAULTS['max_length']} aa each.")
        st.button("🧪 Get them from .ab1 files", key="to_sanger", **FIT,
                  on_click=go_to, args=("sequencing",))

    with col_in:
        # The widget owns st.session_state["seq_text"]; the buttons above write to it
        # before the widget is instantiated, which is the supported way to prefill it.
        text = st.text_area("Sequences", height=220, key="seq_text",
                            placeholder=">MyNanobody\nEVQLVESGGGLVQ...")
        # Clicking the button moves focus out of the text area, which commits
        # what was just typed before `_submit` reads it.
        st.button("Analyze", type="primary", **FIT, on_click=_submit)
        # ⌘ + Enter used to be offered as the same thing. It only commits the
        # text, and with the analysis waiting for Analyze it would look like
        # a key that does nothing, so it is no longer mentioned.
        st.caption("Nothing runs until you click Analyze.")
        # Filled in later by analyze_with_progress: the progress bar while it runs,
        # then the result line. Created here so it appears under the button rather
        # than wherever in the script the analysis happens to be called.
        status_slot = st.empty()

    # --- Synthetic sequence generator ------------------------------------------- #
    with st.expander("🎲 Generate synthetic VHH sequences"):
        matrix, gmeta = generator_matrix()
        report = gn.matrix_report(matrix, gmeta)
        st.markdown(
            "Frameworks are sampled position by position from a real IMGT "
            "position-frequency matrix, so they look like natural frameworks. CDRs are "
            "drawn at random, with lengths taken from the same reference set.")
        gprov = report.get("provenance") or {}
        st.caption(
            f"Reference: **{report['source']}**, {report['n_sequences']} unique VHH "
            f"sequences, {report['n_positions']} IMGT positions, median support "
            f"{report['median_support']} sequences per position."
            + (f" Built by `{gprov['built_by']}` from a download whose newest "
               f"sequence dates from {gprov['latest_entry']}."
               if gprov.get("latest_entry") else ""))
        st.caption(
            f"*{gmeta.get('source_title', '')}*, "
            f"[doi:{gmeta.get('source_doi', '')}]"
            f"(https://doi.org/{gmeta.get('source_doi', '')}) · "
            f"[database]({gmeta.get('source_url', '')}). "
            "Please cite it if you publish work based on these sequences. What is "
            "bundled here is an aggregate frequency matrix, not the sequences "
            "themselves.")

        gc1, gc2, gc3 = st.columns(3)
        with gc1:
            n_gen = st.number_input("How many", 1, 200, step=1,
                                    key=kept("gen_n", 10))
            seed = st.number_input("Random seed", 0, 10**6, step=1,
                                   key=kept("gen_seed", 0),
                                   help="The same seed always gives the same set.")
        with gc2:
            fw_mode = st.radio("Frameworks", ["sample", "consensus"],
                               key=kept("gen_frameworks"),
                               help="'sample' draws each position from its frequency "
                                    "column and gives a different framework every "
                                    "time; 'consensus' takes the most frequent "
                                    "residue, giving one canonical framework.")
            cdr_alpha = st.radio(
                "CDR residues", ["natural", "no_cys", "uniform"],
                key=kept("gen_cdr_residues"),
                help="'natural' uses the reference set's own CDR composition; "
                     "'no_cys' is uniform over 19 residues; 'uniform' is all 20.")
        with gc3:
            keep_hallmarks = st.checkbox("Enforce camelid hallmarks",
                                         key=kept("gen_hallmarks", True))
            allow_fw_cys = st.checkbox("Allow cysteines in frameworks",
                                       key=kept("gen_fw_cys"))
            fixed_lengths = st.checkbox("Fix the CDR lengths",
                                        key=kept("gen_fixed_lengths"))

        lengths = {}
        if fixed_lengths:
            lc = st.columns(3)
            for col, region, default in zip(lc, ("CDR1", "CDR2", "CDR3"), (8, 8, 17)):
                with col:
                    lengths[region] = st.number_input(
                        f"{region} length", 2, 30, step=1,
                        key=kept(f"gen_length_{region}", default))
        else:
            st.caption("CDR lengths are drawn from the reference distribution, "
                       "CDR1 and CDR2 around 8 residues, CDR3 a mean of 17 with a "
                       "range of 2 to 30.")

        if st.button("Generate", type="primary"):
            with st.spinner(f"Generating {int(n_gen)} sequence(s)…"):
                st.session_state["generated"] = generate_cached(
                    int(n_gen), int(seed), fw_mode, cdr_alpha,
                    tuple(sorted(lengths.items())), keep_hallmarks, allow_fw_cys)

        made = st.session_state.get("generated")
        if made is not None and len(made):
            st.dataframe(made[["name", "length", "tetrad", "CDR1_len", "CDR2_len",
                               "CDR3_len", "sequence"]], hide_index=True, **FIT,
                         column_config={"sequence": st.column_config.TextColumn(
                             "Sequence", width="large")})
            gcols = st.columns(2)
            with gcols[0]:
                st.download_button("Download (FASTA)", gn.to_fasta(made),
                                   file_name="synthetic_vhh.fasta", mime="text/plain",
                                   **FIT)
            with gcols[1]:
                if st.button("Send to the analysis above", **FIT):
                    st.session_state["pending_seq_text"] = gn.to_fasta(made)
                    st.rerun()

        st.caption(
            "Two limitations worth knowing. **Positions are sampled independently**, so "
            "a combination that never co-occurs in nature can come out, the hallmark "
            "tetrad is the usual casualty, which is why it is enforced by default. And "
            "**a frequency is only as good as its support**: a position seen in 30 "
            f"reference sequences carries far less information than one seen in "
            f"{report['max_support']}. "
            "These are synthetic sequences for controls and benchmarks; nothing here "
            "predicts that they fold or bind anything.")

    return text, status_slot


def render(settings: Settings) -> None:
    """Draw the Sequence analysis screen.

    This is the one screen that draws the sidebar settings, so it is the one
    that reads all three of them. They arrive in a single frozen `Settings`
    rather than as three parameters of their own, which is what lets the
    router dispatch every screen through the same call; see `shell.Settings`.
    """
    ph, window, method = settings.ph, settings.window, settings.method

    # --------------------------------------------------------------------------- #
    # Sequence analysis
    # --------------------------------------------------------------------------- #

    st.title("🔬 Sequence analysis")
    st.markdown(
        "Physico-chemical characterization, CDR/framework annotation and alignment. "
        "Built around VHHs, but **any protein is accepted**, each sequence is "
        "classified, and the VHH-specific analyses only run on the ones that are "
        "VHHs. Paste one or more sequences, in FASTA or raw form.")

    text = st.session_state.get("seq_text", "")
    try:
        parsed = vc.parse_input(text) if text.strip() else {}
    except ValueError:
        parsed = {}
    if parsed and is_submitted(text) and not st.session_state.get(INPUT_OPEN, True):
        status_slot = _folded_input(parsed)
    else:
        text, status_slot = _input_panel()

    if not text.strip():
        st.info("Paste sequences above, upload a FASTA file, load the example, generate "
                "synthetic ones, or extract them from .ab1 chromatograms in the "
                "sequencing section.")
        footer()
        st.stop()

    if not is_submitted(text):
        # Results of an earlier text are not shown under a different one:
        # they would read as the analysis of what the box now holds.
        if st.session_state.get(ANALYSIS_SUBMITTED, "").strip():
            st.info("The sequences have changed since the last analysis. "
                    "Click **Analyze** to run it on what the box holds now.")
        else:
            st.info("Click **Analyze** to run the analysis.")
        footer()
        st.stop()

    try:
        sequences = vc.parse_input(text)
    except ValueError as exc:
        st.error(f"Input error, {exc}")
        footer()
        st.stop()
    descriptions = vc.fasta_descriptions(text)
    identical_reads = sg.identical_reads(descriptions)
    read_names = sg.read_names(descriptions)

    # Multi-domain constructs are cut into their domains before anything else
    # runs, so that every tab downstream sees a domain as an ordinary sequence.
    sequences, constructs, expand_note = _expand_constructs(sequences, method, ph)

    df, annotations, errors = analyze_with_progress(sequences, ph, method,
                                                    slot=status_slot)

    # What is each sequence? The app accepts any protein, so every VHH-specific
    # analysis has to know which sequences it legitimately applies to.
    kinds = {name: classify_cached(seq, method) for name, seq in sequences.items()}
    # Heavy-chain V domains (VHH *and* conventional VH) get the full analysis.
    # Almost none of it is camelid-specific: IMGT numbering, the CDR windows,
    # germline assignment, humanness and CDR3 grouping are the same operation on a
    # VH. The two camelid readings (the hallmark tetrad, the extra CDR1-CDR3
    # disulfide) are labelled in place instead of gating the rest.
    heavy_names = [n for n in sequences if kinds[n]["full_analysis"]]
    vhh_names = [n for n in sequences if kinds[n]["is_vhh"]]
    other_names = [n for n in sequences if not kinds[n]["full_analysis"]]
    heavy_sequences = {n: sequences[n] for n in heavy_names}
    heavy_annotations = {n: annotations[n] for n in heavy_names if n in annotations}

    df.insert(1, "type", [kinds[n]["kind"] for n in df["name"]])

    _vh_only = [n for n in heavy_names if not kinds[n]["is_vhh"]]
    if _vh_only:
        st.info(
            f"**{len(_vh_only)} sequence(s) are conventional VH, not VHH.** They go "
            "through the full heavy-chain analysis all the same, CDR/framework, "
            "germline, humanness, clonal families, and are labelled as VH "
            "throughout. Only two readings are camelid-specific and are flagged "
            "where they appear: the FR2 hallmark tetrad, and the additional "
            "CDR1–CDR3 disulfide.\n\n"
            + "\n".join(f"- **{n}**, {kinds[n]['note']}" for n in _vh_only),
            icon="🧬")

    if constructs:
        _construct_panel(constructs, expanded=expand_note is None)
    if expand_note:
        st.warning(expand_note, icon="⚠️")

    if other_names:
        st.info(
            f"**{len(other_names)} of {len(sequences)} sequence(s) are not "
            "heavy-chain variable domains.** They are characterised like any "
            "protein (mass, pI, extinction, charge, aggregation, liabilities, DNA) "
            "but the antibody-specific tabs skip them.\n\n"
            + "\n".join(f"- **{n}**, {kinds[n]['kind']}: {kinds[n]['note']}"
                         for n in other_names), icon="ℹ️")

    # An annotation failure on something that is not an antibody domain is the
    # expected outcome, not an error worth alarming anyone about.
    real_errors = {n: m for n, m in errors.items() if kinds[n]["full_analysis"]}
    if real_errors:
        for name, msg in real_errors.items():
            st.warning(f"**{name}**, annotation failed: {msg}. "
                       "Physico-chemical values are still reported below.")


    def heavy_only_notice(what: str) -> bool:
        """Guard for a panel that needs a heavy-chain V domain (VHH or VH)."""
        if not heavy_names:
            st.info(f"{what} applies to heavy-chain variable domains, VHH or "
                    "conventional VH, and none of the submitted sequences is one. "
                    "The generic tabs, Properties, Plots, Liabilities, Aggregation, "
                    "DNA, Constructs, cover them all.")
            return False
        if other_names:
            st.caption(f"Showing the {len(heavy_names)} heavy-chain domain(s); "
                       f"{len(other_names)} other sequence(s) are not analysed here.")
        return True


    def type_of(name: str) -> str:
        """Short label for a sequence's kind, for the per-sequence tables."""
        return "VHH" if kinds[name]["is_vhh"] else kinds[name]["kind"]

    FAMILIES = _FAMILIES

    chosen = view_bar("Section", list(FAMILIES), kept("analysis_family"))
    family, tab_labels, family_blurb = FAMILIES[chosen]
    st.caption(family_blurb)
    # A guide step asks for one tab of the family it opens (see
    # sections/guides.py). The request is used once: left in place, every
    # later visit to this family would open on that tab rather than the first.
    wanted = st.session_state.pop("analysis_open_tab", None)
    opened = tabs_default(wanted if wanted in tab_labels else None)
    tabs = (dict(zip(tab_labels, st.tabs(tab_labels, **opened))) if tab_labels
            else {"Triage": st.container()})



    run = Run(
        sequences=sequences,
        df=df,
        annotations=annotations,
        errors=errors,
        kinds=kinds,
        heavy_names=heavy_names,
        vhh_names=vhh_names,
        other_names=other_names,
        heavy_sequences=heavy_sequences,
        heavy_annotations=heavy_annotations,
        _vh_only=_vh_only,
        ph=ph,
        window=window,
        method=method,
        tabs=tabs,
        chosen=chosen,
        heavy_only_notice=heavy_only_notice,
        type_of=type_of,
        descriptions=descriptions,
        identical_reads=identical_reads,
        read_names=read_names)

    # One dispatch rather than six module-level `if` statements: only the
    # selected family runs - the whole performance argument for a selector -
    # and it is one line here instead of six that could drift apart.
    {
        "triage": _triage,
        "identity": _identity,
        "risk": _risk,
        "compare": _compare,
        "repertoire": _repertoire,
        "outputs": _outputs,
    }[family](run)
