"""
sections.analysis - the Sequence analysis screen.

Fifteen views of a set of sequences, grouped into six families chosen with a
selector. Only the selected family executes: that is the point of a selector
rather than nested tabs, since Streamlit runs the body of every tab whether or
not anyone opens it. First display on seven sequences is under two seconds,
against roughly twelve when all fifteen views were tabs.

This screen is one module where the others are one module per screen, because
its six families share a substantial prologue - the parsed input, the analysis
results, the annotations, the classifications - and splitting them into six
files would mean threading eighteen values six ways for nothing. They share one
`Run` object instead, and each family opens by unpacking exactly what it uses,
so the coupling is written down rather than implied.
"""

from __future__ import annotations

import hashlib
import io
import json
import re
import zipfile
from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Any

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

import codons as cdn
import constructs as ctm
import generator as gn
import repertoire as rep
import ranking as rk
import sabdab
import specificity as sp
import tnp
import triage as tg
import vhh_core as vc
from compute import (aggregation_for, analyze_with_progress, annotation_for,
                     dissect_cached,
    annotations, cdr3_identity_example,
    charge_curves_for, chou_fasman_table_for,
    classify_cached, comparison_for, comparison_for_set, ctm, disulfides_for,
    dna_for,
    families_for, generate_cached, generator_matrix, germline_data, gn,
    hallmark_data, humanness_for, identity_for, liabilities_for, pd, plt,
    png_aggregation, png_cdr_lengths, png_charge, png_chou_fasman,
    png_composition, png_construct, png_differences, png_family_dendrogram,
    png_family_reads,
    liability_matrix_for, linkage_table_for,
    png_identity, png_liability_map, png_liability_profile, png_logo,
    png_msa, png_pareto, png_profile_one, png_profiles, png_rank_heatmap,
    png_rarity, png_secondary_structure, profile_table_for, profiles_zip,
    PROFILES_COMBINED_MAX,
    proteases_for, rarity_tables, rep, repairs_for,
    repertoire_reference, repertoire_stats,
    sabdab_closest, specificity_for, specificity_reference, st,
    tempfile, tg, tnp_profile_for, triage_for, vc)
import sanger as sg
import session as ses
from shell import (ANALYSIS_FAMILIES, APP_NAME, AUTHOR, BUILD, CACHE_TTL, CODE,
                   DOI, EXAMPLE, FIT, RELEASE, REPO_URL, VERSION, Settings,
                   anarci_requirement, anarci_status, current_sequences,
                   data_download, fig_to_png, footer, go_to, kept,
                   runtime_versions, tabs_default, usage_prompt, view_bar)

__version__ = "2026.12.04b"


# The five settings the detail tabs put in front of the user, each of which
# also changes a column of the triage table. Their keys are written once,
# here, because `kept(...)` at the widget and `detail_settings()` at the
# triage call are the two ends of one wire: a key spelled in two places is two
# lists of the same thing, and a typo at either end fails silently, by giving
# the triage table the module default while the tab shows something else.
#
# That is what used to happen for all five: the triage call passed none of
# them, so moving the smoothing window, the aggregation threshold, the rarity
# threshold or the minimum support, or unticking the added motifs, changed the
# detail tab and left `worst_window`, `n_apr`, `n_unusual` and
# `liability_score` in the triage table, and the ranks of the Compare view
# with them, reading off the defaults. The manual said the two could never
# disagree; now they cannot.
K_AGG_WINDOW = "agg_window"
K_AGG_THRESHOLD = "agg_threshold"
K_RARE_THRESHOLD = "rare_threshold"
K_RARE_MIN_SUPPORT = "rare_min_support"
K_ADDED_MOTIFS = "dev_added_motifs"


def detail_settings() -> dict:
    """What the detail tabs are set to, read as the triage table must read it.

    A tab that has not been opened in this session has never drawn its
    widgets, so its key is absent from the session state and the module
    default is the answer: which is also what that tab would show the first
    time it is drawn, so the two still agree.
    """
    get = st.session_state.get
    return {
        "agg_window": int(get(K_AGG_WINDOW, vc.DEFAULTS["profile_window"])),
        "agg_threshold": float(get(K_AGG_THRESHOLD, vc.APR_THRESHOLD)),
        "rare_threshold": float(get(K_RARE_THRESHOLD, rep.RARE_THRESHOLD)),
        "min_support": int(get(K_RARE_MIN_SUPPORT, rep.MIN_SUPPORT)),
        "include_added": bool(get(K_ADDED_MOTIFS, True)),
    }


@dataclass
class Run:
    """Everything the six families share, assembled once per render.

    A dataclass rather than eighteen parameters: the families need overlapping
    but different subsets of it, and a positional signature would have to be
    edited in seven places the first time one of them needs one more value.

    The last two entries are functions, not data. They are closures built in
    `render` over the classifications, and they belong to the run exactly as
    much as the classifications do - a family that wants to know whether to draw
    an antibody-only panel should ask the run, not re-derive the answer.
    """
    sequences: Any
    df: Any
    annotations: Any
    errors: Any
    kinds: Any
    heavy_names: Any
    vhh_names: Any
    other_names: Any
    heavy_sequences: Any
    heavy_annotations: Any
    _vh_only: Any
    ph: Any
    window: Any
    method: Any
    tabs: Any
    chosen: Any
    heavy_only_notice: Callable
    type_of: Callable
    # What followed each name on its FASTA header line, and the read
    # counts the Sanger screen wrote there (`sanger.READS_TAG`). Both are
    # read from the input text, which stays the only record of them.
    descriptions: dict = field(default_factory=dict)
    identical_reads: dict = field(default_factory=dict)
    # The names of those reads, when the header lists them
    # (`sanger.NAMES_TAG`), for the table of every read by family.
    read_names: dict = field(default_factory=dict)


# The families are declared in `shell.ANALYSIS_FAMILIES`, beside SECTIONS,
# because the Guides screen names them too, and a screen may not read the
# globals of another screen. The local name is kept for the code below.
_FAMILIES = ANALYSIS_FAMILIES



# --------------------------------------------------------------------------- #
# Multi-domain constructs
# --------------------------------------------------------------------------- #
#
# A bivalent or biparatopic VHH is one chain carrying two variable domains, and
# every VHH-specific reading in this screen is written for one domain. Before
# this, such a chain was classified "contains a V domain" and dropped out of all
# of them, which is correct for the chain and useless at the bench.
#
# What happens instead: the chain is cut into its domains, and each domain is
# added to the run as a sequence in its own right, named `<submitted>_D1`,
# `_D2`. From there every tab treats a domain as what it is, an independent
# VHH, with no tab needing to know that constructs exist. The submitted chain
# stays in the run as itself and keeps the readings that are valid for a whole
# protein, mass, pI, extinction, charge, aggregation, liabilities, DNA.
#
# Deriving sequences rather than teaching fourteen tabs about domains is the
# whole point: the alignment, the identity matrix and the clonal families then
# compare the two domains of a biparatopic against each other and against
# everything else in the submission, which is exactly the comparison worth
# having, and none of that code changed.

DOMAIN_SUFFIX = "_D"


def _construct_base_name(name: str, taken: set[str]) -> str:
    """A base name whose derived domain names collide with nothing submitted."""
    base = name
    while any(f"{base}{DOMAIN_SUFFIX}{i}" in taken for i in range(1, 10)):
        base = f"{base}'"
    return base


def _expand_constructs(sequences: dict, method: str, ph: float):
    """Dissect every multi-domain submission and add its domains to the run.

    Returns ``(sequences, constructs, note)``: the sequence set the screen will
    analyse, the dissection of each construct keyed by its submitted name, and
    a note when the expansion was refused.

    Only sequences that classification already called a fusion are dissected,
    so a submission of ordinary VHHs costs no extra ANARCI pass.
    """
    constructs, derived = {}, {}
    for name, seq in list(sequences.items()):
        kind = classify_cached(seq, method)
        if kind["kind"] != vc.KIND_FUSION:
            continue
        base = _construct_base_name(name, set(sequences))
        cut = dissect_cached(seq, base, method, ph)
        if not cut["domains"]:
            continue
        constructs[name] = cut
        for d in cut["domains"]:
            derived[d["name"]] = d["sequence"]

    if not derived:
        return sequences, constructs, None

    total = len(sequences) + len(derived)
    ceiling = vc.DEFAULTS["max_sequences"]
    if total > ceiling:
        return sequences, constructs, (
            f"{len(constructs)} multi-domain construct(s) were found, and "
            f"analysing their {len(derived)} domains separately would bring the "
            f"run to {total} sequences, above the {ceiling} allowed. The "
            "constructs are described below but their domains are not added; "
            "submit fewer sequences to get the per-domain analysis.")

    return {**sequences, **derived}, constructs, None


def _construct_panel(constructs: dict, expanded: bool) -> None:
    """What was found in each multi-domain chain, and what was done with it."""
    n = len(constructs)
    total_domains = sum(c["n_domains"] for c in constructs.values())
    st.success(
        f"**{n} multi-domain construct(s) detected, carrying {total_domains} "
        "variable domain(s).**"
        + (" Each domain was added to this run as a sequence of its own, named "
           "`<construct>_D1`, `_D2`, and goes through every antibody-specific "
           "analysis on its own. The submitted chain stays in the run and keeps "
           "the readings that apply to a whole protein."
           if expanded else ""), icon="🧩")

    for name, cut in constructs.items():
        with st.expander(f"🧩 {name}, {cut['n_domains']} domain(s), "
                         f"{cut['length']} aa", expanded=n == 1):
            st.image(png_construct(cut, name), **FIT)

            seg = cut["segments"]
            st.dataframe(
                seg[["label", "kind", "start", "end", "length"]],
                hide_index=True, **FIT,
                column_config={"label": "Segment", "kind": "Type",
                               "start": "Start", "end": "End",
                               "length": "Length (aa)"})

            comp = cut["composition"]
            props = cut["properties"].iloc[0]
            cols = st.columns(4)
            cols[0].metric("Whole chain", f"{cut['length']} aa")
            cols[1].metric("In domains", f"{comp['vhh']} aa")
            cols[2].metric("Linker", f"{comp['linker']} aa")
            cols[3].metric("Tags and other", f"{comp['tag'] + comp['other']} aa")

            if "mw_kda" in props and "pI" in props:
                m = st.columns(3)
                m[0].metric("Mass", f"{props['mw_kda']:.2f} kDa")
                m[1].metric("pI", f"{props['pI']:.2f}")
                if "ext_coeff_reduced" in props:
                    m[2].metric("ε (reduced)",
                                f"{props['ext_coeff_reduced']:,.0f}".replace(",", " ")
                                + " M⁻¹cm⁻¹")
                st.caption(
                    "Mass, pI and extinction coefficient are for the whole "
                    "chain. They are additive over the segments, so a fusion "
                    "does not invalidate them. They are **derived from the "
                    "sequence, not measured**; the extinction coefficient in "
                    "particular is the Gill and von Hippel prediction, which is "
                    "what the Bench section uses when it turns an A280 into a "
                    "concentration.")

            js = cut.get("junction_sites")
            if js is not None and not js.empty:
                strong = js[js["score"] >= 5]
                st.markdown("**Protease sites outside the domains**")
                st.caption(
                    f"{len(js)} predicted site(s) fall in a linker or a tag "
                    "rather than in a domain. This is where a construct is cut "
                    "in practice, and it is the one place a per-domain analysis "
                    "cannot look. Most are the generic trypsin and chymotrypsin "
                    "motifs that any sequence carries; the recognition sites "
                    "worth reading are the high-scoring ones.\n\n"
                    "Every site here was found in one pass over the whole "
                    "chain, not segment by segment: a motif's rule reads the "
                    "residues around it, so cutting the sequence first would "
                    "give a different answer on each side of every junction.")
                show = strong if not strong.empty else js
                st.dataframe(show[["segment", "protease", "position", "motif",
                                   "score", "note"]].head(25),
                             hide_index=True, **FIT)

            cd = cut.get("context_differences")
            if cd is not None and not cd.empty:
                st.markdown("**Read differently alone than in the chain**")
                st.caption(
                    "Each domain is read twice, once inside this chain and "
                    "once as the separate sequence the tabs above analyse. "
                    "These are the sites the two readings disagree about, and "
                    "they are differences rather than anything within a few "
                    "residues of a boundary. **The chain is the one to "
                    "believe**, it is the molecule.\n\n"
                    "`only in the construct` means the junction creates a site "
                    "the isolated domain cannot show. At a domain's first or "
                    "last residue this is usually the junction bond itself, "
                    "for instance an AspN-like cleavage before a domain that "
                    "starts with aspartate, which exists only because "
                    "something precedes it here. `only alone` is the opposite "
                    "and the one to watch: the isolated domain shows a site "
                    "that the construct blocks, which is what happens when a "
                    "linker begins with proline.")
                st.dataframe(cd[["domain", "protease", "position_in_domain",
                                 "position_in_chain", "motif", "score",
                                 "verdict"]],
                             hide_index=True, **FIT,
                             column_config={
                                 "domain": "Domain",
                                 "protease": "Protease",
                                 "position_in_domain": "Position in domain",
                                 "position_in_chain": "Position in chain",
                                 "motif": "Motif", "score": "Score",
                                 "verdict": "Seen"})
            elif cut["n_domains"]:
                st.caption(
                    f"Protease sites: the {cut['n_domains']} domain(s) read "
                    "the same on their own as they do inside this chain.")

            for w in cut["warnings"]:
                st.warning(w, icon="⚠️")

            st.caption(
                f"Domain boundaries: **{cut['bounds_quality']}**. "
                + ("ANARCI numbered each domain, so the boundaries are the "
                   "numbering's own and the linker is what is left between "
                   "them."
                   if cut["bounds_quality"] == "exact" else
                   "No ANARCI on this server, so the boundaries come from the "
                   "regex scanner and the N-terminal end of each domain is "
                   "placed by convention."))


def view_count() -> int:
    """How many distinct views the analysis offers.

    A family with no tab labels is one view drawn straight into the family's
    container; a family with labels is one view per label. Derived from
    ``_FAMILIES`` so the figure quoted in MANUAL.md §3.0 cannot drift from the
    screen, which is how it came to say fifteen against the code's fourteen.
    """
    return sum(len(labels) or 1 for _family, labels, _blurb in
               _FAMILIES.values())


def _cdr3_identity_note(other_tab: str) -> None:
    """Say that the Alignment and Clonal families tabs define CDR3 identity
    differently, with the values both definitions give for one example pair.

    Shown in both tabs, from this one function, so the two cannot disagree.
    """
    a, b, aln_value, fam_value = cdr3_identity_example()
    st.caption(
        f"CDR3 identity is not computed the same way here and in **{other_tab}**. "
        "Alignment: BLOSUM62, gaps −12/−1, identical residues over the alignment "
        "length. Clonal families: BLOSUM62, gaps −11/−1, identical residues over "
        "the length of the longer CDR3, as in the Sanger screening notebook. The "
        "two usually agree when one CDR3 aligns entirely within the other and "
        "differ when each overhangs the other at an end: "
        f"`{a}` against `{b}` gives {aln_value:.1f}% in Alignment and "
        f"{fam_value:.1f}% in Clonal families. Neither is more correct; they "
        "answer slightly different questions, so compare values from one tab "
        "only.")


def _triage(r: Run) -> None:
    """The triage family."""
    # One line each rather than one wrapped tuple: this is the whole of
    # what this family needs from the run, and it reads as a checklist.
    sequences = r.sequences
    annotations = r.annotations
    kinds = r.kinds
    ph = r.ph
    tabs = r.tabs

    # Both tabs of this family read the same table, so it is collected once
    # here rather than in each of them. The call is cached, so a second call
    # would be cheap; what it would not be is guaranteed to be the same table,
    # if one day one tab passed a different argument than the other.
    with st.spinner("Collecting…"):
        settings = detail_settings()
        table = triage_for(sequences, annotations, kinds, ph,
                           include_added=settings["include_added"],
                           agg_window=settings["agg_window"],
                           agg_threshold=settings["agg_threshold"],
                           rare_threshold=settings["rare_threshold"],
                           min_support=settings["min_support"],
                           annotation_is_imgt=_annotator_used(
                               sequences, r.method) == "ANARCI / IMGT")

    # --- Table ------------------------------------------------------------------ #
    with tabs["Table"]:
        st.markdown(
            "Every flag the app can raise, one row per sequence. This is the tab for "
            "the moment you have to **decide**, which clones to carry forward, which "
            "ten of sixteen to order, rather than to study one candidate.")
        st.info(
            "**There is no overall score, on purpose.** Weighting a deamidation site "
            "against a hydrophobic patch against three divergent framework positions "
            "means choosing what matters, and that depends on what the VHH is for. A "
            "single number would hide that choice behind a decimal point. Sort by the "
            "column you care about today.", icon="ℹ️")

        tri_cols = st.columns([2, 1])
        with tri_cols[0]:
            shown_groups = st.multiselect(
                "Column groups", list(tg.COLUMN_GROUPS),
                key=kept("triage_groups", [g for g in tg.COLUMN_GROUPS
                                           if g != "Physico-chemical"]))
        with tri_cols[1]:
            flagged_only = st.checkbox(
                "Only sequences with a flag", key=kept("triage_flagged"),
                help="Keeps the rows carrying a high-risk liability, an orphan "
                     "cysteine, an unusual framework residue, an "
                     "aggregation-prone region, or a polyreactivity percentile "
                     "at or above the flag.")

        view = table
        if flagged_only and len(view):
            mask = view[tg.FLAG_COLUMNS].fillna(False).any(axis=1)
            view = view[mask]

        # The reads behind each sequence, when it came from the Sanger screen
        # with its count. Added to what is shown and downloaded here only,
        # not to `table`, which the Compare tab ranks: a read count is not an
        # axis on which one sequence is better than another.
        view = sg.add_identical_reads(view, r.identical_reads)
        keep = [c for g in shown_groups for c in tg.COLUMN_GROUPS[g]]
        keep = [c for c in dict.fromkeys(["name", sg.READS_TAG] + keep)
                if c in view.columns]
        st.dataframe(view[keep], hide_index=True, **FIT)
        st.caption(
            f"{len(view)} of {len(table)} sequence(s) shown. Empty cells are "
            "analyses that do not apply, a sequence that is not an antibody domain "
            "has no hallmark score, and its cysteines are not read against the VHH "
            "canonical pair. Click a column header to sort.")

        if len(table):
            flags = table[["name"] + tg.FLAG_COLUMNS].copy()
            n_flagged = int(flags[tg.FLAG_COLUMNS].fillna(False).any(axis=1).sum())
            fm = st.columns(4)
            fm[0].metric("Sequences", len(table))
            fm[1].metric("With a flag", n_flagged)
            fm[2].metric("High-risk liability",
                         int(flags["has_high_risk"].fillna(False).sum()))
            fm[3].metric("Orphan cysteine",
                         int(flags["has_orphan_cys"].fillna(False).sum()))
            with st.expander("The flag columns on their own"):
                st.dataframe(flags, hide_index=True, **FIT)

        st.download_button("Triage table (CSV)",
                           sg.add_identical_reads(table, r.identical_reads)
                           .to_csv(index=False),
                           file_name="triage.csv", mime="text/csv")

    # --- Compare ---------------------------------------------------------------- #
    with tabs["Compare"]:
        st.markdown(
            "The same numbers as the table, read as a comparison **between the "
            "sequences you submitted**: which one differs from the others, and "
            "on which axis. Three layers, none of them added to another.")
        st.info(
            "**Still no overall score.** Each axis is ranked on its own, within "
            "this set. A colour says \"best of these on this axis\", never "
            "\"good\": the number in the cell is the raw value, which is what "
            "says whether the best of a bad set is worth having. Flags are "
            "shown as gates rather than as points off, because an unpaired "
            "cysteine is a go or no-go and three good axes should not be able "
            "to outvote it.", icon="ℹ️")

        if len(table) < 2:
            st.info("Comparing needs at least two sequences. Submit a few and "
                    "this tab fills in.")
        else:
            axis_choices = list(rk.AXES)
            picked = st.multiselect(
                "Axes", axis_choices,
                format_func=lambda c: rk.AXES[c].label,
                key=kept("cmp_axes",
                         [c for c in rk.DEFAULT_AXES if c in axis_choices]),
                help="Only the columns where one end is defensibly better than "
                     "the other are offered. There is no good pI and no good "
                     "molecular weight, so those stay in the table.")
            gate_choices = list(tg.FLAG_COLUMNS)
            gated_on = st.multiselect(
                "Gates", gate_choices,
                format_func=lambda g: rk.GATE_LABELS.get(g, g),
                key=kept("cmp_gates",
                         [g for g in rk.DEFAULT_GATES if g in gate_choices]),
                help="Which flags you treat as disqualifying. Two are on by "
                     "default and both can be switched off: whether a flag "
                     "rules a candidate out depends on what the protein is "
                     "for.")
            exclude_gated = st.checkbox(
                "Leave gated sequences out of the front", key=kept("cmp_exclude"),
                help="Off, a gated sequence can sit on the front and can keep "
                     "another sequence off it. On, it is set aside entirely.")

            if not picked:
                st.warning("Pick at least one axis.")
            else:
                layers = comparison_for_set(table, tuple(picked),
                                            tuple(gated_on), exclude_gated)
                ranks, values = layers["ranks"], layers["values"]
                gate_table, front = layers["gates"], layers["pareto"]
                dropped = [c for c in picked if c not in layers["axes"]]
                if dropped:
                    st.caption(
                        "Left out for want of a value in any sequence: "
                        + ", ".join(rk.AXES[c].label for c in dropped) + ".")

                if len(table) < rk.MIN_FOR_RANKS:
                    st.warning(
                        f"With {len(table)} sequences a rank only says which "
                        "of the two is ahead, which the two raw values say "
                        "better. Read the numbers in the cells, not the "
                        "colours.", icon="⚠️")

                st.subheader("Where each sequence stands, axis by axis")
                st.image(png_rank_heatmap(
                    ranks, values, gate_table,
                    f"Within-set comparison, {len(table)} sequences"), **FIT)
                st.caption(
                    "Colour is the rank within this submission, 100 being the "
                    "best of these on that axis alone. The worst is not 0: "
                    f"ranks divide by the number of sequences, so here the "
                    f"bottom of a column is {100.0 / max(len(table), 1):.1f}. "
                    "**Colour means nothing "
                    "across columns**, and nothing across submissions: add a "
                    "sequence and every rank moves. Grey is a value that does "
                    "not exist for that sequence, not a zero. A row marked ⚠ "
                    "raises one of the gates below and keeps its ranks.")
                heat = st.columns(2)
                data_download("Ranks", ranks, "within_set_ranks.csv",
                              index=True, key="dl_cmp_ranks",
                              container=heat[0])
                data_download("Values behind the ranks", values,
                              "within_set_values.csv", index=True,
                              key="dl_cmp_values", container=heat[1])

                if gated_on:
                    st.subheader("Gates")
                    blocked = gate_table[gate_table["blocked"]]
                    if len(blocked):
                        st.warning(
                            f"{len(blocked)} of {len(gate_table)} sequence(s) "
                            "raise a gate you selected.", icon="⚠️")
                    else:
                        st.success("No sequence raises a gate you selected.")
                    st.dataframe(gate_table.reset_index(), hide_index=True,
                                 **FIT)
                    st.caption(
                        "A gate reading False can mean \"not flagged\" or "
                        "\"not assessed\": a sequence whose CDRs could not be "
                        "placed is not flagged polyreactive because it has no "
                        "percentile, which is not the same as being clean. The "
                        "tab that owns each flag gives the reason.")
                    data_download("Gates", gate_table.reset_index(),
                                  "gates.csv", key="dl_cmp_gates")

                st.subheader("Which ones are worth arguing about")
                on_front = front[front["front"]]
                st.markdown(
                    f"**{len(on_front)} of {len(front)} sequence(s) sit on the "
                    f"front** over the "
                    f"{len(layers['axes'])} axis(es) chosen: no other sequence "
                    "in the set is at least as good on every one of them and "
                    "better on one."
                    + (f" They are: {', '.join(on_front['name'])}."
                       if len(on_front) else ""))
                if len(on_front) == len(front) and len(front) > 2:
                    st.caption(
                        "Everything is on the front, which is a real answer: "
                        "on these axes the sequences disagree with each other "
                        "and nothing dominates. Narrowing the axes to the ones "
                        "that matter for this protein is what makes the front "
                        "small.")
                not_comparable = front[~front["comparable"]]
                if len(not_comparable):
                    st.caption(
                        f"{len(not_comparable)} sequence(s) are missing a "
                        "value on at least one chosen axis, so they are "
                        "neither on the front nor off it: "
                        f"{', '.join(not_comparable['name'])}. Drop the axis "
                        "or the sequence rather than reading them as worst.")
                st.dataframe(front, hide_index=True, **FIT)
                data_download("Pareto front", front, "pareto_front.csv",
                              key="dl_cmp_front")

                if len(layers["axes"]) >= 2:
                    st.markdown("**Two axes at a time**")
                    pair = st.columns(2)
                    x_axis = pair[0].selectbox(
                        "Horizontal", layers["axes"],
                        format_func=lambda c: rk.AXES[c].label,
                        key=kept("cmp_x", among=layers["axes"]))
                    y_options = [c for c in layers["axes"] if c != x_axis]
                    y_axis = pair[1].selectbox(
                        "Vertical", y_options,
                        format_func=lambda c: rk.AXES[c].label,
                        key=kept("cmp_y", among=y_options))
                    st.image(png_pareto(values, x_axis, y_axis, front,
                                        gate_table), **FIT)
                    st.caption(
                        "Both axes are drawn with their better end towards the "
                        "top right, so one of them may run backwards. The "
                        "filled points are the front computed over **every** "
                        "axis you chose, not over these two: a point can be "
                        "filled while looking unremarkable here, which is the "
                        "figure telling you the other axes are carrying it.")

                with st.expander("What each axis is, and why its direction"):
                    st.dataframe(pd.DataFrame(
                        [{"Axis": rk.AXES[c].label,
                          "Better": rk.AXES[c].better,
                          "Basis": rk.AXES[c].basis,
                          "Why": rk.AXES[c].why} for c in layers["axes"]]),
                        hide_index=True, **FIT)
                    st.caption(
                        "Basis in the app's own three words for a result: "
                        "derived is computed from the sequence by a published "
                        "or in-house rule, theoretical is an index with no "
                        "measurement behind it. The third word, measured, "
                        "cannot appear here: this section reads sequences and "
                        "never sees the protein. None of these says a sequence "
                        "is fit for use in people either, humanness is "
                        "identity to the closest human germline and not a "
                        "prediction of immunogenicity.")


# Columns of the Properties table that do not take the two-decimal default.
_PROPERTY_FORMATS = {"ext_coeff_cystines": "{:d}", "ext_coeff_reduced": "{:d}",
                     "A280_0.1pct_cystines": "{:.3f}", "A280_0.1pct": "{:.3f}"}


def properties_styler(frame: pd.DataFrame):
    """The Properties table as displayed: two decimals unless listed above.

    One ``format`` call on purpose. A second ``Styler.format`` given a dict
    resets every column missing from that dict to pandas' default of six
    decimals, which is how pI and the net charge came to read 8.620000.
    No thousands separator anywhere; the mass keeps its two decimals in Da.
    """
    formats = {c: f for c, f in _PROPERTY_FORMATS.items() if c in frame.columns}
    styler = frame.style.format(formats, precision=2, na_rep="")
    shaded = [c for c in ("gravy", "instability_index") if c in frame.columns]
    if shaded:
        styler = styler.background_gradient(subset=shaded, cmap="RdYlGn_r")
    return styler


def _identity(r: Run) -> None:
    """The identity family."""
    # One line each rather than one wrapped tuple: this is the whole of
    # what this family needs from the run, and it reads as a checklist.
    sequences = r.sequences
    df = r.df
    annotations = r.annotations
    kinds = r.kinds
    heavy_sequences = r.heavy_sequences
    heavy_annotations = r.heavy_annotations
    ph = r.ph
    window = r.window
    tabs = r.tabs
    heavy_only_notice = r.heavy_only_notice
    type_of = r.type_of

    # --- Properties ------------------------------------------------------------ #
    with tabs["Properties"]:
        main_cols = ["name", "type", "length", "mw_da", "pI",
                     "ext_coeff_cystines", "ext_coeff_reduced",
                     "A280_0.1pct_cystines", "A280_0.1pct",
                     "instability_index", "aliphatic_index", "gravy",
                     "aromaticity", "net_charge", "n_Cys", "n_Lys",
                     "n_primary_amines"]
        st.dataframe(
            properties_styler(df[main_cols]),
            **FIT, hide_index=True,
            column_config={
                "mw_da": st.column_config.NumberColumn(
                    "MW (Da)", format="%.2f",
                    help="Average mass from the sequence, every cysteine as a "
                         "free thiol. Each disulfide formed removes two "
                         "hydrogens."),
                "ext_coeff_cystines": st.column_config.NumberColumn(
                    "ε280 cystines (M⁻¹cm⁻¹)", format="%d",
                    help="Cysteines paired into cystines. Usually the right "
                         "one for a VHH with its canonical disulfide formed."),
                "ext_coeff_reduced": st.column_config.NumberColumn(
                    "ε280 reduced (M⁻¹cm⁻¹)", format="%d",
                    help="Every cysteine reduced, as after DTT or TCEP."),
                "A280_0.1pct_cystines": st.column_config.NumberColumn(
                    "A280 (1 mg/mL) cystines", format="%.3f"),
                "A280_0.1pct": st.column_config.NumberColumn(
                    "A280 (1 mg/mL) reduced", format="%.3f"),
                "pI": st.column_config.NumberColumn("pI", format="%.2f"),
                "net_charge": st.column_config.NumberColumn(f"Charge pH {ph}",
                                                            format="%.2f"),
            })

        with st.expander("What these descriptors mean"):
            st.markdown("""
    | Descriptor | Interpretation |
    |---|---|
    | **Theoretical pI** | pH of zero net charge. A pI close to the buffer pH predicts poor colloidal stability |
    | **MW (Da)** | average mass, every cysteine as a free thiol; two decimals is the arithmetic, not the accuracy of the average atomic masses |
    | **ε280 / A280 (1 mg/mL)** | extinction coefficient and the factor converting a measured A280 into mg/mL, given twice: cysteines paired into cystines, and all reduced. Both are predicted, not measured |
    | **Instability index** | Guruprasad dipeptide score; **< 40 predicts a stable protein** |
    | **Aliphatic index** | relative volume of A, V, I, L; higher correlates with thermostability |
    | **GRAVY** | mean Kyte–Doolittle hydropathy; negative = hydrophilic. Above ≈ −0.2 flags aggregation risk |
    | **Aromaticity** | fraction of F, W, Y; drives the A280 signal |
    | **Secondary structure** | propensity estimate from composition, **not** a structure prediction |
    """)

        st.subheader("Developability flags")
        for _, row in df.iterrows():
            flags = vc.stability_flags(row, ph=ph)
            with st.container(border=True):
                st.markdown(f"**{row['name']}**")
                if flags:
                    for f in flags:
                        st.markdown(f"- ⚠️ {f}")
                else:
                    st.markdown("- ✅ No flag raised")

        data_download("The properties table", df[main_cols],
                      "properties.csv", key="dl_properties",
                      help="The columns as shown. The Outputs family carries "
                           "the same run with every column computed.")

        st.subheader("Custom features")
        feature_cols = ["name"] + [c for c in vc.FEATURE_REGISTRY if c in df.columns]
        st.dataframe(df[feature_cols], hide_index=True, **FIT)
        data_download("Custom features", df[feature_cols], "features.csv",
                      key="dl_features")
        with st.expander("Feature definitions"):
            for name, entry in vc.FEATURE_REGISTRY.items():
                st.markdown(f"- **`{name}`**, {entry['doc']}")

        with st.expander("Lysines and primary amines, for conjugation"):
            st.markdown(
                "`n_Lys` counts lysine side chains; `n_primary_amines` adds the free "
                "N-terminal α-amine, which an NHS ester labels just as readily. "
                "Together they are the sites a random amine-coupling chemistry, "
                "NHS-biotin, NHS-fluorophore, amine coupling onto a chip, will react "
                "with.")
            lys_rows = []
            for name, seq in sequences.items():
                table = vc.lysine_sites(seq, annotations.get(name))
                lys_rows.append(table.assign(sequence=name))
            lys_all = pd.concat(lys_rows, ignore_index=True) if lys_rows else pd.DataFrame()
            if len(lys_all):
                st.dataframe(
                    lys_all[["sequence", "site", "position", "region", "in_CDR", "note"]],
                    hide_index=True, **FIT,
                    column_config={"note": st.column_config.TextColumn("Note",
                                                                       width="large")})
                in_cdr = lys_all[lys_all["in_CDR"]]
                if len(in_cdr):
                    st.warning(
                        f"{len(in_cdr)} amine site(s) sit inside a CDR: "
                        + ", ".join(f"{r['sequence']} {r['site']}"
                                    for _, r in in_cdr.iterrows())
                        + ". Random amine coupling will hit these along with the "
                          "rest, which is the usual explanation for a VHH that loses "
                          "binding after labelling. Site-specific chemistry, a "
                          "C-terminal cysteine, sortase, or an Avi tag, avoids the "
                          "problem entirely.", icon="⚠️")
                st.download_button("Amine sites (CSV)", lys_all.to_csv(index=False),
                                   file_name="amine_sites.csv", mime="text/csv")
            st.caption(
                "Counted from sequence, so this is how many amines **exist**, not "
                "how many are solvent-accessible, that needs a structure. Treat it "
                "as the upper bound on labelling sites.")

    # --- Plots ----------------------------------------------------------------- #
    with tabs["Plots"]:
        st.image(png_secondary_structure(df), **FIT)
        ss_cols = [c for c in ("name", "sheet_frac", "helix_frac", "turn_frac")
                   if c in df.columns]
        data_download("Propensity fractions", df[ss_cols],
                      "secondary_structure_propensity.csv", key="dl_ss_frac")

        st.image(png_charge(df, sequences, ph), **FIT)
        st.caption("Each titration curve crosses zero at the theoretical pI of that "
                   "sequence.")
        charge_cols = st.columns(2)
        data_download("Titration curves", charge_curves_for(sequences, ph),
                      "titration_curves.csv", key="dl_titration",
                      container=charge_cols[0],
                      help="Net charge against pH, over the range the figure "
                           "is drawn on.")
        data_download("Net charge at this pH",
                      df[[c for c in ("name", "net_charge") if c in df.columns]],
                      f"net_charge_ph{ph}.csv", key="dl_net_charge",
                      container=charge_cols[1],
                      help="The right-hand panel. It is also a column of the "
                           "properties table.")

        st.subheader("Charge and hydropathy profiles")
        # One panel per sequence: drawn all at once for 50 sequences this was the
        # most memory-hungry figure of the section, so, as for Chou–Fasman below,
        # only the selected sequence is drawn unless every one is asked for, and
        # then each gets its own image, rendered one after the other.
        prof_names = list(sequences)
        if len(prof_names) > 1:
            show_all_prof = st.checkbox(f"Show all {len(prof_names)} sequences",
                                        key=kept("prof_all"))
            prof_shown = prof_names if show_all_prof else [
                st.selectbox("Sequence", prof_names,
                             key=kept("prof_pick", among=prof_names))]
        else:
            prof_shown = prof_names
        for name in prof_shown:
            st.image(png_profile_one(name, sequences[name], annotations.get(name),
                                     window), **FIT)
        st.caption("Sliding-window charge (blue) and Kyte–Doolittle hydropathy (orange). "
                   "Shaded bands are the CDRs.")
        data_download(
            "The profiles drawn, per residue",
            profile_table_for({n: sequences[n] for n in prof_shown},
                              {n: annotations.get(n) for n in prof_shown},
                              window),
            "profiles.csv", key="dl_profiles",
            help="One row per residue of each sequence shown above. Both "
                 "tracks are means over the window, so a value is not a "
                 "property of its residue alone.")

        st.subheader("Predicted secondary structure")
        cf_window = st.slider("Chou–Fasman window", 3, 11,
                              step=2,
                              key=kept("cf_window", vc.DEFAULTS["chou_fasman_window"]))
        # With many sequences, drawing every panel on every rerun is the single
        # slowest thing the app does, so only the selected one is shown by default.
        cf_names = list(sequences)
        if len(cf_names) > 1:
            show_all_cf = st.checkbox(f"Show all {len(cf_names)} sequences",
                                      key=kept("cf_all"))
            cf_shown = cf_names if show_all_cf else [
                st.selectbox("Sequence", cf_names,
                             key=kept("cf_pick", among=cf_names))]
        else:
            cf_shown = cf_names

        for name in cf_shown:
            seq = sequences[name]
            st.image(png_chou_fasman(name, seq, cf_window, annotations.get(name)), **FIT)
            prof = vc.chou_fasman_profile(seq, cf_window)
            st.caption(f"{name}: {prof['fractions']['E']:.0%} sheet, "
                       f"{prof['fractions']['H']:.0%} helix, "
                       f"{prof['fractions']['C']:.0%} coil by this heuristic.")
            data_download(f"Propensities and state, {name}",
                          chou_fasman_table_for(seq, cf_window),
                          f"chou_fasman_{vc.seq_id(seq)[:8]}.csv",
                          key=f"dl_cf_{name}")
        st.caption("The Chou–Fasman heuristic is roughly 50–60% accurate: it shows where "
                   "the sequence tends towards each conformation, it does not predict the "
                   "fold. A VHH is an immunoglobulin β-sandwich, so a sheet-dominated "
                   "profile is the expected result. For real secondary structure, run "
                   "DSSP on a model.")
        plt.close("all")

    # --- CDR / Framework ------------------------------------------------------- #
    with tabs["CDR / Framework"]:
        _cdr_ok = heavy_only_notice("CDR and framework annotation")
        if _cdr_ok and not heavy_annotations:
            st.warning("No sequence could be annotated.")
        elif _cdr_ok:
            rows = [{"name": n, "type": type_of(n),
                     "method": df.loc[df["name"] == n, "annotation_method"].iloc[0],
                     "CDR1": heavy_annotations[n]["CDR1"]["seq"],
                     "CDR2": heavy_annotations[n]["CDR2"]["seq"],
                     "CDR3": heavy_annotations[n]["CDR3"]["seq"],
                     "CDR1 len": len(heavy_annotations[n]["CDR1"]["seq"]),
                     "CDR2 len": len(heavy_annotations[n]["CDR2"]["seq"]),
                     "CDR3 len": len(heavy_annotations[n]["CDR3"]["seq"])}
                    for n in heavy_annotations]
            cdr_table = pd.DataFrame(rows)
            st.dataframe(cdr_table, hide_index=True, **FIT)
            data_download("CDRs and their lengths", cdr_table, "cdrs.csv",
                          key="dl_cdr_table")

            st.subheader("Annotated sequences")
            st.markdown(
                '<span style="background:#e41a1c;color:#fff;padding:1px 6px;'
                'border-radius:3px">CDR1</span> '
                '<span style="background:#377eb8;color:#fff;padding:1px 6px;'
                'border-radius:3px">CDR2</span> '
                '<span style="background:#4daf4a;color:#fff;padding:1px 6px;'
                'border-radius:3px">CDR3</span>', unsafe_allow_html=True)
            st.markdown("".join(vc.render_annotated_html(n, heavy_annotations[n])
                                for n in heavy_annotations), unsafe_allow_html=True)

            with st.expander("Framework regions"):
                fr_table = pd.DataFrame(
                    [{"name": n, **{r: heavy_annotations[n][r]["seq"]
                                    for r in ("FR1", "FR2", "FR3", "FR4")}}
                     for n in heavy_annotations])
                st.dataframe(fr_table, hide_index=True, **FIT)
                data_download("Framework regions", fr_table, "frameworks.csv",
                              key="dl_fr_table")

            with st.expander("How the two annotation methods work"):
                st.markdown("""
    **ANARCI (IMGT numbering)**: the sequence is aligned to germline HMMs and each residue
    receives an IMGT position; CDRs are the fixed windows **27–38**, **56–65** and **105–117**.
    Numbering-based, so it tolerates unusual CDR lengths. Requires HMMER.

    **Regex anchors**: dependency-free; locates the conserved landmarks of a VHH and cuts between them:

    | Anchor | Pattern | Role |
    |---|---|---|
    | conserved Cys23 | `C` in residues 16–30 | ends FR1 |
    | FR2 | `W[A-Z]RQ` (the `WFRQ`/`WYRQ` hallmark) | starts FR2 |
    | FR3 | `[KR][FYW][TASV][IVLFM]S` (the `RFTIS` motif) | ends CDR2 |
    | second Cys | `[YFHV][YFHVAC]C` (the `YYC` motif) | ends FR3 |
    | FR4 | `WG[A-Z]G[TAS][A-Z]{1,2}VTVSS` | ends CDR3 |

    Assumes a canonical scaffold. Where both methods run, a disagreement usually means a
    non-canonical framework, which is itself worth knowing.
    """)

    # --- Hallmarks & germline --------------------------------------------------- #
    with tabs["Hallmarks & germline"]:
        st.markdown("The four FR2 positions that distinguish a camelid VHH from a "
                    "conventional VH, and the closest germline genes.")
        _has_vhh = heavy_only_notice("Hallmark and germline analysis")
        hm_rows, gl_rows = [], []
        for name, seq in heavy_sequences.items():
            try:
                hm = hallmark_data(seq, annotations.get(name))
                hm_rows.append({"name": name, "type": type_of(name),
                                "tetrad": hm["tetrad"],
                                "camelid score": f"{hm['camelid_score']}/4",
                                **{f"IMGT {p['IMGT']}": f"{p['residue']} ({p['verdict']})"
                                   for p in hm["positions"]},
                                "source": hm["source"]})
            except Exception as exc:
                st.warning(f"**{name}**, hallmarks unavailable: {exc}")
            for sp, g in germline_data(seq).items():
                if g:
                    gl_rows.append({"name": name, "species": sp, "V gene": g["v_gene"],
                                    "V identity (%)": g["v_identity"],
                                    "J gene": g["j_gene"],
                                    "J identity (%)": g["j_identity"]})

        if hm_rows:
            hm_table = pd.DataFrame(hm_rows)
            st.dataframe(hm_table, hide_index=True, **FIT)
            data_download("Hallmark positions", hm_table, "hallmarks.csv",
                          key="dl_hallmarks")
            st.caption("A score of 4/4 is the canonical camelid profile. IMGT 49 is "
                       "shared with VH3, so 3/4 with a G at 49 is common and still a "
                       "genuine VHH. Engineered or humanised constructs sit between the "
                       "two profiles. **This is the one reading that is camelid-"
                       "specific**: on a conventional VH a score of 0/4 is simply what "
                       "a VH looks like, not a defect, the row is shown so you can "
                       "see the contrast, and the `type` column says which is which.")

        if gl_rows:
            st.subheader("Closest germline")
            gl_table = pd.DataFrame(gl_rows)
            st.dataframe(gl_table, hide_index=True, **FIT)
            data_download("Closest germline genes", gl_table, "germlines.csv",
                          key="dl_germlines")
            st.caption("Identity to the closest human germline is a first-pass humanness "
                       "indicator, not an immunogenicity prediction, a sequence can be "
                       "germline-like and still contain a T-cell epitope.")
        elif not hm_rows:
            st.info("Germline assignment needs ANARCI, which is not available here.")

        st.divider()
        st.subheader("Humanness, position by position")
        st.markdown(
            "Percent identity to the closest human germline V gene, computed over "
            "**framework positions only**, CDR divergence from a human germline is "
            "expected and is not something you would ever try to fix. The divergent "
            "positions are listed because they are the candidate humanising "
            "mutations.")
        hcol = st.columns([1, 2])
        with hcol[0]:
            # Deliberately not called `family`: that name holds the active
            # analysis family (the section selector) in this file's scope, and
            # shadowing it here would silently disable every later family block.
            gl_family = st.selectbox(
                "Germline family", ["IGHV3", "all human heavy V"],
                key=kept("germline_family"),
                help="IGHV3 is the family VHHs belong to, so it is the fair "
                     "comparison. Searching all families rarely changes the answer.")
        fam_arg = None if gl_family == "all human heavy V" else gl_family

        for name, seq in heavy_sequences.items():
            try:
                h = humanness_for(seq, fam_arg)
            except Exception as exc:
                st.warning(f"**{name}**, humanness unavailable: {exc}")
                continue
            if not h["gene"]:
                st.warning(f"**{name}**, no germline could be compared.")
                continue
            with st.expander(f"**{name}** ({type_of(name)}), "
                             f"{h['identity']}% to {h['gene']} "
                             f"({h['n_divergent']} divergent framework positions, "
                             f"{h['n_hallmark']} of them hallmarks)",
                             expanded=len(sequences) == 1):
                m = st.columns(3)
                m[0].metric("Framework identity", f"{h['identity']}%")
                m[1].metric("Closest human gene", h["gene"])
                m[2].metric("Divergent FR positions", h["n_divergent"])
                if len(h["by_region"]):
                    st.dataframe(h["by_region"], hide_index=True, **FIT)
                if len(h["divergences"]):
                    st.dataframe(h["divergences"], hide_index=True, **FIT)
                    st.download_button(
                        f"Divergences, {name} (CSV)",
                        h["divergences"].to_csv(index=False),
                        file_name=f"humanness_{name}.csv", mime="text/csv",
                        key=f"dl_human_{name}")
                if not kinds[name]["is_vhh"]:
                    st.caption(
                        "This is a conventional VH, so a high framework identity is "
                        "expected rather than informative, and the `hallmark` rows "
                        "below are not a humanisation decision here, since a VH "
                        "already carries the VH residues.")
                st.caption(
                    "The rows flagged `hallmark` are the four FR2 positions that make "
                    "a domain a VHH rather than a VH. They are the real decision: "
                    "reverting them raises the humanness number and simultaneously "
                    "removes the camelid surface that keeps a VHH soluble without a "
                    "light chain. The other rows are the cheap ones.")

        st.info(
            "This is a first-pass humanness indicator and nothing more. "
            "Immunogenicity depends on T-cell epitopes, dose, route and formulation, "
            "none of which is in the sequence, a germline-like sequence can still "
            "carry an epitope, and a divergent one can be silent.", icon="⚠️")


def _risk(r: Run) -> None:
    """The risk family."""
    # One line each rather than one wrapped tuple: this is the whole of
    # what this family needs from the run, and it reads as a checklist.
    sequences = r.sequences
    df = r.df
    annotations = r.annotations
    kinds = r.kinds
    heavy_sequences = r.heavy_sequences
    tabs = r.tabs
    heavy_only_notice = r.heavy_only_notice

    # --- Liabilities ------------------------------------------------------------ #
    with tabs["Liabilities"]:
        st.markdown(
            "Chemical and manufacturability liabilities, scored and placed along the "
            "sequence.")

        include_added = st.checkbox(
            "Include the motifs added on top of the in-house scale",
            key=kept(K_ADDED_MOTIFS, True),
            help="Fragmentation (DP), RGD and hydrophobic patches are not part of the "
                 "original scoring scale; untick to reproduce its totals exactly.")

        liab_by_seq, prot_by_seq, summaries = {}, {}, []
        for name, seq in sequences.items():
            liab_by_seq[name] = liabilities_for(seq, annotations.get(name), include_added)
            prot_by_seq[name] = proteases_for(seq, annotations.get(name))
            summaries.append(vc.liability_summary(name, liab_by_seq[name],
                                                  prot_by_seq[name]))

        summary_table = pd.DataFrame(summaries)
        st.dataframe(summary_table, hide_index=True, **FIT,
                     column_config={
                         "total_score": st.column_config.NumberColumn("Total score",
                                                                       format="%.1f"),
                         "n_liabilities": st.column_config.NumberColumn("Motifs"),
                         "n_high": st.column_config.NumberColumn("High"),
                         "n_medium": st.column_config.NumberColumn("Medium"),
                         "n_low": st.column_config.NumberColumn("Low"),
                         "n_in_CDR": st.column_config.NumberColumn("In a CDR"),
                         "protease_score": st.column_config.NumberColumn(
                             "Protease score", format="%.2f"),
                         "n_protease_sites": st.column_config.NumberColumn(
                             "Protease sites")})

        img_map = png_liability_map(liab_by_seq, annotations,
                                    {n: len(s) for n, s in sequences.items()})
        if img_map:
            st.image(img_map, **FIT)
        img_profile = png_liability_profile(liab_by_seq)
        if img_profile:
            st.image(img_profile, **FIT)
        plt.close("all")

        liab_dl = st.columns(2)
        data_download("Per-sequence summary", summary_table,
                      "liability_summary.csv", key="dl_liab_summary",
                      container=liab_dl[0])
        data_download("Score by sequence and type",
                      liability_matrix_for(liab_by_seq),
                      "liability_profile.csv", key="dl_liab_matrix",
                      index=True, container=liab_dl[1],
                      help="The stacked bar above. The map is the liabilities "
                           "table itself, offered below.")

        st.caption(
            "Scores come from the in-house scale: N-glycosylation sequon 15, NG and DG "
            "10, NS/NT/NN and DS/DT/DD 5, free cysteine 8, Met 4, Trp 3; Low below 2, "
            "Medium below 6, High at or above 6. In its original form each motif is also "
            "weighted by its solvent exposure and the model confidence taken from a 3D "
            "structure. **This section is sequence-only, so neither factor is applied**, "
            "an NG scores 10 whether it is buried or fully exposed. The practical "
            "consequence is that the categories compress towards the top, and comparing "
            "sequences with each other tells you more than the category of any single "
            "motif.")

        st.subheader("Per sequence")
        for name in sequences:
            liab = liab_by_seq[name]
            summary = next(s for s in summaries if s["name"] == name)
            with st.container(border=True):
                st.markdown(f"**{name}**, score {summary['total_score']:.0f}, "
                            f"{summary['n_liabilities']} motif(s), "
                            f"{summary['n_high']} high, {summary['n_in_CDR']} in a CDR")
                if liab.empty:
                    st.markdown("No liability motif detected.")
                else:
                    st.dataframe(
                        liab[["liability", "motif", "range", "region", "in_CDR", "score",
                              "risk", "source", "note"]],
                        hide_index=True, **FIT,
                        column_config={
                            "range": st.column_config.TextColumn("Position"),
                            "score": st.column_config.NumberColumn("Score",
                                                                    format="%.1f"),
                            "note": st.column_config.TextColumn("Note", width="large")})

        with st.expander("Predicted protease cleavage sites"):
            st.markdown(
                "Every protein has tryptic sites, so the count on its own means little. "
                "What is worth looking at is a high-scoring recognition site, Factor Xa "
                "or enterokinase, or a cluster of sites inside a CDR.")
            for name in sequences:
                prot = prot_by_seq[name]
                st.markdown(f"**{name}**, {len(prot)} site(s), "
                            f"score {prot['score'].sum():.2f}" if not prot.empty
                            else f"**{name}**, none")
                if not prot.empty:
                    in_cdr = prot[prot["in_CDR"]]
                    st.caption(f"{len(in_cdr)} inside a CDR")
                    data_download(f"Sites, {name}", prot,
                                  f"protease_sites_{vc.seq_id(sequences[name])[:8]}.csv",
                                  key=f"dl_prot_{name}")
                    st.dataframe(prot.head(40), hide_index=True, **FIT,
                                 column_config={"note": st.column_config.TextColumn(
                                     "Note", width="large")})

        st.download_button(
            "Liabilities (CSV)",
            pd.concat([df.assign(sequence=n) for n, df in liab_by_seq.items()
                       if not df.empty], ignore_index=True).to_csv(index=False)
            if any(not d.empty for d in liab_by_seq.values()) else "",
            file_name="liabilities.csv", mime="text/csv")

        # ---- disulfides -------------------------------------------------------- #
        st.divider()
        st.subheader("Cysteines and disulfides")
        _ = heavy_only_notice("IMGT-numbered disulfide analysis")
        st.markdown(
            "The table above flags every cysteine outside the canonical FR1/FR3 pair "
            "as a possible free thiol. That is the right default, but it is wrong in "
            "one common case: camelid VHHs with long CDR3s often carry a **second, "
            "stabilising** disulfide, typically between CDR1 or FR2 and CDR3. This "
            "section tells the two situations apart. The canonical IMGT 23/104 pair "
            "is the same in a conventional VH, so that part applies to both; only "
            "the extra-pair reading is camelid.")
        for name, seq in heavy_sequences.items():
            try:
                ds = disulfides_for(seq, annotations.get(name))
            except Exception as exc:
                st.warning(f"**{name}**, cysteine analysis unavailable: {exc}")
                continue
            icon = "✅" if ds["n_orphan"] == 0 else "⚠️"
            with st.expander(f"{icon} **{name}**, {ds['n_cys']} cysteine(s): "
                             f"{ds['verdict']}", expanded=len(sequences) == 1):
                if len(ds["cysteines"]):
                    st.dataframe(ds["cysteines"], hide_index=True, **FIT)
                    data_download(f"Cysteines, {name}", ds["cysteines"],
                                  f"cysteines_{vc.seq_id(seq)[:8]}.csv",
                                  key=f"dl_cys_{name}")
                if len(ds["pairs"]):
                    st.dataframe(ds["pairs"], hide_index=True, **FIT)
                    data_download(f"Pairs, {name}", ds["pairs"],
                                  f"disulfide_pairs_{vc.seq_id(seq)[:8]}.csv",
                                  key=f"dl_pairs_{name}")
                if ds["has_extra_pair"] and not kinds[name]["is_vhh"]:
                    st.info(
                        "An extra cysteine pair was found, but the CDR1–CDR3 pattern "
                        "this is matched against is a **camelid** one, and this "
                        "sequence is a conventional VH. Treat the pairing as "
                        "unverified rather than as the known VHH motif.")
                elif ds["has_extra_pair"]:
                    st.success(
                        "Read the extra cysteines as a stabilising pair rather than a "
                        "liability, but remember this is inferred from position "
                        "alone. Only a structure or a non-reducing gel confirms a bond.")
                elif ds["n_orphan"]:
                    st.warning(
                        "An unpaired cysteine is a real risk: scrambling, dimerisation "
                        "through an intermolecular bond, and heterogeneity on "
                        "purification. The repair table below offers C→S.")

        # ---- suggested repairs ------------------------------------------------- #
        st.divider()
        st.subheader("Suggested repairs")
        st.markdown(
            "One conservative substitution per liability, so the table above becomes "
            "actionable. Substitutions inside a CDR are flagged separately because "
            "they risk affinity, a liability you keep is often the right call.")
        rep_cols = st.columns([1, 1, 2])
        with rep_cols[0]:
            rep_include_cdr = st.checkbox("Include CDR positions",
                                          key=kept("repair_cdr", True))
        rep_target = (list(sequences)[0] if len(sequences) == 1 else
                      rep_cols[1].selectbox("Sequence", list(sequences),
                                            key=kept("repair_target",
                                                     among=list(sequences))))

        rep_seq = sequences[rep_target]
        rep_ann = annotations.get(rep_target)
        repairs = repairs_for(rep_seq, liab_by_seq[rep_target], rep_ann,
                              bool(rep_include_cdr))
        doable = repairs[repairs["applicable"]] if len(repairs) else repairs
        refused = repairs[~repairs["applicable"]] if len(repairs) else repairs

        if not len(repairs):
            st.success("Nothing to repair, no liability with a known substitution.")
        else:
            st.dataframe(doable, hide_index=True, **FIT,
                         column_config={"rationale": st.column_config.TextColumn(
                             "Rationale", width="large")})
            data_download("Suggested repairs", doable, "repairs.csv",
                          key="dl_repairs")
            if len(refused):
                st.caption("Offered no substitution, deliberately:")
                st.dataframe(refused[["liability", "position", "region", "rationale"]],
                             hide_index=True, **FIT,
                             column_config={"rationale":
                                            st.column_config.TextColumn("Reason",
                                                                        width="large")})
                data_download("Refused, with the reason", refused,
                              "repairs_refused.csv", key="dl_repairs_refused")

            # Several liabilities offer alternatives at the SAME position (a free
            # cysteine can go to S or to A). Selecting both by default would make
            # every one of them collide, so the default keeps the first, the
            # preferred, option per position.
            # Named `suggestion`, not `r`: this function's own argument is
            # `r`, the Run, and a loop variable of the same name leaves it
            # rebound to a pandas row for everything further down.
            _seen_pos, _default = set(), []
            for _, suggestion in doable.iterrows():
                if suggestion["in_CDR"] or suggestion["position"] in _seen_pos:
                    continue
                _seen_pos.add(suggestion["position"])
                _default.append(suggestion["substitution"])
            picked = st.multiselect(
                "Apply substitutions", list(doable["substitution"]),
                key=kept("repair_picked", _default,
                         follows=tuple(doable["substitution"])),
                help="Defaults to one substitution per position, frameworks only, "
                     "the safe subset. Alternatives at the same position are listed "
                     "but not pre-selected, and picking two of them is refused "
                     "rather than silently resolved.")
            if picked:
                repaired, problems = vc.apply_repairs(rep_seq, picked)
                for p in problems:
                    st.error(p)
                before = liab_by_seq[rep_target]["score"].sum()
                # the original annotation is reused on purpose: substitutions do not
                # move the region boundaries, and re-annotating would hide a repair
                # that accidentally broke an anchor.
                after_df = liabilities_for(repaired, rep_ann, include_added)
                rm = st.columns(3)
                rm[0].metric("Liability score", f"{after_df['score'].sum():.0f}",
                             delta=f"{after_df['score'].sum() - before:+.0f}",
                             delta_color="inverse")
                rm[1].metric("Motifs", len(after_df),
                             delta=len(after_df) - len(liab_by_seq[rep_target]),
                             delta_color="inverse")
                rm[2].metric("Substitutions", len(picked))
                st.code(repaired, language="text")
                st.download_button(
                    "Repaired sequence (FASTA)",
                    f">{rep_target}_repaired {' '.join(picked)}\n{repaired}\n",
                    file_name=f"{rep_target}_repaired.fasta", mime="text/plain")
                st.caption(
                    "The score after repair is recomputed with the **original** "
                    "region boundaries, which is correct for substitutions but would "
                    "not be if you changed the length. Re-run the full analysis on "
                    "the repaired sequence before trusting anything else about it.")

    # --- Aggregation ----------------------------------------------------------- #
    with tabs["Aggregation"]:
        st.markdown(
            "Where along the sequence the aggregation-prone stretches are. A "
            "stretch becomes aggregation-prone when it is hydrophobic, β-prone and "
            "carries no charged residue to interrupt it, the three quantities this "
            "profile combines, plus a gatekeeper term for P/D/E/K/R.")
        st.warning(
            "**This is not CamSol, AGGRESCAN or TANGO.** Those fit their "
            "coefficients to experimental data; the weights here are a transparent "
            "judgement call, listed in `SOLUBILITY_WEIGHTS`. So read **where** the "
            "weak spots are and compare candidates against each other, do not read "
            "the absolute value as a predicted solubility. For a validated number, "
            "run the sequence through one of those servers.", icon="⚠️")

        agg_cols = st.columns(3)
        with agg_cols[0]:
            agg_window = st.slider("Smoothing window", 3, 15, step=2,
                                   key=kept(K_AGG_WINDOW,
                                            int(vc.DEFAULTS["profile_window"])),
                                   help="Wider smoothing finds longer stretches and "
                                        "hides short ones.")
        with agg_cols[1]:
            agg_threshold = st.slider("Aggregation-prone threshold", -1.0, 0.5,
                                      step=0.05,
                                      key=kept(K_AGG_THRESHOLD,
                                               float(vc.APR_THRESHOLD)),
                                      help="A window scoring below this is called "
                                           "aggregation-prone. Negative leans prone, "
                                           "positive leans soluble.")
        with agg_cols[2]:
            agg_show_all = st.checkbox("Plot every sequence",
                                       key=kept("agg_all", len(sequences) <= 4,
                                                follows=len(sequences) <= 4),
                                       help="Untick with many sequences; the summary "
                                            "table is computed either way.")

        agg_summary, agg_regions_all = [], []
        for name, seq in sequences.items():
            profile, regions, summary, weakest = aggregation_for(
                seq, annotations.get(name), int(agg_window), float(agg_threshold))
            agg_summary.append({"name": name, **summary})
            if len(regions):
                agg_regions_all.append(regions.assign(sequence=name))

        st.dataframe(pd.DataFrame(agg_summary), hide_index=True, **FIT,
                     column_config={
                         "mean_score": st.column_config.NumberColumn("Mean", format="%.3f"),
                         "min_score": st.column_config.NumberColumn("Worst", format="%.3f"),
                         "worst_position": st.column_config.NumberColumn("At residue"),
                         "n_regions": st.column_config.NumberColumn("Regions"),
                         "residues_in_regions": st.column_config.NumberColumn("Residues"),
                         "fraction_prone": st.column_config.NumberColumn(
                             "Fraction", format="%.2f")})
        st.caption("`Mean` higher is better. `Worst` is the single lowest-scoring "
                   "window, which is usually what decides whether a candidate "
                   "behaves, one bad patch is enough.")

        for name, seq in sequences.items():
            profile, regions, summary, weakest = aggregation_for(
                seq, annotations.get(name), int(agg_window), float(agg_threshold))
            with st.expander(f"**{name}**, worst window {summary['min_score']:+.2f} "
                             f"at residue {summary['worst_position']}, "
                             f"{summary['n_regions']} region(s) below threshold",
                             expanded=agg_show_all and len(sequences) <= 4):
                if agg_show_all:
                    st.image(png_aggregation(seq, annotations.get(name),
                                             int(agg_window), float(agg_threshold),
                                             f"{name}, aggregation-prone regions"),
                             **FIT)
                st.markdown("**Weakest windows**")
                st.dataframe(weakest, hide_index=True, **FIT)
                agg_dl = st.columns(2)
                data_download(f"Weakest windows, {name}", weakest,
                              f"weakest_windows_{vc.seq_id(seq)[:8]}.csv",
                              key=f"dl_agg_weak_{name}", container=agg_dl[0])
                data_download(f"The profile drawn, {name}", profile,
                              f"aggregation_profile_{vc.seq_id(seq)[:8]}.csv",
                              key=f"dl_agg_profile_{name}", container=agg_dl[1],
                              help="Per-window solubility score along the "
                                   "sequence, which is the curve above.")
                if len(regions):
                    st.markdown("**Regions below the threshold**")
                    st.dataframe(regions, hide_index=True, **FIT)
                else:
                    st.success("No window crosses the threshold. The weakest-window "
                               "table above is still the one to compare candidates on.")

        dl_agg = st.columns(2)
        dl_agg[0].download_button(
            "Summary (CSV)", pd.DataFrame(agg_summary).to_csv(index=False),
            file_name="aggregation_summary.csv", mime="text/csv")
        dl_agg[1].download_button(
            "Regions (CSV)",
            pd.concat(agg_regions_all, ignore_index=True).to_csv(index=False)
            if agg_regions_all else "",
            file_name="aggregation_regions.csv", mime="text/csv",
            disabled=not agg_regions_all)
        plt.close("all")

    # --- Clinical context -------------------------------------------------- #
    with tabs["Clinical context"]:
        _clinical_context(r)

    # Two tabs rather than one, although both read the same CDRs: one of these
    # scores is a published predictor and the other is a resemblance to a
    # handful of peptides, and putting them side by side under one heading
    # would make that difference a matter of wording. See `specificity.py`.
    with tabs["Polyreactivity"]:
        _polyreactivity(r)

    with tabs["Plastic resemblance"]:
        _plastic(r)


def _specificity_table(r: Run):
    """The specificity table for this run, and which annotator fed it.

    Both tabs need the same two things, and the annotator question has exactly
    one right answer per run, so it is answered once here.
    """
    used = _annotator_used(r.sequences, r.method)
    imgt = used == "ANARCI / IMGT"
    seqs = {n: s for n, s in r.sequences.items() if r.kinds[n]["full_analysis"]}
    return specificity_for(seqs, {n: r.annotations.get(n) for n in seqs}, imgt), used


def _specificity_annotator_note(table, used: str) -> None:
    """Say which annotator produced the CDRs, and what it costs when it is the
    fallback.

    The numbers quoted are measured, in `tools/polyreactivity/build.py` and in
    the module docstring of `specificity.py`, against the IMGT annotation of
    the 141 474 rows of the two pool files the model's authors published, every
    one of them, with no filter applied. They are not an estimate of how the
    anchors behave on an engineered framework, which is the case where they are
    most likely to give up, and they say nothing about a sequence they refused.
    """
    n_ok = int(table["annotation_ok"].sum())
    if used == "ANARCI / IMGT":
        st.success(
            f"CDRs from **ANARCI**, IMGT scheme, which is what the model was "
            f"trained on: {n_ok} of {len(table)} sequence(s) annotated.",
            icon="✅")
        return
    st.warning(
        f"ANARCI is not available on this server, so the CDRs come from "
        f"**sequence anchors**, and {n_ok} of {len(table)} sequence(s) could "
        f"be annotated. On the model authors' own library the anchors accept "
        f"two thirds of the sequences and reproduce the IMGT CDRs exactly for "
        f"99.2% of those, and the percentile they give differs from the IMGT "
        f"one by less than 0.2 point in 99 cases out of 100. A sequence the "
        f"anchors refuse gets no score rather than an approximate one, and the "
        f"reason is in its row. " + anarci_requirement().capitalize() + ".",
        icon="⚠️")


def _polyreactivity(r: Run) -> None:
    """The polyreactivity tab: a published predictor, on this app's input.

    Everything quantitative on this screen comes from `specificity.py`, and
    every figure in the captions comes from `reference_report()`, which reads
    the shipped files. Nothing here is a number typed into a string.
    """
    if not r.vhh_names and not r.heavy_names:
        st.info("No antibody variable domain in this input, so there are no "
                "CDRs to score.", icon="ℹ️")
        return

    ref = specificity_reference()
    table, used = _specificity_table(r)

    st.markdown(
        "How likely these CDRs are to bind things they were never selected "
        "against. This is a **published predictor**: a logistic regression on "
        "CDR 3-mer frequencies, fitted by its authors on nanobody sequences "
        "sorted by flow cytometry into polyreactive and clean pools. Their "
        "paper reports 65 147 unique low-polyreactivity and 69 155 unique "
        "high-polyreactivity sequences, carrying 51 308 and 59 623 distinct "
        "CDR sets, and it is those CDR sets the model was fitted on. AUC 0.83 "
        "on held-out data.")
    st.info(
        f"**Higher means more polyreactive.** The authors' own decision "
        f"function has the opposite sign, it is positive for *low* "
        f"polyreactivity; it is negated here so the column reads like every "
        f"other flag in this app. The percentile is the position in their "
        f"low-polyreactivity pool of {ref['n_pool']} sequences: at 95, a "
        f"sequence is more polyreactive than 95% of the clones that survived "
        f"their selection for cleanliness. This app flags at "
        f"{ref['flag_percentile']:.0f}.", icon="ℹ️")

    _specificity_annotator_note(table, used)

    shown = table[["name", "annotation_ok", "CDR1", "CDR2", "CDR3",
                   "polyreactivity_score", "polyreactivity_pct",
                   "polyreactive_flag", "note"]]
    st.dataframe(
        shown, hide_index=True, **FIT,
        column_config={
            "annotation_ok": st.column_config.CheckboxColumn("CDRs placed"),
            "polyreactivity_score": st.column_config.NumberColumn(
                "Score", format="%.3f",
                help="The authors' decision function, negated."),
            "polyreactivity_pct": st.column_config.NumberColumn(
                "Percentile", format="%.1f"),
            "polyreactive_flag": st.column_config.CheckboxColumn(
                "Flagged", help=f"Percentile at or above "
                                f"{ref['flag_percentile']:.0f}."),
            "note": st.column_config.TextColumn("Note", width="large")})

    scored = table[table["annotation_ok"]]
    cols = st.columns(3)
    cols[0].metric("Scored", len(scored))
    cols[1].metric("Flagged", int(table["polyreactive_flag"].sum()))
    cols[2].metric("Not scored", int((~table["annotation_ok"]).sum()))

    with st.expander("How to read this, and what it cannot tell you"):
        st.markdown(
            "- The model was trained on **one synthetic library with a fixed "
            "framework**, on CDRs only. A framework contribution to "
            "non-specific binding is invisible to it, and so is anything "
            "outside the CDRs.\n"
            "- Polyreactivity as measured depends strongly on the reagents and "
            "the method used to measure it. Treat the score as a ranking for a "
            "pre-screen, not as a measurement of a property of the molecule.\n"
            "- It does not replace a counter-screen. The honest use is to rank "
            "a panning output, put the top-flagged clones into an ELISA "
            "against the blocking agent, the capture reagent and a naked "
            "plate, and spend the expression slots on the rest.\n"
            f"- The scoring is exact rather than approximate: "
            f"{ref['n_weights']} non-zero weights of {ref['n_features']} are "
            f"shipped from the authors' own fitted model, and the build script "
            f"checks that this implementation reproduces the scores they "
            f"published for all {ref['n_pool']} sequences of their clean pool "
            f"to within 2e-15.")

    st.caption(
        "Harvey EP, Shin JE, Skiba MA, et al. An in silico method to assess "
        "antibody fragment polyreactivity. *Nat Commun* 13, 7554 (2022). "
        "[doi:10.1038/s41467-022-35276-4]"
        "(https://doi.org/10.1038/s41467-022-35276-4). Their code and data are "
        "MIT-licensed; the weights shipped here were extracted from their "
        "released model, and the notice is in this app's LICENSE. Please cite "
        "them, not this app, for the method.")

    st.download_button(
        "Polyreactivity table (CSV)", table.to_csv(index=False),
        file_name="polyreactivity.csv", mime="text/csv")


def _plastic(r: Run) -> None:
    """The plastic resemblance tab: a number with no calibration, labelled as such.

    The order on this screen is deliberate. The caveat comes before the table,
    not after it and not in an expander, because a percentile in a column and a
    caveat below it are read in that order and the number wins.
    """
    if not r.vhh_names and not r.heavy_names:
        st.info("No antibody variable domain in this input, so there are no "
                "CDRs to score.", icon="ℹ️")
        return

    ref = specificity_reference()
    table, used = _specificity_table(r)

    st.markdown(
        "How much these CDRs **look like published peptides that bind "
        "polystyrene**, by class, as a percentile against a naive library.")
    # `st.warning`, not `st.error`, although this is the strongest caveat in
    # the app: a healthy screen draws no error element, `test_app_smoke.py`
    # checks exactly that, and a caveat that trips the smoke test would make
    # the test useless for finding a real one.
    st.warning(
        "**This is not a prediction of binding to plastic, and it is not "
        "calibrated.** No dataset labels VHHs for adsorption on polystyrene, "
        "so nothing here has been fitted to, or tested against, the quantity "
        "it is named after: the weights behind the two scores were set by hand "
        "to reproduce the composition of each published class. A percentile of "
        "99 means the CDRs look more like those peptides than 99% of a naive "
        "library does. It does not mean a 99% chance of sticking to a plate, "
        "and it is not comparable with the polyreactivity percentile in the "
        "tab next door, which is a fitted model.", icon="🚨")

    _specificity_annotator_note(table, used)

    shown = table[["name", "annotation_ok", "cationic_mode", "cationic_mode_pct",
                   "aromatic_mode", "aromatic_mode_pct", "calibrated", "note"]]
    st.dataframe(
        shown, hide_index=True, **FIT,
        column_config={
            "annotation_ok": st.column_config.CheckboxColumn("CDRs placed"),
            "cationic_mode": st.column_config.NumberColumn(
                "Cationic", format="%.3f"),
            "cationic_mode_pct": st.column_config.NumberColumn(
                "Cationic percentile", format="%.1f"),
            "aromatic_mode": st.column_config.NumberColumn(
                "Aromatic", format="%.3f"),
            "aromatic_mode_pct": st.column_config.NumberColumn(
                "Aromatic percentile", format="%.1f"),
            "calibrated": st.column_config.CheckboxColumn(
                "Calibrated", help="Always false, see above."),
            "note": st.column_config.TextColumn("Note", width="large")})

    with st.expander("Why two scores, and why they are not added together"):
        st.markdown(
            "The published polystyrene binders fall into two "
            "physicochemically opposite groups, so one number would average "
            "away the only part of this that adds information:\n\n"
            "- **Cationic**, the arginine-rich immobilisation tags. Their "
            "composition is close to what drives polyreactivity in VHHs, so "
            "the tab next door already covers much of this class.\n"
            "- **Aromatic**, the tryptophan and histidine-rich peptides that "
            "keep turning up in phage selections against unrelated targets. "
            "This class is the blind spot of a polyreactivity screen, and the "
            "reason this tab exists.\n\n"
            "The app does not combine the two with each other, and does not "
            "combine either with the polyreactivity score. Adding a calibrated "
            "number to an uncalibrated one produces an uncalibrated number "
            "that looks calibrated.")

    with st.expander("What it would take to make this a real predictor"):
        st.markdown(
            "Screen a set of clones on an uncoated plate and on the blocking "
            "agent, label them, and fit. Roughly 200 clones at 20% prevalence "
            "settles an effect of AUC 0.75; a weaker one needs several "
            "hundred. Until that exists for VHHs, this tab ranks candidates "
            "for exactly that experiment and claims nothing else. The fitting "
            "harness is not in this web app, because the app has no labels to "
            "fit: it belongs beside the plate reader.")

    with st.expander(f"The reference set, {ref['n_peptides']} peptides, with "
                     f"its citations"):
        st.dataframe(sp.reference_peptides(), hide_index=True, **FIT,
                     column_config={
                         "source": st.column_config.TextColumn("Source",
                                                                width="large"),
                         "source_kind": st.column_config.TextColumn("Checked")})
        data_download("The reference peptides", sp.reference_peptides(),
                      "plastic_reference_peptides.csv", key="dl_plastic_ref")
        st.caption(
            "Every sequence was read off the publication in its own row. Where "
            "the kind is `review`, the sequence comes from a review that "
            "reports it and the original selection paper was not checked. "
            "Peptides whose only attribution was a table that does not contain "
            "them are not shipped; `data/specificity/"
            "plastic_binding_peptides.csv` names the ones that were dropped "
            "and why. The percentile is read against the same naive library as "
            f"the polyreactivity percentile, {ref['n_pool']} sequences.")

    st.caption(
        "Context for material-binding peptides: Mao M, Ahrens L, Luka J, et "
        "al. Material-specific binding peptides empower sustainable "
        "innovations in plant health, biocatalysis, medicine and microplastic "
        "quantification. *Chem Soc Rev* 53, 6445-6510 (2024). "
        "[doi:10.1039/d2cs00991a](https://doi.org/10.1039/d2cs00991a).")

    st.download_button(
        "Plastic resemblance table (CSV)", table.to_csv(index=False),
        file_name="plastic_resemblance.csv", mime="text/csv")


def _clinical_context(r: Run) -> None:
    """The TNP view: where these sequences sit against clinical-stage nanobodies.

    Split out of `_risk` rather than written inline because it is the one tab
    in that family whose numbers come from outside this app, and keeping the
    citation, the thresholds and the table that uses them in one function is
    what stops the caption and the flags drifting apart.
    """
    sequences = r.sequences
    df = r.df
    annotations = r.annotations

    st.markdown(
        "Where each sequence falls relative to the **36 nanobodies that have "
        "reached clinical trials**. This is a different question from the rest "
        "of this family: not whether a sequence carries a known problem, but "
        "whether anything like it has ever been taken into a clinic.")

    methods = {}
    if "annotation_method" in df:
        methods = dict(zip(df["name"], df["annotation_method"]))

    # A construct carrying several variable domains has no single CDR1, CDR2 or
    # CDR3, so it has no total CDR length either, and the guidelines it would
    # be compared against were derived from single-domain nanobodies. It used
    # to be listed here with its first domain's CDRs standing in for the whole
    # chain, which is a wrong number rather than a missing one. Its domains are
    # in the run as sequences of their own and appear in the table below on
    # their own lines, which is where the comparison belongs.
    multi = [n for n in sequences
             if (annotations.get(n) or {}).get("domains")]
    scored = {n: s for n, s in sequences.items() if n not in multi}

    if multi:
        st.info(
            "**" + ", ".join(multi) + "** "
            + ("carries" if len(multi) == 1 else "carry")
            + " more than one variable domain, so there is no single set of "
            "CDRs to measure and nothing to compare against guidelines drawn "
            "from single-domain nanobodies. The individual domains are listed "
            "below under their own names.", icon="🧩")

    if not scored:
        st.warning("None of the submitted sequences is a single variable "
                   "domain, so there is nothing to place against the clinical "
                   "set.")
        return

    rows = [tnp_profile_for(name, seq, annotations.get(name),
                            methods.get(name), None)
            for name, seq in scored.items()]
    table = pd.DataFrame(rows)

    unmeasured = [row["name"] for row in rows if row.get("error")]
    if unmeasured:
        st.warning(
            "**" + ", ".join(unmeasured) + "**: the CDRs could not be "
            "located, so there is nothing to place against the clinical set. "
            "The regex anchors need a canonical scaffold; a sequence that "
            "does not carry one, a synthetic sequence among them, has to be "
            "numbered rather than matched. " + anarci_requirement(), icon="⚠️")

    off_scheme = [row["name"] for row in rows
                  if not row.get("scheme_ok") and not row.get("error")]
    if off_scheme:
        st.warning(
            "TNP counts CDR residues in IMGT numbering, and these sequences "
            "were annotated with the regex anchors, whose boundaries are not "
            "the same: **" + ", ".join(off_scheme) + "**. Their lengths are "
            "shown and deliberately not flagged. "
            + anarci_requirement())

    shown = table[["name", "total_cdr_length", "cdr3_length"]].copy()
    shown.insert(1, "Total CDR", [
        f"{tnp.symbol(row.get('total_cdr_length_flag'))} "
        f"{row.get('total_cdr_length')}".strip() for row in rows])
    shown.insert(2, "CDR3", [
        f"{tnp.symbol(row.get('cdr3_length_flag'))} "
        f"{row.get('cdr3_length')}".strip() for row in rows])
    shown = shown[["name", "Total CDR", "CDR3"]]
    shown["CDR1"] = [row.get("cdr1_length") for row in rows]
    shown["CDR2"] = [row.get("cdr2_length") for row in rows]
    shown["Numbering"] = [row.get("method") for row in rows]
    st.dataframe(shown, hide_index=True, **FIT,
                 column_config={"name": st.column_config.TextColumn("Sequence")})

    st.caption(
        "🟢 inside the range spanned by the clinical-stage nanobodies and away "
        "from its edges, 🟠 inside it but in the top or bottom 5% of the "
        f"distribution, 🔴 outside it. Thresholds as of {tnp.THRESHOLD_DATE}; "
        "the authors say plainly that they will move as more candidates "
        "progress through trials, so an amber flag today is not an amber flag "
        "for ever.")

    st.markdown("**The guidelines**")
    st.dataframe(tnp.metric_table(), hide_index=True, **FIT)
    data_download("The guidelines", tnp.metric_table(), "tnp_guidelines.csv",
                  key="dl_tnp_guidelines")

    st.info(
        "Four of the six metrics need a structure. **CDR3 compactness** is "
        "computed on the Structure screen when you upload a model (§4.5b). "
        "**PSH**, **PPC** and **PNC** are patch scores from the Therapeutic "
        "Antibody Profiler methodology and are not implemented here: "
        "reimplementing them from the description, without the reference "
        "code, would put them on an unknown scale, and comparing that to the "
        "published thresholds would be worse than reporting nothing. For "
        f"those three, use the authors' own web application: {tnp.WEBAPP}")

    st.caption(f"Thresholds and metric definitions: {tnp.REFERENCE}")

    st.download_button(
        "TNP profile (CSV)", table.to_csv(index=False),
        file_name="tnp_profile.csv", mime="text/csv")


def _compare(r: Run) -> None:
    """The compare family."""
    # One line each rather than one wrapped tuple: this is the whole of
    # what this family needs from the run, and it reads as a checklist.
    sequences = r.sequences
    annotations = r.annotations
    heavy_names = r.heavy_names
    other_names = r.other_names
    heavy_sequences = r.heavy_sequences
    heavy_annotations = r.heavy_annotations
    tabs = r.tabs
    heavy_only_notice = r.heavy_only_notice
    type_of = r.type_of

    # --- Alignment ------------------------------------------------------------- #
    with tabs["Alignment"]:
        # Aligning a 1200-residue protein against 120-residue VHHs produces a mostly
        # empty figure, so the default is the VHH subset, unless there are no VHHs,
        # in which case aligning the others is the only thing that makes sense.
        if other_names and heavy_names:
            align_all = st.checkbox(
                f"Include the {len(other_names)} sequence(s) that are not antibody "
                "domains", key=kept("align_all"),
                help="Off by default: mixing sequences of very different lengths "
                     "gives an alignment that is mostly gaps, and a logo to match. "
                     "VHH and conventional VH align together perfectly well and are "
                     "both included either way.")
        else:
            align_all = not heavy_names
        aln_seqs = sequences if align_all else heavy_sequences
        aln_anns = annotations if align_all else heavy_annotations
        if other_names and not align_all and heavy_names:
            st.caption(f"Aligning the {len(heavy_names)} heavy-chain domain(s) only.")

        if len(aln_seqs) < 2:
            st.info("Submit at least two sequences to see an alignment. "
                    + ("Tick the box above to include the non-VHH sequences."
                       if other_names and not align_all else ""))
        else:
            # These two figures used to sit behind a "draw" button, because every
            # tab body ran on every interaction and they are the most expensive in
            # the app. Grouping the tabs into families made that unnecessary: this
            # family only executes when it is the one open, so the button was pure
            # friction and has been removed.
            msa_wrap = st.slider(
                "Positions per row", 20, 140, step=5, key=kept("msa_wrap", 60),
                help="How many alignment columns each row carries. Fewer "
                     "positions per row means more rows and wider letters.")
            with st.spinner("Aligning…"):
                # pymsaviz reads from a path, so the aligned FASTA is written to
                # a temporary directory removed as soon as the figure exists.
                img_msa, aln_text = png_msa(aln_seqs, aln_anns, int(msa_wrap))
            st.image(img_msa, **FIT)
            st.caption("FAMSA alignment rendered with pymsaviz. CDR bands refer "
                       "to the first sequence submitted. This figure has no "
                       "table behind it: it is drawn from the alignment "
                       "itself, which is the FASTA below, and a column of "
                       "letters is not data a CSV would carry better.")
            st.download_button("Download alignment (FASTA)", aln_text,
                               file_name="alignment.fasta", mime="text/plain")

            st.subheader("Pairwise identity")
            has_cdr3 = bool(aln_anns) and any((a.get("CDR3") or {}).get("seq")
                                              for a in aln_anns.values())
            id_view = st.radio(
                "Identity over", ["Full-length", "CDR3"] if has_cdr3
                else ["Full-length"], horizontal=True,
                key=kept("id_view", among=["Full-length", "CDR3"] if has_cdr3
                         else ["Full-length"]),
                help="Full-length identity is mostly the frameworks, which vary "
                     "little between VHHs; CDR3 identity says whether two clones "
                     "are the same binder. Variants that differ only in their "
                     "frameworks, humanization variants for instance, share a "
                     "CDR3 and are told apart by the full-length matrix.")
            id_region = "CDR3" if id_view == "CDR3" else None
            id_cols = st.columns([3, 2])
            img_id = png_identity(aln_seqs, aln_anns if id_region else None,
                                  id_region)
            if img_id:
                id_cols[0].image(img_id, **FIT)
            else:
                id_cols[0].info("Fewer than two sequences have a CDR3 to compare.")
            with id_cols[1]:
                st.caption("Two clones from the same panning can share 90%+ "
                           "full-length identity while having unrelated CDR3s: "
                           "the CDR3 matrix is the one that tells you whether "
                           "they are really the same binder. The reverse holds "
                           "for variants of one clone that differ only in their "
                           "frameworks, which the full-length matrix separates.")
                if len(aln_seqs) > vc.IDENTITY_LABEL_MAX:
                    st.caption(f"Above {vc.IDENTITY_LABEL_MAX} sequences the cells "
                               "are too small to carry a readable number, so only "
                               "the colour is drawn; the exact values are in the "
                               "CSV files.")
                st.download_button(
                    "Full-length identity (CSV)",
                    identity_for(aln_seqs, None, None).round(1).to_csv(),
                    file_name="identity_matrix.csv", mime="text/csv")
                if has_cdr3:
                    st.download_button(
                        "CDR3 identity (CSV)",
                        identity_for(aln_seqs, aln_anns, "CDR3").round(1).to_csv(),
                        file_name="cdr3_identity_matrix_alignment.csv",
                        mime="text/csv")
            if id_region:
                _cdr3_identity_note("Clonal families")

        if len(aln_seqs) >= 2:
            st.divider()
            st.subheader("Sequence logo")
            st.markdown(
                "The alignment as a logo: letter height shows what is conserved and "
                "what varies, which reads faster than the alignment itself when you "
                "only want to know where the diversity sits.")

            lg = st.columns([1, 1, 1])
            with lg[0]:
                logo_type = st.selectbox(
                    "Height", ["probability", "information"],
                    key=kept("logo_height"),
                    format_func=lambda t: "Frequency" if t == "probability"
                                          else "Information (bits)",
                    help="Frequency: letter height is the residue's share of the "
                         "column, so every column sums to 1 and reads as "
                         "composition. Information: height in bits, the classic "
                         "Schneider logo, where a mixed column stays short even if "
                         "one residue is commonest.")
            with lg[1]:
                logo_wrap = st.slider("Positions per row", 20, 140, step=5,
                                      key=kept("logo_wrap", 65),
                                      help="How many alignment columns each row "
                                           "carries. Fewer rows, wider letters.")
            with lg[2]:
                logo_scheme = st.selectbox(
                    "Colours", ["chemistry", "charge", "hydrophobicity", "skylign_protein"],
                    key=kept("logo_colours"))

            with st.spinner("Drawing the logo…"):
                img_logo, logo_matrix = png_logo(aln_seqs, aln_anns, logo_type,
                                                 int(logo_wrap), logo_scheme)
            st.image(img_logo, **FIT)
            st.caption("CDR bands refer to the first sequence submitted, mapped onto "
                       "alignment columns. Amino acids that never occur are dropped "
                       "from the matrix, so the colouring only shows residues that "
                       "are actually present.")
            st.download_button("Logo matrix (CSV)", logo_matrix.to_csv(),
                               file_name=f"logo_{logo_type}.csv", mime="text/csv")
            plt.close("all")

    # --- vs Reference ----------------------------------------------------------- #
    with tabs["vs Reference"]:
        st.markdown(
            "Which positions differ from a sequence you choose as the reference. "
            "Humanisation variants against the parent, a Sanger clone against the "
            "construct it should be, a panel against its ancestor, the same "
            "question each time.")
        if not heavy_only_notice("Reference comparison"):
            pass
        elif len(heavy_sequences) < 2 and not st.session_state.get("ref_paste", "").strip():
            st.info("Submit at least two sequences, or paste a reference below, to "
                    "compare against.")
            st.text_area("Reference sequence (optional)",
                         key=kept("ref_paste"), height=90,
                         placeholder="Paste the parent sequence here")
        else:
            ref_cols = st.columns([2, 1])
            with ref_cols[0]:
                ref_choice = st.selectbox(
                    "Reference", list(heavy_sequences) + [",  paste one , "],
                    key=kept("id_reference",
                             among=list(heavy_sequences) + [",  paste one , "]),
                    help="Everything else is compared against this sequence.")
            with ref_cols[1]:
                show_cdr_only = st.checkbox("CDR positions only",
                                            key=kept("id_cdr_only"))

            if ref_choice == ",  paste one , ":
                pasted = st.text_area("Reference sequence",
                                      key=kept("ref_paste"), height=90,
                                      placeholder="Paste the parent sequence here")
                ref_seq, ref_name = pasted.strip(), "pasted reference"
                others = dict(heavy_sequences)
            else:
                ref_seq, ref_name = heavy_sequences[ref_choice], ref_choice
                others = {k: v for k, v in heavy_sequences.items() if k != ref_choice}

            if not ref_seq:
                st.info("Paste a reference sequence to compare against.")
            elif not others:
                st.info("Nothing to compare, submit another sequence.")
            elif not anarci_status():
                # This view is the one place in the app with no fallback, and
                # it used to say so by letting the failure out: the reference
                # sequence is numbered outside the per-sequence `try` in
                # `compare_to_reference`, so a missing binary reached the page
                # as `Could not compare: [Errno 2] No such file or directory:
                # 'hmmscan'`. That is accurate and tells nobody what to
                # install, and it is exactly what someone following this app's
                # own advice gets: the privacy notice sends confidential work
                # to a local clone, `pip install -r requirements.txt` brings
                # in ANARCI, and HMMER is not a Python package.
                comp = None
                st.info(
                    "This view matches positions by **IMGT number**, which "
                    "needs ANARCI and the HMMER binary it calls: "
                    f"{anarci_requirement()}. Everywhere else the app falls "
                    "back to the regex anchors, but a position-by-position "
                    "comparison cannot: the anchors give CDR boundaries, not "
                    "a number for every residue. Install HMMER with "
                    "`apt-get install hmmer`, `brew install hmmer` or "
                    "`conda install -c bioconda hmmer`; the deployed app gets "
                    "it from `packages.txt`.", icon="📐")
            else:
                try:
                    comp = comparison_for(ref_seq, others, ref_name)
                except Exception as exc:
                    st.error(f"Could not compare: {exc}")
                    comp = None

                if comp:
                    for name, msg in comp["errors"].items():
                        st.warning(f"**{name}**, could not be numbered: {msg}")

                    st.dataframe(comp["summary"], hide_index=True, **FIT)
                    st.caption(
                        "Positions are matched by **IMGT number**, not by raw "
                        "alignment. A one-residue deletion in CDR3 is therefore "
                        "reported as one deletion rather than as every downstream "
                        "position having changed. Note that IMGT places insertions "
                        "at the centre of a loop, so adding a residue to CDR3 can "
                        "also shift a few neighbours, those show up as "
                        "substitutions alongside the insertion.")

                    diffs = comp["differences"]
                    if show_cdr_only and len(diffs):
                        diffs = diffs[diffs["in_CDR"]]

                    if not len(diffs):
                        st.success("No difference from the reference"
                                   + (" in the CDRs." if show_cdr_only else "."))
                    else:
                        st.image(png_differences(ref_seq, others, ref_name), **FIT)
                        st.dataframe(diffs, hide_index=True, **FIT)
                        st.download_button(
                            "Differences (CSV)", diffs.to_csv(index=False),
                            file_name=f"differences_vs_{ref_name}.csv",
                            mime="text/csv")
        plt.close("all")


    # --- Clonal families ------------------------------------------------------- #
    with tabs["Clonal families"]:
        st.markdown(
            "After a panning, the first question is not how good each clone is but "
            "**how many different clones you actually have**, a plate of picked "
            "colonies is routinely the same few lineages over and over. Grouping on "
            "CDR3 answers that, because CDR3 is what differs between independent "
            "lineages while the frameworks stay nearly constant.")

        if not heavy_only_notice("Clonal family grouping"):
            pass
        elif len(heavy_sequences) < 2:
            st.info("Submit at least two VHH sequences to group them into families.")
        elif not any((a.get("CDR3") or {}).get("seq")
                     for a in heavy_annotations.values()):
            st.warning("No CDR3 could be annotated, so there is nothing to group on.")
        else:
            fam_cols = st.columns([2, 1, 1])
            with fam_cols[0]:
                cutoff = st.slider(
                    "CDR3 identity threshold (%)", min_value=50, max_value=100,
                    step=1, key=kept("family_cutoff",
                                     int(vc.FAMILY_DEFAULTS["cutoff"])),
                    help="Two sequences at or above this identity belong to the same "
                         "family. 100% groups only strictly identical CDR3s.")
            with fam_cols[1]:
                linkage_method = st.selectbox(
                    "Linkage", ["complete", "average"],
                    key=kept("family_linkage", vc.FAMILY_DEFAULTS["linkage"]),
                    help="complete: every pair inside a family meets the threshold. "
                         "average: merges on the mean distance, more permissive, a "
                         "family may then contain pairs below the threshold.")
            with fam_cols[2]:
                same_length = st.checkbox(
                    "Same CDR3 length only",
                    key=kept("family_same_length",
                             bool(vc.FAMILY_DEFAULTS["require_same_length"])),
                    help="Forces CDR3s of different lengths apart whatever their "
                         "alignment. Off by default: a one-residue indel is a "
                         "plausible sibling, not a new lineage.")

            with st.spinner("Grouping…"):
                fam = families_for(heavy_sequences, heavy_annotations, float(cutoff),
                                   linkage_method, bool(same_length))

            # The reads behind each sequence and each family, when the input
            # carries the counts the Sanger screen writes. Added to the shown
            # and downloaded tables, not to the cached result.
            fam_table = sg.family_identical_reads(
                fam["families"], fam["assignment"], heavy_sequences,
                r.identical_reads)
            fam_assignment = sg.add_identical_reads(fam["assignment"],
                                                    r.identical_reads)
            n_seqs = len(fam["assignment"])
            n_fam = fam["n_families"]
            singletons = int((fam["families"]["n_sequences"] == 1).sum())
            head = st.columns(4)
            head[0].metric("Sequences grouped", n_seqs)
            head[1].metric("Families", n_fam)
            head[2].metric("Singletons", singletons)
            head[3].metric("Redundancy", f"{n_seqs / n_fam:.2f}" if n_fam else ", ",
                           help="Sequences per family. Above ~2 you are re-picking "
                                "the same lineages and could screen more colonies.")

            if fam["skipped"]:
                st.warning("Left out for want of an annotated CDR3: "
                           + ", ".join(fam["skipped"]))

            st.subheader("Families")
            st.dataframe(fam_table, hide_index=True, **FIT)
            if sg.READS_TAG in fam_table.columns:
                st.caption(
                    "`identical_reads` is how many Sanger reads gave the "
                    "family's proteins, each distinct protein counted once, "
                    "read from the reads the Sanger screen listed after each "
                    "name. It counts **reads, not clones**: a "
                    "clone sequenced from both ends is two reads. A family "
                    "with a member that carries no count has no total, "
                    "rather than a total that leaves that member out.")
            st.caption(
                "`min_identity` is the **worst** pair inside the family: with "
                "*complete* linkage it can never fall below your threshold, so a "
                "value under it means *average* linkage merged across it. "
                "`representative` is the family's most frequent CDR3, a reasonable "
                "default pick for the clone to carry forward.")

            img_dendro = png_family_dendrogram(heavy_sequences, heavy_annotations,
                                               float(cutoff),
                                               linkage_method, bool(same_length))
            if img_dendro:
                st.subheader("Dendrogram")
                st.image(img_dendro, **FIT)
                st.caption("The dashed line is your threshold; branches joining to "
                           "its right are separate families. Sequences with an "
                           "identical CDR3 join at exactly 100%: they are drawn as "
                           "a thick bar on that line, with a dot on each of them. "
                           "Move the slider and watch which groups merge, that is "
                           "the honest way to see how robust a family is.")
                data_download(
                    "The merges drawn",
                    linkage_table_for(heavy_sequences, heavy_annotations,
                                      float(cutoff), linkage_method,
                                      bool(same_length)),
                    "dendrogram_merges.csv", key="dl_dendrogram",
                    help="One row per join, in order: what merged with what, "
                         "and at what identity under this linkage. An "
                         "internal group is named by the step that made it.")

            st.subheader("Per-sequence assignment")
            st.dataframe(fam_assignment.assign(
                type=[type_of(x) for x in fam_assignment["name"]]),
                hide_index=True, **FIT)

            dl = st.columns(3)
            dl[0].download_button("Families (CSV)",
                                  fam_table.to_csv(index=False),
                                  file_name=f"families_{int(cutoff)}pct.csv",
                                  mime="text/csv")
            dl[1].download_button("Assignment (CSV)",
                                  fam_assignment.to_csv(index=False),
                                  file_name=f"family_assignment_{int(cutoff)}pct.csv",
                                  mime="text/csv")
            dl[2].download_button("CDR3 identity matrix (CSV)",
                                  fam["identity"].round(1).to_csv(),
                                  file_name="cdr3_identity_matrix.csv",
                                  mime="text/csv")
            _cdr3_identity_note("Alignment")

            # Every read of the run, back from the one entry per protein the
            # analysis holds, with the family of that protein. Only from the
            # names the Sanger screen wrote in the headers.
            reads_table = sg.family_reads(
                {n: v for n, v in r.read_names.items() if n in heavy_sequences},
                fam["assignment"], list(heavy_sequences))
            if len(reads_table):
                st.subheader("Every read, by protein and family")
                st.markdown(
                    "One row per Sanger read, with the protein it gave and that "
                    "protein's family at the threshold above. Reads with the "
                    "same `protein` gave exactly the same VHH; proteins with "
                    "the same `family` share a CDR3 lineage.")
                img_reads = png_family_reads(reads_table)
                if img_reads:
                    st.image(img_reads, **FIT)
                    st.caption(
                        "One row per distinct protein, named by the read that "
                        "stands for it in the analysis, with a bar as long as "
                        "its number of reads; the proteins of one family share "
                        "a band, named on the left with its reads in total. "
                        "Counts are reads, not clones: a clone read from both "
                        "ends is two reads.")
                st.dataframe(reads_table, hide_index=True, **FIT,
                             column_config={"reads_of_protein":
                                            st.column_config.NumberColumn(
                                                "Reads of this protein")})
                data_download("Every read", reads_table,
                              f"reads_by_family_{int(cutoff)}pct.csv",
                              key="dl_reads_by_family",
                              help="The table above, which is also what the "
                                   "figure is drawn from.")
                listed = set(reads_table["protein"])
                unnamed = [n for n in heavy_sequences if n not in listed]
                st.caption(
                    "Only reads that gave a VHH reach the analysis: a read "
                    "that failed in the Sanger screen (frameshift, no FR4, "
                    "no PelB) is in that screen's results table and not "
                    "here."
                    + (" Not listed, because their header names no reads: "
                       + ", ".join(unnamed) + "." if unnamed else ""))

            with st.expander("One representative per family, as FASTA"):
                reps = {r: heavy_sequences[r]
                        for r in fam["families"]["representative"]
                        if r in heavy_sequences}
                fasta = "".join(f">{k}\n{v}\n" for k, v in reps.items())
                st.code(fasta or ", ", language="text")
                st.download_button("Download representatives (FASTA)", fasta,
                                   file_name="family_representatives.fasta",
                                   mime="text/plain")
            plt.close("all")


def _repertoire(r: Run) -> None:
    """The repertoire family."""
    # One line each rather than one wrapped tuple: this is the whole of
    # what this family needs from the run, and it reads as a checklist.
    heavy_sequences = r.heavy_sequences
    heavy_annotations = r.heavy_annotations
    _vh_only = r._vh_only
    tabs = r.tabs
    heavy_only_notice = r.heavy_only_notice

    # --- Repertoire ------------------------------------------------------------- #
    with tabs["Repertoire"]:
        ref = repertoire_reference()
        prov = ref.get("provenance") or {}
        st.markdown(
            "Your sequences against the natural VHH repertoire, the same "
            "position-frequency matrix the synthetic generator samples from, used "
            "here the other way round.")
        st.caption(
            f"Reference: **{ref['source']}**, {ref['n_sequences']} unique VHH "
            f"sequences over {ref['n_positions']} IMGT positions, median support "
            f"{ref['median_support']} sequences per position"
            + (f". Newest sequence in the download it was built from: "
               f"{prov['latest_entry']}." if prov.get("latest_entry") else ".")
            + " These are nanobodies from patents and the literature, not a naive "
              "immune repertoire: they are biased towards what somebody thought "
              "worth publishing.")
        if not heavy_only_notice("Repertoire comparison"):
            pass
        else:
            if _vh_only:
                st.warning(
                    "The reference is a **VHH** repertoire. A conventional VH "
                    "compared against it will legitimately show its FR2 hallmark "
                    "positions as rare, that is the difference between a VH and a "
                    "VHH, not a defect in the sequence.", icon="🧬")

            rar, nat = st.tabs(["Unusual framework residues",
                                "Your set vs the natural repertoire"])

            with rar:
                st.markdown(
                    "Framework positions whose residue is rare in the reference. "
                    "Worth a second look: this is what catches a Sanger miscall, a "
                    "PCR error, or a construct that has drifted without anyone "
                    "noticing.")
                rc = st.columns(3)
                with rc[0]:
                    rare_thr = st.slider("Rare at or below", 0.001, 0.10,
                                         step=0.001, format="%.3f",
                                         key=kept(K_RARE_THRESHOLD,
                                                  float(rep.RARE_THRESHOLD)))
                with rc[1]:
                    # The slider ends at the best-supported position in the
                    # matrix, read from it rather than written here: a hand-set
                    # ceiling of 1900 was a copy of one matrix's maximum, and
                    # would silently cut the range short on a bigger reference.
                    min_sup = st.slider("Minimum support", 0,
                                        int(ref["max_support"]), step=50,
                                        key=kept(K_RARE_MIN_SUPPORT,
                                                 int(rep.MIN_SUPPORT),
                                                 follows=int(ref["max_support"])),
                                        help="Positions backed by fewer reference "
                                             "sequences than this are set aside "
                                             "rather than called rare.")
                with rc[2]:
                    rare_plot = st.checkbox(
                        "Plot each sequence",
                        key=kept("rare_plot", len(heavy_sequences) <= 4,
                                 follows=len(heavy_sequences) <= 4))

                summary, flagged = rarity_tables(heavy_sequences, float(rare_thr),
                                                 int(min_sup))
                st.dataframe(summary, hide_index=True, **FIT)
                st.caption(
                    "**Rare is not wrong.** A residue absent from the reference may "
                    "be a genuine novelty, a germline this set under-samples, or the "
                    "very mutation you selected for. Every call carries the number "
                    "of reference sequences behind it.")

                if len(flagged):
                    st.subheader("Flagged positions")
                    st.dataframe(flagged, hide_index=True, **FIT)
                    st.download_button("Unusual residues (CSV)",
                                       flagged.to_csv(index=False),
                                       file_name="unusual_framework_residues.csv",
                                       mime="text/csv")
                else:
                    # An empty `flagged` means either that nothing was rare or
                    # that nothing could be compared: `rarity_table` turns a
                    # failure per sequence into a row with `compared` 0 and the
                    # reason in `note`, and the commonest reason on a server is
                    # that ANARCI cannot number without HMMER. Saying "every
                    # position matches the natural repertoire" there reads as a
                    # clean bill of health for a comparison that never ran.
                    compared = (summary["compared"].sum()
                                if "compared" in summary else 0)
                    if compared:
                        st.success(
                            "No framework residue falls below the threshold, "
                            "every position matches the natural repertoire.")
                    else:
                        st.warning(
                            "Nothing was compared, so nothing is flagged. This "
                            "view needs IMGT numbering, which needs ANARCI and "
                            "HMMER; the `note` column of the table above gives "
                            "the reason for each sequence.", icon="⚠️")

                if rare_plot:
                    for name, seq in heavy_sequences.items():
                        try:
                            st.image(png_rarity(seq, name, float(rare_thr),
                                                int(min_sup)), **FIT)
                        except Exception as exc:
                            st.warning(f"**{name}**, {exc}")

            with nat:
                st.markdown(
                    "Where your set sits against the reference distribution. After "
                    "a panning this is what says whether the selection was biased, "
                    "towards long CDR3s, towards charged loops, and so on.")
                if not heavy_annotations:
                    st.info("Nothing annotated to compare.")
                else:
                    per_seq, distribution, composition = repertoire_stats(
                        heavy_sequences, heavy_annotations)
                    st.image(png_cdr_lengths(heavy_sequences, heavy_annotations), **FIT)
                    if len(heavy_sequences) >= rep.MIN_FOR_BARS:
                        st.caption(
                            "Grey is the natural repertoire, red your set, both as "
                            "fractions of their own total.")
                    else:
                        st.caption(
                            f"Grey is the natural repertoire; the red markers are "
                            f"your {len(heavy_sequences)} sequence(s). Below "
                            f"{rep.MIN_FOR_BARS} sequences they are drawn as markers "
                            "rather than bars, because a single sequence is 100% of "
                            "itself: its bar would reach 1.0 and flatten the "
                            "distribution it is meant to be compared against. The "
                            "grey figure next to each marker is how common that "
                            "length is among real VHHs.")

                    data_download("The distribution drawn", distribution,
                                  "cdr_length_distribution.csv",
                                  key="dl_cdr_dist",
                                  help="Your set and the reference repertoire, "
                                       "each as fractions of its own total, "
                                       "which is the figure above.")

                    context = rep.cdr_length_context(per_seq, distribution)
                    if len(context):
                        st.markdown("**Where each CDR length sits**")
                        st.dataframe(context, hide_index=True, **FIT,
                                     column_config={
                                         "reference_frequency":
                                             st.column_config.NumberColumn(
                                                 "Frequency in nature",
                                                 format="%.3f"),
                                         "percentile": st.column_config.NumberColumn(
                                             "Percentile", format="%.0f"),
                                         "natural_mode":
                                             st.column_config.NumberColumn(
                                                 "Most common length")})
                        st.caption(
                            "`Percentile` is where that length sits in the "
                            "reference: the natural VHHs with a shorter CDR of "
                            "that region, plus half of those with exactly this "
                            "one, because a length is a bin and not a point. "
                            "The verdict reads off that same number, unusual "
                            f"below the {rep.UNUSUAL_LOW_PERCENTILE:.0f}th or "
                            f"above the {rep.UNUSUAL_HIGH_PERCENTILE:.0f}th "
                            "percentile, and unusual is not wrong: a long CDR3 "
                            "is often exactly what you selected for.")
                        data_download("Where each length sits", context,
                                      "cdr_length_context.csv",
                                      key="dl_cdr_context")
                    st.dataframe(per_seq, hide_index=True, **FIT)
                    data_download("Your lengths, per sequence", per_seq,
                                  "cdr_lengths_per_sequence.csv",
                                  key="dl_cdr_per_seq")

                    st.subheader("Amino-acid composition")
                    regions = st.multiselect(
                        "Regions", ["FR1", "CDR1", "FR2", "CDR2", "FR3", "CDR3", "FR4"],
                        key=kept("rare_regions", ["CDR1", "CDR2", "CDR3"]))
                    if regions:
                        st.image(png_composition(heavy_sequences, heavy_annotations,
                                                 tuple(regions)), **FIT)
                        st.caption(
                            "Above the line: enriched in your set relative to the "
                            "natural repertoire. Below: depleted. The reference "
                            "composition is the position-frequency matrix averaged "
                            "over each region, weighted by support.")
                        shown = composition[composition["region"].isin(regions)]
                        st.dataframe(
                            shown.sort_values("delta", ascending=False),
                            hide_index=True, **FIT)
                        st.download_button("Composition (CSV)",
                                           composition.to_csv(index=False),
                                           file_name="composition_vs_repertoire.csv",
                                           mime="text/csv")
        plt.close("all")

    # --- Closest structure ------------------------------------------------- #
    with tabs["Closest structure"]:
        _closest_structure(r)


def _closest_structure(r: Run) -> None:
    """The nearest solved single domains, from the shipped SAbDab2 snapshot.

    Split out of `_repertoire` for the same reason `_clinical_context` is
    split out of `_risk`: its data comes from outside this app, and keeping
    the snapshot's date, its licence and the table that uses them in one
    function is what stops the caption drifting from the file.
    """
    heavy_sequences = r.heavy_sequences
    heavy_annotations = r.heavy_annotations
    heavy_only_notice = r.heavy_only_notice

    st.markdown(
        "Has anything like this already been solved? Each sequence is "
        "compared against a snapshot of **SAbDab2**, Oxford's structural "
        "antibody database, restricted to its single-domain entries. A hit "
        "gives you a template, and where the entry is a complex, an epitope "
        "somebody has already seen.")

    if not heavy_only_notice("The structure search"):
        return

    state = sabdab.staleness()
    (st.warning if state["stale"] else st.caption)(state["message"])

    controls = st.columns(3)
    top = controls[0].slider("Hits per sequence", 1, 20,
                             key=kept("sabdab_top", sabdab.DEFAULT_TOP))
    include_vnar = controls[1].checkbox(
        "Include shark VNAR entries", key=kept("sabdab_vnar"),
        help="VNARs are single domains but not VHHs. Off by default: a VNAR "
             "hit answers a question about a different molecule.")
    minimum = controls[2].slider("Minimum identity (%)", 0, 100,
                                 key=kept("sabdab_min", 0),
                                 help="Hide hits below this. Left at zero so "
                                      "that a sequence with no close relative "
                                      "shows its nearest anyway, which is "
                                      "itself the answer.")

    for name, seq in heavy_sequences.items():
        try:
            hits = sabdab_closest(seq, int(top), bool(include_vnar),
                                  heavy_annotations.get(name))
        except Exception as exc:                          # noqa: BLE001
            st.warning(f"**{name}**: the structure search failed: {exc}")
            continue

        if minimum:
            hits = hits[hits["identity"] >= float(minimum)]
        found = sabdab.summary(hits)

        if not len(hits):
            st.markdown(f"**{name}**")
            st.info("Nothing in the snapshot reaches that identity. Lower the "
                    "threshold to see the nearest entries anyway.")
            continue

        header = (f"**{name}**, closest {found['best']:.1f}% identity"
                  + (f", next {found['second']:.1f}%"
                     if found.get("second") is not None else ""))
        with st.expander(header, expanded=len(heavy_sequences) <= 3):
            shown = hits[["identity", "cdr3_identity", "type", "structures",
                          "n_structures", "best_resolution", "methods",
                          "species", "antigen_names", "antigen_types"]]
            st.dataframe(
                shown, hide_index=True, **FIT,
                column_config={
                    "identity": st.column_config.NumberColumn(
                        "Identity (%)", format="%.1f"),
                    "cdr3_identity": st.column_config.NumberColumn(
                        "CDR3 identity (%)", format="%.1f"),
                    "structures": st.column_config.TextColumn(
                        "PDB:chain", help="Best resolution first."),
                    "n_structures": st.column_config.NumberColumn("Entries"),
                    "best_resolution": st.column_config.NumberColumn(
                        "Resolution (A)", format="%.2f"),
                    "antigen_names": "Bound to"})

            st.caption(
                "**Read the CDR3 column first.** Two VHHs can sit at 90% over "
                "the framework and have CDR3 loops with nothing in common, "
                "which is exactly where a high overall identity misleads. The "
                "CDR3 column is empty when the query could not be annotated."
                + (f" The best hit is {found['spread']:.1f} points clear of "
                   f"the next one."
                   if found.get("spread") is not None else ""))

            st.download_button(
                "Hits (CSV)", hits.to_csv(index=False),
                file_name=f"closest_structures_{name}.csv", mime="text/csv",
                key=f"sabdab_dl_{name}")

    info = sabdab.meta()
    st.caption(
        f"Snapshot of {info.get('sequences', '?')} distinct single-domain "
        f"sequences, derived from SAbDab2's own export by "
        f"`tools/sabdab/build_index.py`. "
        f"**{info.get('licence', '')}** The live database, which is updated "
        f"weekly and has a sequence search of its own, is at "
        f"{info.get('source', '')}")


def _outputs(r: Run) -> None:
    """The outputs family."""
    # One line each rather than one wrapped tuple: this is the whole of
    # what this family needs from the run, and it reads as a checklist.
    sequences = r.sequences
    df = r.df
    annotations = r.annotations
    ph = r.ph
    window = r.window
    tabs = r.tabs
    chosen = r.chosen

    # --- DNA -------------------------------------------------------------------- #
    with tabs["DNA"]:
        st.markdown("Back-translation into DNA using *E. coli* preferred codons, with "
                    "cloning sites and long homopolymer runs removed.")

        col_a, col_b = st.columns([2, 1])
        with col_a:
            avoid = st.multiselect(
                "Restriction sites to avoid", sorted(vc.DEFAULT_AVOID_SITES),
                key=kept("bt_avoid", sorted(vc.DEFAULT_AVOID_SITES)),
                help="A codon creating one of these sites is swapped for a synonymous "
                     "one.")
        with col_b:
            add_stop = st.checkbox("Append a stop codon (TAA)",
                                   key=kept("bt_stop", True))
            gc_max = st.slider("Maximum GC fraction", 0.45, 0.70, step=0.01,
                               key=kept("bt_gc_max", 0.60))

        sites = {k: vc.DEFAULT_AVOID_SITES[k] for k in avoid}
        fasta_parts = []
        for name, seq in sequences.items():
            res = dna_for(seq, tuple(sorted(sites.items())), add_stop, gc_max)
            ok = vc.translate_dna(res["dna"]) == seq
            fasta_parts.append(f">{name}_optimized\n" +
                               "\n".join(res["dna"][i:i + 60]
                                         for i in range(0, len(res["dna"]), 60)))
            with st.container(border=True):
                st.markdown(f"**{name}**, {res['length_nt']} nt, "
                            f"GC {res['gc_percent']} %, "
                            f"{len(res['repairs'])} codon(s) swapped for sites, "
                            f"{res['gc_swaps']} for GC balance")
                if not ok:
                    st.error("Round-trip check failed, do not order this sequence.")
                if res["remaining_issues"]:
                    st.warning("Could not remove: " + ", ".join(res["remaining_issues"]))
                st.code(res["dna"], language="text")
                if res["repairs"]:
                    with st.expander(f"{len(res['repairs'])} codon swap(s)"):
                        st.dataframe(pd.DataFrame(res["repairs"]), hide_index=True, **FIT)

        st.download_button("Download DNA (FASTA)", "\n".join(fasta_parts) + "\n",
                           file_name="vhh_optimized_dna.fasta", mime="text/plain",
                           type="primary")
        st.caption(
            "Every output is verified by translating it back and comparing to the input. "
            "This optimiser maximises codon frequency, balances GC and removes "
            "cloning-unfriendly motifs, it does not model mRNA secondary structure near "
            "the ribosome binding site, codon-pair bias or tRNA availability. Run the "
            "sequence through your synthesis vendor's checker before ordering.")
        dna_out = st.columns(2)
        with dna_out[0]:
            st.button("🧬 Use these in the cloning section", key="to_cloning", **FIT,
                      on_click=go_to, args=("cloning",))
        with dna_out[1]:
            if st.button("🔧 Send to gene diagnosis", key="to_genes", **FIT,
                         help="Run these sequences through the frame, rare-codon and "
                              "GC checks, and get synonymous swaps where GC runs "
                              "high."):
                st.session_state["pending_gene_dna"] = "\n".join(fasta_parts) + "\n"
                go_to("genes")
                st.rerun()

    # --- Constructs ------------------------------------------------------------- #
    with tabs["Constructs"]:
        st.markdown(
            "Assemble a VHH into the construct you will actually order, monovalent, "
            "bivalent or biparatopic, with a linker and tags, and get the mass, pI "
            "and DNA of the finished protein rather than of the bare domain.")
        st.warning(ctm.VERIFY_NOTICE, icon="⚠️")

        fmt_cols = st.columns([1, 1, 1])
        with fmt_cols[0]:
            fmt = st.selectbox("Format", list(ctm.FORMATS), key=kept("ctor_format"),
                               help="\n\n".join(f"**{k}**, {v['note']}"
                                                 for k, v in ctm.FORMATS.items()))
        n_needed = ctm.FORMATS[fmt]["n_vhh"]
        with fmt_cols[1]:
            first = st.selectbox("VHH", list(sequences),
                                 key=kept("ctor_first", among=list(sequences)))
        second = None
        if n_needed == 2:
            with fmt_cols[2]:
                if fmt == "bivalent":
                    st.caption("Bivalent uses the same VHH twice.")
                    second = first
                else:
                    second = st.selectbox(
                        "Second VHH", list(sequences),
                        key=kept("ctor_second",
                                 list(sequences)[min(1, len(sequences) - 1)],
                                 among=list(sequences)))
                    if second == first:
                        st.caption("Two copies of the same VHH is a bivalent "
                                   "construct, not a biparatopic one.")

        lk_cols = st.columns([1, 1])
        with lk_cols[0]:
            linker_name = st.selectbox(
                "Linker between VHHs", list(ctm.LINKERS),
                key=kept("ctor_linker", "(GGGGS)3"),
                disabled=n_needed == 1)
            st.caption(ctm.LINKERS[linker_name]["note"])
        with lk_cols[1]:
            tag_linker = st.text_input(
                "Linker before each tag", key=kept("ctor_tag_linker", "GS"),
                help="Leave empty to fuse tags directly. Two or three residues is "
                     "usual and often just the cloning scar.")

        tag_cols = st.columns(2)
        with tag_cols[0]:
            n_tag_names = st.multiselect(
                "N-terminal tags",
                [k for k, v in ctm.TAGS.items() if v["ends"] in ("N", "both")],
                key=kept("ctor_n_tags"),
                help="Applied in the order you pick them, reading N to C.")
        with tag_cols[1]:
            c_tag_names = st.multiselect(
                "C-terminal tags",
                [k for k, v in ctm.TAGS.items() if v["ends"] in ("C", "both")],
                key=kept("ctor_c_tags", ["His6"]))

        with st.expander("Custom pieces, SpyTag2/3, a camelid hinge, anything else"):
            st.markdown(
                "Two things are deliberately missing from the tag list above: "
                "**SpyTag2 and SpyTag3**, and the **camelid hinges**. Only the "
                "original SpyTag is included. Writing the others from memory would "
                "risk handing you a sequence that is one residue wrong, which you "
                "would discover only after the gene arrived, so paste the exact "
                "sequence from your own construct here instead.")
            cu = st.columns(2)
            custom_n = cu[0].text_input("Custom N-terminal peptide",
                                        key=kept("ctor_custom_n", ""))
            custom_n_label = cu[0].text_input(
                "Its label", key=kept("ctor_custom_n_label", "custom-N"))
            custom_c = cu[1].text_input("Custom C-terminal peptide",
                                        key=kept("ctor_custom_c", ""))
            custom_c_label = cu[1].text_input(
                "Its label", key=kept("ctor_custom_c_label", "custom-C"))

        chosen = [(first, sequences[first])]
        if n_needed == 2 and second:
            chosen.append((second, sequences[second]))

        n_tags = [(k, ctm.TAGS[k]["seq"]) for k in n_tag_names]
        c_tags = [(k, ctm.TAGS[k]["seq"]) for k in c_tag_names]
        if custom_n.strip():
            n_tags.append((custom_n_label or "custom-N", custom_n))
        if custom_c.strip():
            c_tags.append((custom_c_label or "custom-C", custom_c))

        try:
            built = ctm.build_construct(
                chosen, linker=ctm.LINKERS[linker_name]["seq"] if n_needed == 2 else "",
                n_tags=n_tags, c_tags=c_tags, tag_linker=tag_linker, ph=ph)
        except Exception as exc:
            st.error(f"Could not assemble the construct: {exc}")
            built = None

        if built:
            for w in built["warnings"][1:]:        # [0] is the verify notice, shown above
                st.warning(w, icon="⚠️")

            st.image(png_construct(built, f"{first}, {fmt}"), **FIT)

            props = built["properties"].iloc[0]
            base = built["per_vhh"].iloc[0]
            pm = st.columns(4)
            pm[0].metric("Length", f"{built['length']} aa",
                         delta=f"{built['length'] - int(base['length']):+d} vs the VHH")
            pm[1].metric("Mass", f"{props['mw_da']:.2f} Da",
                         delta=f"{props['mw_da'] - base['mw_da']:+.2f} Da")
            pm[2].metric("pI", f"{props['pI']:.2f}",
                         delta=f"{props['pI'] - base['pI']:+.2f}")
            pm[3].metric("A280 (1 mg/mL)", f"{props['A280_0.1pct']:.3f}",
                         help="Divide a measured A280 by this to get mg/mL, the "
                              "number changes with the tags, which is exactly why "
                              "you want it for the construct and not the bare VHH.")

            st.markdown("**Segments**")
            st.dataframe(built["segments"], hide_index=True, **FIT)

            st.markdown("**Full properties**")
            st.dataframe(built["properties"], hide_index=True, **FIT)
            data_download("Construct properties", built["properties"],
                          "construct_properties.csv", key="dl_construct_props")

            st.markdown("**Protein sequence**")
            st.code(built["sequence"], language="text")

            with st.expander("Codon-optimised DNA for the whole construct"):
                avoid_ct = st.multiselect(
                    "Restriction sites to avoid", sorted(vc.DEFAULT_AVOID_SITES),
                    key=kept("ctor_avoid", sorted(vc.DEFAULT_AVOID_SITES)))
                stop_ct = st.checkbox("Append a stop codon (TAA)",
                                      key=kept("ctor_stop", True))
                dna_ct = ctm.construct_dna(built, avoid=set(avoid_ct),
                                           add_stop=bool(stop_ct))
                if dna_ct["back_translation_ok"]:
                    st.success("Round trip verified: translating this DNA gives back "
                               "the construct exactly.")
                else:
                    st.error("The DNA does not translate back to the construct, do "
                             "not order this. Please report it.")
                st.code(dna_ct["dna"], language="text")
                st.download_button(
                    "Construct DNA (FASTA)",
                    f">{first}_{fmt}\n{dna_ct['dna']}\n",
                    file_name=f"{first}_{fmt}.fasta", mime="text/plain")

            dlc = st.columns(2)
            dlc[0].download_button(
                "Construct protein (FASTA)",
                f">{first}_{fmt}\n{built['sequence']}\n",
                file_name=f"{first}_{fmt}_protein.fasta", mime="text/plain")
            dlc[1].download_button(
                "Segments (CSV)", built["segments"].to_csv(index=False),
                file_name=f"{first}_{fmt}_segments.csv", mime="text/csv")
        plt.close("all")


    # --- Download -------------------------------------------------------------- #
    with tabs["Download"]:
        st.markdown("Export the full results table, including every region sequence, "
                    "custom feature and flag.")
        st.download_button("Results (CSV)", df.to_csv(index=False),
                           file_name="vhh_results.csv", mime="text/csv", type="primary")
        st.download_button("Secondary structure (PNG)", png_secondary_structure(df),
                           file_name="secondary_structure.png", mime="image/png")
        st.download_button("Charge (PNG)", png_charge(df, sequences, ph),
                           file_name="charge.png", mime="image/png")
        if len(sequences) <= PROFILES_COMBINED_MAX:
            st.download_button("Profiles (PNG)",
                               png_profiles(sequences, annotations, window),
                               file_name="profiles.png", mime="image/png")
        else:
            st.download_button("Profiles, one PNG per sequence (ZIP)",
                               profiles_zip(sequences, annotations, window),
                               file_name="profiles.zip", mime="application/zip")
            st.caption(f"Above {PROFILES_COMBINED_MAX} sequences the profiles are "
                       "exported one image per sequence rather than as one tall "
                       "figure, which the server would not have the memory to draw.")

        st.divider()
        st.markdown("### Full PDF report")
        st.markdown("Everything in one document: properties, developability flags, "
                    "regions, hallmarks, germline, liabilities and all figures. Building "
                    "it takes a few seconds, so it is generated on demand.")

        include_cf = st.checkbox(
            "Include the per-sequence secondary-structure plots",
            key=kept("report_cf", len(sequences) <= 6,
                     follows=len(sequences) <= 6),
            help="One extra page per sequence. With many sequences this is most of the "
                 "file size and most of the build time.")

        if st.button("Build PDF report", type="secondary"):
            # The displayed plots are cached as PNG bytes, so the report rebuilds real
            # figure objects, only when the button is pressed.
            figures = {
                "Secondary structure composition": vc.plot_secondary_structure(df),
                "Charge": vc.plot_charge(df, sequences, ph=ph),
            }
            # Same rule as the PNG download: one tall figure for a small set,
            # one figure per sequence above PROFILES_COMBINED_MAX.
            if len(sequences) <= PROFILES_COMBINED_MAX:
                figures["Charge and hydropathy profiles"] = vc.plot_profiles(
                    sequences, annotations, window=window)
            else:
                for p_name, p_seq in sequences.items():
                    figures[f"Charge and hydropathy profile, {p_name}"] = \
                        vc.plot_profiles({p_name: p_seq},
                                         {p_name: annotations[p_name]}
                                         if p_name in annotations else None,
                                         window=window)
            if include_cf:
                # The window set by the slider in Plots, which lives in another
                # function: read it from the session rather than by name.
                cf_window = st.session_state.get(
                    "cf_window", vc.DEFAULTS["chou_fasman_window"])
                for cf_name, cf_seq in sequences.items():
                    figures[f"Predicted secondary structure, {cf_name}"] = \
                        vc.plot_chou_fasman(cf_seq, cf_name, window=cf_window,
                                            annotation=annotations.get(cf_name))
            if len(sequences) >= 2:
                try:
                    with tempfile.TemporaryDirectory() as tmp:
                        fig_msa_pdf, _ = vc.plot_msa(sequences, annotations, workdir=tmp)
                    figures["Multiple sequence alignment"] = fig_msa_pdf
                    figures["Pairwise identity"] = vc.plot_identity(
                        vc.identity_matrix(sequences), "Full-length identity (%)")
                    mat3 = vc.identity_matrix(sequences, annotations, region="CDR3")
                    if len(mat3) >= 2:
                        figures["CDR3 identity"] = vc.plot_identity(mat3,
                                                                    "CDR3 identity (%)")
                except Exception as exc:
                    st.warning(f"Alignment figures skipped: {exc}")

            with st.spinner("Building the report…"):
                with tempfile.TemporaryDirectory() as tmp:
                    pdf_path = vc.build_pdf_report(
                        f"{tmp}/vhh_report.pdf", df, sequences, annotations,
                        figures=figures, ph=ph, version=VERSION, author=AUTHOR,
                        app_name=APP_NAME)
                    st.session_state["pdf_bytes"] = pdf_path.read_bytes()
            plt.close("all")

        if st.session_state.get("pdf_bytes"):
            st.download_button("Download report (PDF)", st.session_state["pdf_bytes"],
                               file_name="vhh_report.pdf", mime="application/pdf",
                               type="primary")
        usage_prompt("Sequence analysis, Download")

        st.divider()
        st.dataframe(df.drop(columns=["sequence"]), hide_index=True, **FIT)

    # --- Session ---------------------------------------------------------------- #
    with tabs["Session"]:
        _session(r)


def _annotator_used(sequences: dict, method: str) -> str:
    """Which annotator actually ran, not which one was asked for.

    Under "auto" the setting says nothing: ANARCI runs if it is installed
    beside the app and the regex anchors run if it is not, and the same file
    reopened on another machine can therefore be annotated differently. The
    answer comes from annotating one sequence, through the same cached call
    the screen already made, so this costs nothing on a rerun.

    With no sequence to annotate there is nothing to report, and reporting the
    setting instead would be exactly the substitution this function exists to
    avoid.
    """
    if not sequences:
        return ""
    first = next(iter(sequences.values()))
    try:
        _annotation, used = annotation_for(first, method)
    except Exception:
        # Strict "anarci" with ANARCI missing raises, and the screen has
        # already said so where it matters.
        return ""
    return used


def _session(r: Run) -> None:
    """The session file and the methods paragraph: this run, written down."""
    sequences = r.sequences
    ph = r.ph
    window = r.window
    method = r.method

    st.markdown(
        "The app keeps nothing, which means an analysis cannot be looked up "
        "later and a figure in a manuscript rests on a page nobody can "
        "rebuild. A session file is the fix that does not need a database: "
        "the sequences and the settings in one small file, which this screen "
        "reads back.")

    used = _annotator_used(sequences, method)
    record = ses.session_record(
        sequences, ph=ph, window=window, method=method, method_used=used,
        version=VERSION, release=RELEASE, build=BUILD, code=CODE,
        runtime=runtime_versions(), descriptions=r.descriptions)

    st.subheader("Save this run")
    st.caption(
        f"{len(sequences)} sequence{'s' if len(sequences) != 1 else ''}, "
        f"pH {ph:g}, a {window}-residue window, and "
        + (f"the CDR annotation **{method}** resolved to **{used}**."
           if used and method == "auto"
           else f"the CDR annotation set to **{method}**."
           if not used else f"**{used}** as the annotator."))
    st.download_button(
        "⬇️ Download the session (JSON)",
        json.dumps(record, indent=1, ensure_ascii=False),
        file_name="vhh_session.json", mime="application/json", key="ses_out",
        **FIT)
    st.caption(
        "It holds the question, not the answer: the sequences and the "
        "settings, and no computed value. Reopening it recomputes everything "
        "with whatever version is running then, and the version that wrote it "
        "is in the file, so a run that disagrees with the original is visible "
        "instead of being papered over. Your sequences are in this file, so "
        "it is as confidential as they are.")

    st.divider()
    st.subheader("Reopen a session")
    _restore()

    st.divider()
    st.subheader("Material and methods")
    st.caption(
        "Assembled from the same record, so every sentence names a setting "
        "that was actually used. Check it, then paste it: it describes this "
        "run and nothing else, and the sequence names are deliberately left "
        "out.")
    paragraph = ses.methods_paragraph(record, app_name=APP_NAME, doi=DOI,
                                      repo_url=REPO_URL)
    st.code(paragraph, language=None)
    st.download_button(
        "⬇️ Download the paragraph (TXT)", paragraph,
        file_name="vhh_methods.txt", mime="text/plain", key="ses_methods",
        **FIT)
    st.caption(
        "It covers the characterisation and the annotation, which is what a "
        "session records. It says nothing about the bench calculators, a "
        "cloning design or a structure, because this file cannot vouch for "
        "those. To cite the exact code rather than the latest release, use "
        "the version DOI of the release you ran, from its Zenodo record.")
    usage_prompt("Sequence analysis, Session")


def _restore() -> None:
    """Put a saved session back on the screen.

    The sequences go into the analysis text area and the three settings into
    the sidebar widgets, both through `pending_` keys that `app.py` moves into
    place before any widget is drawn: a widget's state cannot be written once
    the widget exists, and the sidebar is drawn before this screen.

    A file is applied once. The digest guard is the same one the batch record
    reload uses, and for the same reason: without it, every rerun would
    overwrite whatever the user had changed since loading.
    """
    upload = st.file_uploader("Session file (JSON)", type=["json"],
                              key="ses_in", label_visibility="collapsed")
    if upload is None:
        return

    raw = upload.getvalue()
    digest = hashlib.sha256(raw).hexdigest()
    if st.session_state.get("ses_digest") == digest:
        st.caption("Loaded. The sequences and the settings are as the file "
                   "left them; press **Analyze** to recompute.")
        return

    try:
        loaded = ses.session_inputs(json.loads(raw.decode("utf-8")))
    except (ValueError, UnicodeDecodeError) as exc:
        st.error(f"That is not a session file this app can read: {exc}")
        return
    except json.JSONDecodeError as exc:
        st.error(f"That file is not valid JSON: {exc}")
        return

    if not loaded["sequences"]:
        st.warning(
            "That session carries no sequence, so there is nothing to put "
            "back in the box. Its settings are still in the file if you want "
            "to set them by hand.")
        return

    st.session_state["pending_seq_text"] = ses.fasta(
        loaded["sequences"], descriptions=loaded["descriptions"])
    st.session_state["pending_set_ph"] = float(loaded["ph"])
    st.session_state["pending_set_window"] = int(loaded["window"])
    # The method is only restored if this machine can honour it. A file asking
    # for strict ANARCI on a server without HMMER would otherwise be put in a
    # selectbox that does not offer it, which is a crash rather than a
    # fallback. Said out loud, because an annotation method that silently
    # changed is exactly what makes two runs disagree.
    wanted = loaded["method"]
    if wanted == "anarci" and not anarci_status():
        st.warning(
            "That session was run with ANARCI set explicitly, and "
            f"{anarci_requirement()}. The sequences and the other settings "
            "are restored; the annotation method is left as it is, so the "
            "CDR boundaries here will not match that run.")
    else:
        st.session_state["pending_set_method"] = wanted
    if loaded["created_with"] and loaded["created_with"] != VERSION:
        st.info(
            f"That session was written with {loaded['created_with']}, and "
            f"this app is {VERSION}. Nothing was carried over except the "
            f"sequences and the settings, so what you get now is this "
            f"version's reading of them.")
    st.session_state["ses_digest"] = digest
    st.rerun()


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
        # Clicking the button moves focus out of the text area, which is what commits
        # what was just typed, the same thing ⌘/Ctrl + Enter does, without the
        # keyboard shortcut nobody discovers on their own.
        st.button("Analyze", type="primary", **FIT)
        st.caption("Click Analyze, or press ⌘ + Enter (Ctrl + Enter on Windows/Linux).")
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

    if not text.strip():
        st.info("Paste sequences above, upload a FASTA file, load the example, generate "
                "synthetic ones, or extract them from .ab1 chromatograms in the "
                "sequencing section.")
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
