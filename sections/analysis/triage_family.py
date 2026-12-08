"""
sections.analysis.triage_family - the Triage family: the table and Compare.
"""

from __future__ import annotations

import pandas as pd
import streamlit as st

import ranking as rk
import sanger as sg
import triage as tg
from compute import (annotations, comparison_for_set, png_pareto,
                     png_rank_heatmap, triage_for)
from shell import data_download, FIT, kept

from ._shared import _annotator_used, detail_settings, labelled, Run

__version__ = "2026.12.08a"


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
        st.dataframe(view[keep], hide_index=True, **FIT,
                     column_config=labelled(view[keep], tg.COLUMN_LABELS))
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
                st.dataframe(flags, hide_index=True, **FIT,
                             column_config=labelled(flags, tg.COLUMN_LABELS))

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
