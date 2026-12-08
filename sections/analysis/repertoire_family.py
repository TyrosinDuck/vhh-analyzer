"""
sections.analysis.repertoire_family - the Repertoire family: the
natural VHH repertoire and the closest solved structures.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import streamlit as st

import repertoire as rep
import sabdab
from compute import (png_cdr_lengths, png_composition, png_rarity,
                     rarity_tables, repertoire_reference, repertoire_stats,
                     sabdab_closest)
from shell import data_download, FIT, kept

from ._shared import K_RARE_MIN_SUPPORT, K_RARE_THRESHOLD, labelled, Run

__version__ = "2026.12.08a"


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
    with tabs["Natural VHHs"]:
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
                st.dataframe(summary, hide_index=True, **FIT,
                             column_config=labelled(summary, rep.RARITY_LABELS))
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
