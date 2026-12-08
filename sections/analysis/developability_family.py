"""
sections.analysis.developability_family - the Developability family:
liabilities, aggregation, clinical context, polyreactivity, plastic
resemblance.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

import specificity as sp
import tnp
import vhh_core as vc
from compute import (aggregation_for, annotations, disulfides_for,
                     liabilities_for, liability_matrix_for, png_aggregation,
                     png_liability_map, png_liability_profile, proteases_for,
                     repairs_for, specificity_for, specificity_reference,
                     tnp_profile_for)
from shell import anarci_requirement, data_download, FIT, kept

from ._shared import (_annotator_used, K_ADDED_MOTIFS, K_AGG_THRESHOLD,
                      K_AGG_WINDOW, per_sequence, Run)

__version__ = "2026.12.08a"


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
        for name in per_sequence(list(sequences), "liab_detail_pick"):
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
            for name in per_sequence(list(sequences), "prot_detail_pick"):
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
