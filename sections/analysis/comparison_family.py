"""
sections.analysis.comparison_family - the Comparison family: alignment,
differences from a reference, clonal families.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import streamlit as st

import sanger as sg
import vhh_core as vc
from compute import (annotations, cdr3_identity_example, comparison_for,
                     families_for, identity_for, linkage_table_for,
                     png_differences, png_family_dendrogram, png_family_reads,
                     png_identity, png_logo, png_msa)
from shell import anarci_requirement, anarci_status, data_download, FIT, kept

from ._shared import Run

__version__ = "2026.12.08a"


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
            head[3].metric("Redundancy", f"{n_seqs / n_fam:.2f}" if n_fam else "n/a",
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
                st.code(fasta or "(empty)", language="text")
                st.download_button("Download representatives (FASTA)", fasta,
                                   file_name="family_representatives.fasta",
                                   mime="text/plain")
            plt.close("all")
