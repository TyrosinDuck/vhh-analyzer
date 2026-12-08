"""
sections.analysis.outputs_family - the Outputs family: DNA, constructs,
downloads, and the session file with its restore.
"""

from __future__ import annotations

import hashlib
import json

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

import constructs as ctm
import session as ses
import vhh_core as vc
from compute import (annotations, dna_for, png_charge, png_construct,
                     png_profiles, png_secondary_structure,
                     PROFILES_COMBINED_MAX, profiles_zip, tempfile)
from shell import (anarci_requirement, anarci_status, APP_NAME, AUTHOR, BUILD,
                   CODE, data_download, DOI, FIT, go_to, kept, RELEASE,
                   REPO_URL, runtime_versions, send_to_analysis,
                   usage_prompt, VERSION)

from ._shared import _annotator_used, Run

__version__ = "2026.12.08b"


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

    send_to_analysis(ses.fasta(
        loaded["sequences"], descriptions=loaded["descriptions"]))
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
