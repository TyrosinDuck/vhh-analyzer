"""
sections.analysis.identity_family - the Identity family: properties,
plots, CDR / framework, hallmarks and germline.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st

import vhh_core as vc
from compute import (annotations, charge_curves_for, chou_fasman_table_for,
                     germline_data, hallmark_data, humanness_for, png_charge,
                     png_chou_fasman, png_profile_one, png_secondary_structure,
                     profile_table_for)
from shell import data_download, FIT, kept

from ._shared import Run

__version__ = "2026.12.08a"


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
