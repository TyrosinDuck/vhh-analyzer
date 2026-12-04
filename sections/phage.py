"""
sections.phage - the phage stocks that go into each round of panning.

Moved out of Batch & QC, where the titre was the only view that needed no
sequence. The screen draws; the arithmetic, and the constants with their
sources, live in `bench.py`, unchanged by the move. The widget keys keep their
``ph_`` prefix, so nothing typed before the move is lost within a session.
"""

from __future__ import annotations

import tempfile
from datetime import date
from pathlib import Path

import pandas as pd
import streamlit as st

import bench as bn
from shell import AUTHOR, DOI, FIT, SECTIONS, VERSION, Settings, kept, view_bar

__version__ = "2026.12.04a"

V_TITRE = "🧪 Titre"
V_ENRICHMENT = "📈 Enrichment"
V_REPORT = "📄 Campaign report"
VIEWS = [V_TITRE, V_ENRICHMENT, V_REPORT]

# The columns of the rounds table, named once: the screen writes them into the
# editor and reads the edited table back by them, and a literal in both places
# is the same string kept in two lists.
C_ROUND = "Round"
C_PLUS = "Colonies +"
C_PLUS_DIL = "Dilution +"
C_MINUS = "Colonies -"
C_MINUS_DIL = "Dilution -"
COLUMNS = [C_ROUND, C_PLUS, C_PLUS_DIL, C_MINUS, C_MINUS_DIL]

# How the dilution column is read. The exponent is first and is the default:
# it is what is written on the plate, and the factor is what the arithmetic
# needs, so defaulting to the factor invites the exponent to be typed into it.
D_POWER = "n of 10^-n (3 = 10^-3)"
D_FACTOR = "the factor (1000 = 10^-3)"
DILUTION_MODES = [D_POWER, D_FACTOR]


def render(settings: Settings) -> None:
    """Draw the Phage & panning screen (key "phage").

    The router gives every screen the same argument. This one reads
    none of it: see `shell.Settings` for why that is cheaper than a
    second list of the screens.
    """
    icon, label, *_ = SECTIONS["phage"]
    st.title(f"{icon} {label}")
    st.markdown(
        "The phage stocks that go into each round of panning, and what comes "
        "back out of a round. Nothing here needs a sequence: the purified "
        "protein at the end of a campaign is the business of Batch & QC.")

    view = view_bar("View", VIEWS, kept("phage_view"))
    st.divider()
    if view == V_ENRICHMENT:
        _enrichment()
    elif view == V_REPORT:
        _report()
    else:
        _titre()
    st.divider()
    st.caption(
        "Arithmetic on the readings and counts you supply. Constants that "
        "have a source cite it and can be edited. Nothing here predicts how "
        "many phage infect, bind or come back from a round.")


def _titre() -> None:
    st.subheader("Titre of a phage stock from its A260")
    st.markdown(
        "An absorbance at 260 nm turns into particles per millilitre, and "
        "that decides how much stock goes into the next round of panning.")

    read = st.columns(2)
    with read[0]:
        a260 = st.number_input("A260 measured", 0.0, 100.0, step=0.001,
                               format="%.3f", key=kept("ph_a260", 0.459))
    with read[1]:
        dilution = st.number_input(
            "Dilution factor", 1.0, 1e6, step=1.0, key=kept("ph_dil", 100.0),
            help="How many times the stock was diluted to make the "
                 "measurement. 1 for a neat sample.")

    # Glycerol is asked for as the two volumes rather than as a factor,
    # because the factor is the part that is easy to get backwards. Measuring
    # the phage and then adding glycerol to it means the tube you pipette from
    # is more dilute than what you measured, so the correction is below 1; a
    # field that refused anything below 1 was asking for the number the wrong
    # way round.
    glycerol_modes = ["No glycerol", "From the volumes", "Known factor"]
    mode = st.radio("Glycerol", glycerol_modes, horizontal=True, key=kept("ph_glymode"),
                    label_visibility="collapsed")
    glycerol = 1.0
    if mode == glycerol_modes[1]:
        volumes = st.columns(3)
        with volumes[0]:
            v_phage = st.number_input("Phage volume (uL)", 0.1, 1e6, step=1.0,
                                      key=kept("ph_vphage", 500.0))
        with volumes[1]:
            v_glycerol = st.number_input("Glycerol added (uL)", 0.0, 1e6, step=0.1,
                                         key=kept("ph_vgly", 55.5))
        glycerol = v_phage / (v_phage + v_glycerol)
        with volumes[2]:
            st.write("")
            st.info(f"Factor **{glycerol:.4f}**")
        st.caption(
            f"The absorbance was read on the phage before the glycerol went "
            f"in, so the tube you now pipette from is "
            f"{1 / glycerol:.3f} times more dilute than what you measured. If "
            f"you read the absorbance *after* mixing, the glycerol is already "
            f"in the reading and the factor is 1.")
    elif mode == glycerol_modes[2]:
        glycerol = st.number_input(
            "Glycerol factor", 0.01, 100.0, step=0.01, format="%.4f",
            key=kept("ph_gly", 0.9),
            help="Below 1 when glycerol was added after the reading, which "
                 "dilutes the tube you pipette from. Above 1 when the stock "
                 "was already in glycerol and you are correcting back to it.")

    with st.expander("The two constants, and why they disagree"):
        st.markdown(f"""
There are two ways to turn an absorbance into a titre, and on the same
reading they differ by more than two orders of magnitude. Both are shown
below rather than one being picked for you.

**The empirical route** multiplies the absorbance by a number measured
directly: a titration in which an A260 of 1 corresponded to
{bn.PHAGE_EMPIRICAL_PER_A260:.1e} particles per millilitre. It is a
correspondence observed for a particular preparation on a particular
instrument, not a physical constant, which is why it is editable here.

**The optical route** works the absorbance out from the ssDNA the particle
contains,

    virions/mL = (A269 - A320) x {bn.PHAGE_OPTICAL_CONSTANT:.0e} / (bases in the genome)

in the form in which it circulates. This app reads at 260 nm rather than 269
and subtracts no A320 scatter, which costs some accuracy but not an order of
magnitude. The relation is often attributed to Day; that attribution has not
been confirmed against any primary source, so it is not made here, and where
the constant comes from is not established. The arithmetic is standard and
reproducible, which is why this route is shown beside the empirical one
rather than behind it.

A gap this size between them is not rounding. It means one of the two is not
describing your stock: most often the empirical factor was established on a
different preparation, or the reading has a large scattering contribution
that the genome calculation has no way to know about. **Use the one you can
defend, and say which in the notebook.** A plaque or colony titration settles
it outright, and is the only one of the three that counts particles that
actually infect.
""")

    fine = st.columns(2)
    with fine[0]:
        per_a260 = st.number_input(
            "Empirical constant (particles/mL per A260)",
            1e6, 1e18, format="%.3e",
            key=kept("ph_const", float(bn.PHAGE_EMPIRICAL_PER_A260)))
    with fine[1]:
        bases = st.number_input(
            "Genome length (bases)", 100, 100_000, step=1,
            key=kept("ph_bases", bn.PHAGE_GENOME_BASES),
            help="M13mp18 is 7249. A phagemid carrying an insert is a "
                 "different length, which is why this is not fixed.")

    try:
        out = bn.phage_titre(a260, dilution=dilution, glycerol_factor=glycerol,
                             per_a260=per_a260, genome_bases=int(bases))
    except ValueError as exc:
        st.error(str(exc))
        return

    st.divider()
    shown = st.columns(3)
    shown[0].metric("Empirical", f"{out['empirical_per_ml']:.2e} /mL",
                    help="Absorbance x dilution x glycerol x the constant "
                         "above.")
    shown[1].metric("From the genome", f"{out['optical_per_ml']:.2e} /mL",
                    help="The optical route, from the genome length above. "
                         "Its constant has no confirmed primary source: see "
                         "the note above and the provenance register.")
    shown[2].metric("Corrected A260", f"{out['a260_corrected']:.1f}",
                    help="What the undiluted stock would read, if it could be "
                         "read undiluted.")

    ratio = out["ratio"]
    if ratio and (ratio > 3 or ratio < 1 / 3):
        st.warning(
            f"The two estimates differ by a factor of "
            f"{max(ratio, 1 / ratio):.0f}. See the note above: pick the one "
            f"you can defend and record which.")

    st.divider()
    st.subheader("How much to take")
    want = st.columns(2)
    with want[0]:
        basis = st.radio("Titre to use", ["Empirical", "From the genome"],
                         horizontal=True, key=kept("ph_basis"))
    titre = (out["empirical_per_ml"] if basis == "Empirical"
             else out["optical_per_ml"])
    with want[1]:
        target = st.number_input("Particles wanted", 1e6, 1e18,
                                 format="%.3e", key=kept("ph_target", 1e11),
                                 help="The input for one round on a solid "
                                      "phase. The liquid-phase volume beside "
                                      "it is twice this.")
    if titre <= 0:
        st.info("Give an absorbance above zero.")
        return

    # Two formats, one titre. A solid-phase round takes the input as given; a
    # liquid-phase round is run with twice as many particles, because the
    # antigen is in solution and the capture step loses more of them. Showing
    # one and leaving the reader to double it is how a round gets set up with
    # half the phage it should have had.
    plans = {"Solid phase (adsorbed)": bn.phage_aliquot(titre, target),
             "Liquid phase": bn.phage_aliquot(
                 titre, target * bn.LIQUID_PANNING_FACTOR)}
    shown = st.columns(2)
    for column, (label, plan) in zip(shown, plans.items()):
        with column:
            st.success(f"**{plan['volume_ul']:.1f} uL** of stock\n\n{label}")
            if plan["note"]:
                st.caption(plan["note"])
    st.caption(
        f"Liquid phase is {bn.LIQUID_PANNING_FACTOR:g}x the solid-phase input, "
        f"which is a protocol convention and not something this app derives. "
        f"Change the target above if yours differs.")


# --------------------------------------------------------------------------
def _enrichment() -> None:
    st.subheader("Enrichment, round by round")
    st.markdown(
        "After a round, the eluted phage are titrated on the plate panned on "
        "the antigen (**+**) and on the negative control without it (**-**). "
        "For each plate give the colonies counted and the dilution it was "
        "counted at. The enrichment is the + output divided by the - output.")

    # Asked for rather than fixed in a help text. A plate is labelled with
    # its exponent and the arithmetic needs the factor, so typing 3 where
    # 1000 was meant is the natural mistake, and it does not fail: it
    # silently answers with the wrong order of magnitude.
    head = st.columns([3, 2])
    with head[0]:
        as_power = st.radio(
            "The dilution column holds", DILUTION_MODES, horizontal=True,
            key=kept("en_dilution_mode")) == D_POWER
    with head[1]:
        plated = st.number_input(
            "Volume plated per plate (uL)", 0.0, 1e4, step=10.0,
            key=kept("en_plated", 100.0),
            help="The same volume on the + and the - plate. The enrichment "
                 "is a ratio and does not need it; given, the outputs are "
                 "also shown as cfu/mL. Set it to 0 to leave it out.")

    # The number columns are float rather than object: a column of None
    # objects is drawn with "None" written in every empty cell, which reads
    # as a value rather than as a cell waiting for one.
    empty = pd.Series([float("nan")] * 3, dtype="float64")
    blank = pd.DataFrame({
        C_ROUND: [f"R{i}" for i in (1, 2, 3)],
        C_PLUS: empty, C_PLUS_DIL: empty,
        C_MINUS: empty, C_MINUS_DIL: empty,
    })
    counts = st.column_config.NumberColumn(
        min_value=0, step=1, format="%d",
        help="Colonies counted on that plate.")
    dilutions = (
        st.column_config.NumberColumn(
            min_value=0.0, step=1.0, format="%.0f",
            help="n of the 10^-n the plate was counted at: 3 for 10^-3, "
                 "0 for neat.")
        if as_power else
        st.column_config.NumberColumn(
            min_value=1.0, step=10.0, format="%.0f",
            help="How many times the eluate was diluted: 1000 for 10^-3, "
                 "1 for neat."))
    edited = st.data_editor(
        blank, key="en_rounds", num_rows="dynamic", hide_index=True, **FIT,
        column_config={
            C_ROUND: st.column_config.TextColumn(width="small"),
            C_PLUS: counts, C_PLUS_DIL: dilutions,
            C_MINUS: counts, C_MINUS_DIL: dilutions,
        })

    rows, skipped, suspicious = [], 0, []
    for _index, row in edited.iterrows():
        values = [row[C_PLUS], row[C_PLUS_DIL], row[C_MINUS], row[C_MINUS_DIL]]
        if any(pd.isna(value) for value in values):
            # A row left half-filled is not a round with zeros in it: an
            # uncounted plate and a plate with no colony are different
            # results, and only the second is a number.
            if not all(pd.isna(value) for value in values):
                skipped += 1
            continue
        try:
            out = bn.panning_enrichment(
                float(row[C_PLUS]),
                bn.dilution_factor(float(row[C_PLUS_DIL]), as_power),
                float(row[C_MINUS]),
                bn.dilution_factor(float(row[C_MINUS_DIL]), as_power),
                plated or None)
        except ValueError as exc:
            st.error(f"**{row[C_ROUND]}**: {exc}.")
            continue
        if not as_power:
            suspicious += [float(row[column]) for column in
                           (C_PLUS_DIL, C_MINUS_DIL)
                           if 1 < float(row[column])
                           < bn.DILUTION_LOOKS_LIKE_EXPONENT]
        rows.append((str(row[C_ROUND]), out))

    if suspicious:
        st.warning(
            f"A dilution of {min(suspicious):g} is being read as "
            f"{min(suspicious):g}-fold, not as 10^-{min(suspicious):g}. If "
            f"you are writing the exponent from the plate, switch the choice "
            f"above to **{D_POWER}**. A 1:{min(suspicious):g} dilution is a "
            f"real thing, so this is only a warning.", icon="⚠️")
    if skipped:
        st.caption(f"{skipped} row(s) left out: a round needs all four "
                   f"numbers. A plate with no colony counted is 0; a plate "
                   f"not counted is empty, and the two are not the same.")
    if not rows:
        st.info("Give a round its four numbers to see its enrichment.")
        return

    unit = "cfu/mL" if plated else "colonies x dilution"
    table = pd.DataFrame([{
        C_ROUND: name,
        f"+ output ({unit})": f"{out['plus_output']:.2e}",
        f"- output ({unit})": f"{out['minus_output']:.2e}",
        "Enrichment (+/-)": ("not defined" if out["enrichment"] is None
                             else f"{out['enrichment']:,.0f}".replace(",", " ")
                             if out["enrichment"] >= 10
                             else f"{out['enrichment']:.2f}"),
        "Counting error": ("" if out["relative_uncertainty"] is None
                           else f"±{out['relative_uncertainty'] * 100:.0f}%"),
    } for name, out in rows])
    st.dataframe(table, hide_index=True, **FIT)

    for name, out in rows:
        if out["note"]:
            st.warning(f"**{name}**: {out['note']}.")

    defined = [(name, out) for name, out in rows
               if out["enrichment"] is not None]
    if len(defined) > 1:
        first, last = defined[0], defined[-1]
        if first[1]["enrichment"] > 0:
            change = last[1]["enrichment"] / first[1]["enrichment"]
            st.caption(
                f"{last[0]} over {first[0]}: the enrichment "
                f"{'rose' if change >= 1 else 'fell'} "
                f"{max(change, 1 / change) if change else 0:.1f}-fold. That "
                f"is a comparison of two ratios, not a selection having "
                f"worked: a clone that grows better also enriches.")

    st.download_button("Download the table (CSV)",
                       table.to_csv(index=False).encode(), mime="text/csv",
                       file_name="panning_enrichment.csv", key="en_csv")

    st.caption(
        "The ratio is arithmetic on your counts. The counting error is the "
        "Poisson floor of the two counts alone, sqrt(1/N+ + 1/N-): pipetting "
        "and the dilution series add to it, and nothing here knows by how "
        "much. A ratio from plates counted at very different dilutions, or "
        "with fewer than about 30 colonies, carries more error than the "
        "figure shown. What the number cannot say is *why* the output grew: "
        "a background binder of the plastic, and a clone that simply grows "
        "faster, both enrich. Sequencing the output is what settles it.")


def _report() -> None:
    """The page that leaves with a selection, as the batch sheet leaves with
    a tube."""
    st.subheader("Campaign report")
    st.markdown(
        "What the batch sheet is to a purified tube, this is to a selection: "
        "one page for a campaign, with what was written down, what was "
        "counted and what was computed from the counts kept apart. It is the "
        "sheet that goes to whoever asked for the selection.")
    st.info(
        "**Not evidence that the selection worked.** It carries no binding "
        "data, no sequences and no decision about which clones to take "
        "forward. A rising enrichment is a rising ratio and nothing more.",
        icon="📄")

    written = {}
    pairs = st.columns(2)
    for position, (key, label, default, hint) in enumerate(bn.CAMPAIGN_FIELDS):
        if key == "notes":
            continue
        with pairs[position % 2]:
            value = (date.today().isoformat() if key == "started" else default)
            written[key] = st.text_input(label, key=kept(f"cr_{key}", value),
                                         help=hint or None)
    written["notes"] = st.text_area("Notes", key=kept("cr_notes"), height=70)

    st.markdown("**The rounds**")
    st.caption(
        "The same four numbers per round as the Enrichment view, plus the "
        "titre that went in when you have it. A round left uncounted stays "
        "on the sheet and out of the ratios: a round that happened is part of "
        "the record, and an uncounted plate is not a plate with no colony.")

    as_power = st.radio(
        "The dilution column holds", DILUTION_MODES, horizontal=True,
        key=kept("cr_dilution_mode")) == D_POWER

    empty = pd.Series([float("nan")] * 3, dtype="float64")
    blank = pd.DataFrame({
        C_ROUND: [f"R{i}" for i in (1, 2, 3)],
        "Input titre (/mL)": empty,
        C_PLUS: empty, C_PLUS_DIL: empty,
        C_MINUS: empty, C_MINUS_DIL: empty,
    })
    counts = st.column_config.NumberColumn(min_value=0, step=1, format="%d")
    dilutions = st.column_config.NumberColumn(
        min_value=0.0, step=1.0, format="%.0f",
        help=("n of the 10^-n the plate was counted at" if as_power
              else "how many times the eluate was diluted"))
    edited = st.data_editor(
        blank, key="cr_rounds", num_rows="dynamic", hide_index=True, **FIT,
        column_config={
            C_ROUND: st.column_config.TextColumn(width="small"),
            "Input titre (/mL)": st.column_config.NumberColumn(
                min_value=0.0, format="%.3g",
                help="A reading, from the Titre view or your own. Optional."),
            C_PLUS: counts, C_PLUS_DIL: dilutions,
            C_MINUS: counts, C_MINUS_DIL: dilutions,
        })

    rounds = []
    for _index, row in edited.iterrows():
        counted = [row[C_PLUS], row[C_PLUS_DIL], row[C_MINUS], row[C_MINUS_DIL]]
        entry = {"round": row[C_ROUND],
                 "input_titre": (None if pd.isna(row["Input titre (/mL)"])
                                 else float(row["Input titre (/mL)"]))}
        if not any(pd.isna(value) for value in counted):
            entry.update(
                plus_colonies=float(row[C_PLUS]),
                plus_dilution=bn.dilution_factor(float(row[C_PLUS_DIL]),
                                                 as_power),
                minus_colonies=float(row[C_MINUS]),
                minus_dilution=bn.dilution_factor(float(row[C_MINUS_DIL]),
                                                  as_power))
        if entry["round"] or entry["input_titre"] or "plus_colonies" in entry:
            rounds.append(entry)

    if not rounds:
        st.info("Give at least one round a label or a count.")
        return

    try:
        sheet = bn.campaign_sheet(rounds, fields=written)
    except ValueError as exc:
        st.error(f"That campaign could not be assembled: {exc}")
        return

    blocks = st.columns(2)
    with blocks[0]:
        st.markdown("**Counted**")
        st.caption("Counts and readings. No ratio here.")
        if sheet["measured"]:
            st.dataframe(pd.DataFrame(sheet["measured"], columns=["", "value"]),
                         hide_index=True, **FIT)
        else:
            st.caption("Nothing counted yet.")
    with blocks[1]:
        st.markdown("**Derived from the counts**")
        st.caption("Ratios, and what they rest on.")
        if sheet["derived"]:
            st.dataframe(pd.DataFrame(sheet["derived"], columns=["", "value"]),
                         hide_index=True, **FIT)
        else:
            st.caption("Nothing to derive yet.")

    for note in sheet["derivation_notes"]:
        st.caption(note)

    # Every round, including those neither block above can show. A round with
    # no counts contributes nothing to either, so it used to disappear from
    # the screen entirely, along with the per-round note telling you what to
    # do about it.
    if sheet.get("rounds"):
        st.markdown("**Every round**")
        st.caption(
            "Counted or not. A round that happened is part of the record "
            "even when it contributes no ratio.")
        st.dataframe(
            pd.DataFrame([{
                "Round": entry.get("round") or "unnamed",
                "Colonies + / -": (
                    "not counted"
                    if entry.get("plus_colonies") is None
                    or entry.get("minus_colonies") is None
                    else f"{entry['plus_colonies']:g} / "
                         f"{entry['minus_colonies']:g}"),
                "Enrichment": ("-" if entry.get("enrichment") is None
                               else f"{entry['enrichment']:.3g}"),
                "Note": entry.get("note") or "",
            } for entry in sheet["rounds"]]),
            hide_index=True, **FIT)

    with tempfile.TemporaryDirectory() as folder:
        pdf = Path(folder) / "campaign.pdf"
        try:
            bn.build_campaign_pdf(pdf, sheet, version=VERSION, author=AUTHOR,
                                  doi=DOI)
        except Exception as exc:
            st.error(f"The report could not be built: {exc}")
            return
        stamp = (written.get("campaign") or "campaign").replace(" ", "_")
        st.download_button(
            "📄 Download the campaign report (PDF)", pdf.read_bytes(),
            file_name=f"campaign_{stamp}.pdf", mime="application/pdf",
            key="cr_pdf", **FIT)
