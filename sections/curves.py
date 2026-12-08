"""
sections.curves - spectra from instrument exports, side by side.

A section of the Analytics group: what comes off an instrument after the tube has
been measured. Four views, a UV absorbance spectrum, a far-UV CD spectrum,
a thermal melt followed by CD and a custom fit of any x, y data to a model
of a fixed list, each taking one file or several, drawn together and read into one table,
each spectrum in its own colour in both. Every file is read the way
`curves.prepare` decides, which the screen shows and lets the reader
overrule, because the same number is written ``0.25`` or ``0,25`` depending
on a setting nobody remembers changing. The algorithms live in `curves.py`,
importable from a notebook, and the cached calls in `compute.py`; this
screen draws.

The views planned beside these (a growth curve, BLI kinetics) are not drawn until they exist, since a view that says "coming
soon" is a promise the app cannot keep in its own interface.
"""

from __future__ import annotations

from pathlib import PurePath

import io
import zipfile

import numpy as np
import pandas as pd
import streamlit as st

import curves as cvs
import demo
from compute import (curves_cd_extrema, curves_fit_model, curves_info,
                     curves_melt, curves_prepare, curves_xy, png_cd,
                     png_fits, png_melt, png_spectra)
from shell import (FIT, SECTIONS, Settings, data_download, go_to, kept,
                   usage_prompt, view_bar)

__version__ = "2026.12.08a"

V_UV = "🌈 UV absorbance"
V_CD = "🌀 CD spectrum"
V_MELT = "🌡️ Thermal melt (CD)"
V_FIT = "📐 Custom fit"
VIEWS = [V_UV, V_CD, V_MELT, V_FIT]

# The choices of the reading panel, derived from `curves` so that a separator
# added there is offered here. The empty string means "detect".
SEPARATOR_LABELS = {"": "Detect", **{char: name.capitalize()
                                     for name, char in cvs.SEPARATORS.items()}}
DECIMAL_LABELS = {"": "Detect", **{char: name.capitalize()
                                   for name, char in cvs.DECIMALS.items()}}
ENCODING_LABELS = {"": "Detect", **cvs.ENCODINGS}

TEXT_TYPES = ["csv", "txt", "tsv", "dat", "asc"]

# Settings an example sets when it is loaded, so that it opens on what it is
# there to show.
EXAMPLE_SETTINGS = {"fit": {"fit_models": ["hyperbola", "hill"],
                            "fit_pool": True}}


def render(settings: Settings) -> None:
    """Draw the Curves & spectra screen (key "curves").

    Reads none of the settings: an instrument export carries no sequence.
    See `shell.Settings` for why the argument is taken anyway.
    """
    icon, label, *_ = SECTIONS["curves"]
    st.title(f"{icon} {label}")
    st.markdown(
        "Spectra exported as text, one file or several side by side, each "
        "spectrum in its own colour on the figure and in the table. Every "
        "file is read the way the app detects, which it tells you, and "
        "which you can change: the same number is written `0.25` or `0,25` "
        "depending on a setting.")
    view = view_bar("View", VIEWS, kept("curves_view"))
    st.divider()
    if view == V_CD:
        _cd()
    elif view == V_MELT:
        _melt()
    elif view == V_FIT:
        _fit()
    else:
        _uv()


# --------------------------------------------------------------------------- #
# Shared: several files in, read and told
# --------------------------------------------------------------------------- #

def _labels(names: list[str]) -> list[str]:
    """Each file's name without its extension, made unique."""
    out = []
    for name in names:
        label, n = PurePath(name).stem or name, 2
        base = label
        while label in out:
            label, n = f"{base} ({n})", n + 1
        out.append(label)
    return out


def _files(prefix: str, label: str, help: str,
           example: str | None = None) -> list[tuple]:
    """An uploader for several files whose files outlive a visit elsewhere.

    Streamlit forgets an uploader's files once its screen is left, so they
    are kept as (name, bytes) in the session, in the server's memory and
    nowhere else, until the reader replaces or forgets them. Returns
    (label, name, prepared, data) for every file that could be read, after
    saying on the screen what was decided about each, and why any was not.
    """
    key, held_key = f"{prefix}_in", f"{prefix}_in_held"
    example_key = f"{prefix}_in_example"

    def remember() -> None:
        uploads = st.session_state.get(key) or []
        st.session_state.pop(example_key, None)
        if uploads:
            st.session_state[held_key] = [(u.name, u.getvalue())
                                          for u in uploads]
        else:
            st.session_state.pop(held_key, None)

    def load_example() -> None:
        st.session_state[held_key] = demo.curves_example_files(example)
        st.session_state[example_key] = True
        # The fit example is a saturation series in duplicate: shown with
        # the two models it is meant to compare, its replicates pooled,
        # rather than with the straight line every fit opens on.
        st.session_state.update(EXAMPLE_SETTINGS.get(example, {}))

    def forget() -> None:
        st.session_state.pop(held_key, None)
        st.session_state.pop(example_key, None)

    st.file_uploader(label, type=TEXT_TYPES, key=key,
                     accept_multiple_files=True, on_change=remember,
                     help=help)
    held = st.session_state.get(held_key) or []
    if example and not held:
        st.button("Load the example files", key=f"{prefix}_in_load_example",
                  on_click=load_example,
                  help="Simulated files in the layout of real exports, to "
                       "see what the view does before using your own.")
    if held and st.session_state.get(example_key):
        note, button = st.columns([5, 1])
        note.info("Example files loaded. " + demo.CURVES_NOTE)
        button.button("Clear the example", key=f"{prefix}_in_forget",
                      on_click=forget)
        archive = io.BytesIO()
        with zipfile.ZipFile(archive, "w") as bundle:
            for name, payload in held:
                bundle.writestr(name, payload)
            bundle.writestr("README.txt", demo.CURVES_NOTE + "\n")
        st.download_button("The example files (.zip)", archive.getvalue(),
                           file_name=f"curves_{example}_examples.zip",
                           mime="application/zip",
                           key=f"{prefix}_in_example_zip")
    elif held and not st.session_state.get(key):
        note, button = st.columns([5, 1])
        note.info(f"{len(held)} file(s) still loaded from earlier in this "
                  "session. Upload others to replace them.")
        button.button("Forget these files", key=f"{prefix}_in_forget",
                      on_click=forget)
    if not held:
        return []

    names = [name for name, _ in held]
    separator, decimal, encoding = _reading_options(prefix)
    read_rows, tables = [], []
    for (name, payload), label in zip(held, _labels(names)):
        try:
            prepared = curves_prepare(payload, separator, decimal, encoding)
            data, told = curves_xy(payload, separator, decimal, encoding)
        except cvs.CurvesError as exc:
            st.error(f"{name}: not read. {exc}")
            continue
        read_rows.append(_how_read(name, prepared, told))
        tables.append((label, name, prepared, data))
    if tables:
        with st.expander("How each file was read", expanded=False):
            st.dataframe(pd.DataFrame(read_rows), hide_index=True, **FIT)
            pick = st.selectbox("Show the first lines of",
                                [name for _, name, _, _ in tables],
                                key=kept(f"{prefix}_preview", among=names))
            prepared = next(p for _, n, p, _ in tables if n == pick)
            st.code("\n".join(prepared.lines[:12]), language=None)
        st.caption("If a number looks a thousand times too large or a "
                   "column is missing, change the reading under *How the "
                   "files are read*; *How each file was read* says what was "
                   "detected for each.")
    return tables


def _held(prefix: str) -> list[tuple]:
    """The (name, bytes) of a view's kept files."""
    return st.session_state.get(f"{prefix}_in_held") or []


def _reading_choice(prefix: str) -> tuple[str, str, str]:
    """The reading choices `_reading_options` drew for this view."""
    return tuple(st.session_state.get(f"{prefix}_{part}", "")
                 for part in ("sep", "dec", "enc"))


def _reading_options(prefix: str) -> tuple[str, str, str]:
    """The three reading choices, applied to every file of the view.
    Detect, the default, decides for each file on its own."""
    with st.expander("How the files are read: separator, decimal mark, "
                     "encoding"):
        st.caption("Applied to every file. Left on Detect, each file is "
                   "read the way its own content suggests, so exports of "
                   "two instruments can be loaded together.")
        cols = st.columns(3)
        separator = cols[0].selectbox(
            "Field separator", list(SEPARATOR_LABELS),
            format_func=SEPARATOR_LABELS.get, key=kept(f"{prefix}_sep", ""))
        decimal = cols[1].selectbox(
            "Decimal mark", list(DECIMAL_LABELS),
            format_func=DECIMAL_LABELS.get, key=kept(f"{prefix}_dec", ""))
        encoding = cols[2].selectbox(
            "Encoding", list(ENCODING_LABELS),
            format_func=ENCODING_LABELS.get, key=kept(f"{prefix}_enc", ""),
            help="Detect tries UTF-8, then Windows-1252. A file written on "
                 "a Mac by older software may be Mac Roman, which no "
                 "program can tell from Windows-1252 by the bytes: if a "
                 "degree sign or an accent reads wrong, choose it here.")
    return separator, decimal, encoding


def _how_read(name: str, prepared, told: str) -> dict:
    def say(field: str, value: str) -> str:
        return value + (" (detected)" if field in prepared.detected else "")

    return {
        "file": name,
        "encoding": say("encoding", cvs.ENCODINGS.get(prepared.encoding,
                                                      prepared.encoding)),
        "separator": say("separator", SEPARATOR_LABELS.get(
            prepared.separator, repr(prepared.separator)).lower()),
        "decimal mark": say("decimal", DECIMAL_LABELS.get(
            prepared.decimal, prepared.decimal).lower()),
        "layout": "Jasco" if cvs.detect_format(prepared) == "jasco"
        else "table",
        "lines read": told,
    }


def _coloured(table: pd.DataFrame, colours: dict, drop: list[str],
              name: str = "spectrum"):
    """The table with each spectrum's name on the colour of its line.

    The file column is left out on the screen, where the spectrum's name
    already is the file's, and kept in the download, which may be read
    away from the files.
    """
    shown = table.drop(columns=[c for c in drop + ["file"]
                                if c in table.columns])
    # Per column: whole nanometres as written, temperatures to a hundredth
    # of a degree, everything else to four decimals. One call: a second
    # `format` with no column of its own reset the precision of all of them.
    formats = {c: "{:g}" for c in ("wavelength_nm", "distance_nm")
               if c in shown.columns}
    formats.update({c: "{:.2f}" for c in shown.columns
                    if c.startswith(("Tm", "T at"))})
    # Fitted parameters span decades (a Km of 1e-9 M, a rate of 1e3 per s):
    # four significant figures, never four decimals that print 0.0000.
    formats.update({c: "{:.4g}" for c in ("estimate", "low", "high", "R2",
                                          "AICc") if c in shown.columns})
    numeric = shown.select_dtypes("float").columns
    formats.update({c: "{:.4f}" for c in numeric if c not in formats})
    return (shown.style.apply(lambda col: [
        f"background-color: {colours[v]}; color: white" for v in col],
        subset=[name]).format(formats, na_rep=""))


def _png(png: bytes, file_name: str, key: str) -> None:
    st.image(png, **FIT)
    st.download_button("Figure (PNG)", png, file_name=file_name,
                       mime="image/png", key=key)


def _style_note(count: int) -> str:
    return ("Each spectrum's name is coloured as its line on the figure"
            + (", and past ten spectra the colours come round again with a "
               "dashed then a dotted line, named in the *line* column"
               if count > 10 else "") + ".")


# --------------------------------------------------------------------------- #
# UV absorbance
# --------------------------------------------------------------------------- #

def _uv() -> None:
    st.subheader("UV absorbance")
    st.markdown(
        f"A{cvs.NUCLEIC_NM}, A{cvs.PROTEIN_NM}, the reading at a scatter "
        f"wavelength and the A{cvs.PROTEIN_NM}/A{cvs.NUCLEIC_NM} ratio, from "
        "spectra exported as text: Specord exports, or any table with the "
        "wavelength in one column and absorbance beside it. These are "
        "**measured** values. No concentration is computed here: that needs "
        "an extinction coefficient, and **Batch & QC > Quantify** does it "
        "from the A280, saying where the coefficient comes from.")
    st.button("Open Batch & QC", key="curves_to_bench", on_click=go_to,
              args=("bench",))
    tables = _files("abs", "Absorbance exports, one or several",
                    "Text exported by the spectrophotometer software. "
                    "Several files are drawn together, each in its own "
                    "colour, and read into one table.", example="uv")
    if not tables:
        st.info("No spectrum yet. Upload one export, or several to compare "
                "them.")
        return
    spectra = _uv_columns(tables)
    if not spectra:
        st.info("Choose at least one absorbance column.")
        return

    settings = st.columns(2)
    scatter = settings[0].number_input(
        "Scatter wavelength (nm)", 0.0, 2000.0, step=1.0,
        key=kept("abs_scatter", float(cvs.SCATTER_NM)),
        help="Where absorbance is read as light scattering. The "
             "laboratory's default; protocols also use 320, 330 or 340 nm, "
             "further from the tail of tryptophan absorption.")
    threshold = settings[1].number_input(
        f"A{cvs.PROTEIN_NM}/A{cvs.NUCLEIC_NM} convention", 0.0, 10.0,
        step=0.05, key=kept("abs_ratio_min", cvs.PURITY_RATIO_MIN),
        help="A laboratory convention with no source found. The ratio a "
             "pure protein reaches depends on its tryptophan and tyrosine "
             "content: a protein poor in both sits lower while clean.")

    rows = []
    for index, (label, name, wl, a) in enumerate(spectra):
        style = cvs.spectrum_style(index)
        summary = cvs.absorbance_summary(wl, a, scatter_nm=scatter,
                                         ratio_min=threshold)
        rows.append({"spectrum": label, "colour": style["colour"],
                     "line": style["line"], "file": name, **summary})
    table = pd.DataFrame(rows)
    scatter_label = f"A{scatter:g}"

    if len(rows) == 1:
        row = rows[0]
        cards = st.columns(5)
        cards[0].metric(f"A{cvs.NUCLEIC_NM}", f"{row['A260']:.4f}")
        cards[1].metric(f"A{cvs.PROTEIN_NM}", f"{row['A280']:.4f}")
        cards[2].metric(scatter_label, f"{row[scatter_label]:.4f}")
        cards[3].metric("A280/A260", f"{row['A280/A260']:.3f}")
        cards[4].metric("A280/A260, scatter removed",
                        f"{row['A280/A260, scatter removed']:.3f}")

    _png(png_spectra(tuple((label, tuple(wl), tuple(a))
                           for label, _name, wl, a in spectra), scatter),
         "absorbance_spectra.png", "abs_png")
    colours = dict(zip(table["spectrum"], table["colour"]))
    st.dataframe(_coloured(table, colours,
                           ["colour"] + ([] if len(rows) > 10 else ["line"])),
                 hide_index=True, **FIT)
    st.caption(
        _style_note(len(rows)) + " Two ratios, and the app does not choose "
        "between them: taking the scatter reading off both terms is right "
        "when the baseline is lifted by turbidity, and wrong when the "
        "protein still absorbs at the scatter wavelength.")
    data_download("Readings", table, "absorbance_readings.csv",
                  key="abs_dl_readings")
    long = pd.concat([pd.DataFrame({"spectrum": label, "file": name,
                                    "wavelength_nm": list(wl),
                                    "absorbance": list(a)})
                      for label, name, wl, a in spectra], ignore_index=True)
    data_download("Spectra, every point", long, "absorbance_spectra.csv",
                  key="abs_dl_data")

    missing = [r["spectrum"] for r in rows
               if any(r[f"{w} from"] != "read"
                      for w in ("A260", "A280", scatter_label))]
    if missing:
        st.warning("A wavelength was not in the spectrum and was "
                   "interpolated or is missing, for: " + ", ".join(missing)
                   + ". The *from* columns of the table say which.")
    below = [r["spectrum"] for r in rows
             if r["against the convention"].startswith("below")]
    if below:
        st.info(f"A280/A260 under the laboratory's convention of "
                f"{threshold:g}: {', '.join(below)}. Worth a look, not a "
                "verdict: nucleic acid raises A260, and so does nothing at "
                "all in a protein poor in tryptophan and tyrosine.")
    usage_prompt("Curves & spectra")


def _uv_columns(tables) -> list[tuple]:
    """Wavelength and absorbance columns, per file.

    By default the first column and the second. A file with more columns
    gets a choice; several absorbance columns of one file are several
    spectra, named after the file and the column.
    """
    spectra = []
    with st.expander("Columns of each file", expanded=False):
        if all(len(t[3].columns) == 2 for t in tables):
            st.caption("Every file has two columns: the first is read as "
                       "the wavelength, the second as the absorbance.")
        for label, name, _prepared, data in tables:
            columns = list(data.columns)
            if len(columns) < 2:
                continue
            if len(columns) == 2:
                x_col, y_cols = columns[0], [columns[1]]
            else:
                pick = st.columns([1, 2])
                x_col = pick[0].selectbox(
                    f"{name}: wavelength", columns,
                    key=kept(f"abs_x::{name}", among=columns))
                others = [c for c in columns if c != x_col]
                y_cols = pick[1].multiselect(
                    f"{name}: absorbance", others,
                    key=kept(f"abs_y::{name}", others[:1], among=others))
            for column in y_cols:
                spectra.append((label if len(y_cols) == 1
                                else f"{label} · {column}", name,
                                data[x_col].to_numpy(float),
                                data[column].to_numpy(float)))
    for _label, name, _prepared, data in tables:
        if len(data.columns) < 2:
            st.error(f"{name}: a single column of numbers; a spectrum needs "
                     "the wavelength and the absorbance.")
    return spectra


# --------------------------------------------------------------------------- #
# CD spectrum
# --------------------------------------------------------------------------- #

NO_HT = "(none)"


def _cd() -> None:
    st.subheader("CD spectrum")
    st.markdown(
        "The maxima and minima of far-UV CD spectra, each set beside the "
        "nearest band of the same sign among those of reference secondary "
        "structures. The extrema are **measured**: positions read off your "
        "spectrum. The bands are **published**, and how near an extremum "
        "sits to one is a hint about structure, not a measurement of it, "
        "and not a deconvolution: estimating fractions of helix and sheet "
        "needs reference sets, which BeStSel or DichroWeb provide.")
    tables = _files("cd", "CD exports, one or several",
                    "Text exported by the CD software, such as a Jasco "
                    "Spectra Manager CSV. Several files are drawn together, "
                    "each in its own colour, and read into one table.",
                    example="cd")
    if not tables:
        st.info("No CD spectrum yet. Upload one export, or several to "
                "compare them.")
        return
    spectra, unit = _cd_columns(tables)
    if not spectra:
        return

    settings = st.columns(2)
    ht_max = settings[0].number_input(
        "Leave out points where HT exceeds (V)", min_value=0.0, step=10.0,
        key=kept("cd_ht_max", None), placeholder="no limit",
        help="Where the detector voltage climbs, at the short wavelengths, "
             "the CD signal stops being reliable. The voltage is drawn under "
             "the spectra; the limit depends on the instrument and the "
             "sample, so none is set for you.")
    prominence = settings[1].slider(
        "Smallest extremum listed (fraction of the spectrum's range)",
        0.005, 0.2, step=0.005,
        key=kept("cd_prominence", cvs.EXTREMUM_PROMINENCE),
        help="Lower lists shallower bumps, and eventually read noise.")

    rows, extrema = [], {}
    for index, (label, name, wl, y, ht) in enumerate(spectra):
        style = cvs.spectrum_style(index)
        found = curves_cd_extrema(tuple(wl), tuple(y),
                                  None if ht is None else tuple(ht),
                                  ht_max, prominence)
        extrema[label] = found
        if not len(found):
            rows.append({"spectrum": label, "colour": style["colour"],
                         "line": style["line"], "file": name,
                         "kind": "no extremum found"})
        for _, row in found.iterrows():
            rows.append({"spectrum": label, "colour": style["colour"],
                         "line": style["line"], "file": name,
                         **row.to_dict()})
    table = pd.DataFrame(rows, columns=[
        "spectrum", "colour", "line", "file", "kind", "wavelength_nm",
        "signal", "nearest band", "distance_nm"])

    _png(png_cd(tuple((label, tuple(wl), tuple(y),
                       None if ht is None else tuple(ht))
                      for label, _name, wl, y, ht in spectra),
                ht_max, prominence, unit),
         "cd_spectra.png", "cd_png")
    colours = dict(zip(table["spectrum"], table["colour"]))
    st.dataframe(_coloured(table, colours,
                           ["colour"] + ([] if len(spectra) > 10
                                         else ["line"])),
                 hide_index=True, **FIT)
    st.caption(
        _style_note(len(spectra)) + " Dots on the figure are the extrema of "
        "the table; the faint dotted lines are the reference bands that "
        "some extremum was set beside, with their structure and sign. A "
        "maximum below zero is a shoulder between two minima, and is "
        "compared with no band. No tolerance decides a match: the distance "
        "is shown, and how close is close enough is yours to judge.")
    data_download("Extrema", table, "cd_extrema.csv", key="cd_dl_extrema")
    long = pd.concat([pd.DataFrame({"spectrum": label, "file": name,
                                    "wavelength_nm": list(wl),
                                    "signal": list(y),
                                    **({"ht_v": list(ht)} if ht is not None
                                       else {})})
                      for label, name, wl, y, ht in spectra],
                     ignore_index=True)
    data_download("Spectra, every point", long, "cd_spectra.csv",
                  key="cd_dl_data")

    st.markdown("**The reference bands**")
    st.dataframe(pd.DataFrame(cvs.CD_BANDS, columns=["structure", "sign",
                                                     "band_nm"]),
                 hide_index=True)
    st.caption(f"From {cvs.CD_BANDS_SOURCE}")
    st.caption(
        "Read with care on a VHH. Its spectrum is dominated by beta-sheet, "
        "and the aromatic side chains and the disulfide add bands of their "
        "own that a globular reference protein does not show, so an "
        "extremum may sit between two reference bands or near none. The "
        "signal is in the unit the file gives (millidegrees for a Jasco "
        "export), not in mean residue ellipticity: comparing two spectra "
        "in millidegrees compares their concentrations and path lengths "
        "as much as their structures.")
    usage_prompt("Curves & spectra")


def _cd_columns(tables) -> tuple[list[tuple], str]:
    return _signal_columns(tables, "cd", "wavelength")


def _signal_columns(tables, prefix: str, x_name: str
                    ) -> tuple[list[tuple], str]:
    """The x, signal and detector voltage columns, per file.

    By default the first column is x (a wavelength, a temperature), the
    second the CD signal, and a column whose name holds "HT" the voltage,
    which is how a Jasco export is laid out. Returns (label, name, x,
    signal, ht or None) per file, and the unit label of the first file's
    signal column.
    """
    spectra, unit = [], ""
    with st.expander("Columns of each file", expanded=False):
        for label, name, _prepared, data in tables:
            columns = list(data.columns)
            if len(columns) < 2:
                st.error(f"{name}: a single column of numbers; a curve "
                         f"needs the {x_name} and the signal.")
                continue
            guess_ht = next((c for c in columns[2:] if "HT" in str(c).upper()),
                            NO_HT)
            pick = st.columns(3)
            x_col = pick[0].selectbox(
                f"{name}: {x_name}", columns,
                key=kept(f"{prefix}_x::{name}", among=columns))
            others = [c for c in columns if c != x_col]
            y_col = pick[1].selectbox(
                f"{name}: CD signal", others,
                key=kept(f"{prefix}_y::{name}", among=others))
            ht_options = [NO_HT] + [c for c in others if c != y_col]
            ht_col = pick[2].selectbox(
                f"{name}: HT voltage", ht_options,
                key=kept(f"{prefix}_ht::{name}",
                         guess_ht if guess_ht in ht_options else NO_HT,
                         among=ht_options))
            unit = unit or str(y_col)
            spectra.append((label, name, data[x_col].to_numpy(float),
                            data[y_col].to_numpy(float),
                            None if ht_col == NO_HT
                            else data[ht_col].to_numpy(float)))
    return spectra, unit


# --------------------------------------------------------------------------- #
# Thermal melt followed by CD
# --------------------------------------------------------------------------- #

CELSIUS, KELVIN = "\u00b0C", "K"


def _melt() -> None:
    st.subheader("Thermal melt followed by CD")
    st.markdown(
        "The CD signal at one wavelength as the temperature rises, fitted "
        "with a two-state transition between two sloping baselines, and "
        "the same data normalised to the fraction unfolded, so that several "
        "melts can be read on one scale. The signal is **measured**. The "
        "Tm, the enthalpy and the fraction unfolded of each point are "
        "**derived**: they come from the fitted model, and the fraction "
        "rests on the fitted baselines. Beside the fitted Tm, a second "
        "estimate with no model at all, the temperature where the signal "
        "changes fastest: both are shown, and the app does not choose.")
    tables = _files("melt", "Thermal ramp exports, one or several",
                    "Text exported by the CD software for a temperature "
                    "ramp at one wavelength, such as a Jasco Spectra "
                    "Manager CSV. Several files are drawn together, each in "
                    "its own colour, and fitted one by one.",
                    example="melt")
    if not tables:
        st.info("No melt yet. Upload one ramp export, or several to "
                "compare them.")
        return
    melts, unit = _signal_columns(tables, "melt", "temperature")
    if not melts:
        return

    first = str(next(c for c in tables[0][3].columns))
    scale = st.radio(
        "Temperature column is in", [CELSIUS, KELVIN], horizontal=True,
        key=kept("melt_scale", KELVIN if "[K]" in first.upper()
                 else CELSIUS),
        help="Read from the column name when it says, Celsius otherwise. "
             "Everything is shown in degrees Celsius.")
    offset = cvs.KELVIN_OFFSET if scale == KELVIN else 0.0
    melts = [(label, name, x - offset, y, ht)
             for label, name, x, y, ht in melts]
    lowest = float(min(np.nanmin(x) for _, _, x, _, _ in melts))
    highest = float(max(np.nanmax(x) for _, _, x, _, _ in melts))

    row = st.columns(2)
    low, high = row[0].slider(
        "Fit between (\u00b0C)", lowest, highest, step=0.5,
        key=kept("melt_range", (lowest, highest),
                 follows=(round(lowest, 1), round(highest, 1))),
        help="Narrow it to leave out what is not the transition, such as "
             "aggregation after unfolding. Both baselines must stay inside, "
             "and the table says when one is not.")
    reversible = row[1].checkbox(
        "Reversibility was checked", key=kept("melt_reversible", False),
        help="Tick only if a cooling ramp, or a spectrum after cooling, "
             "showed the native signal back. The van 't Hoff enthalpy is "
             "shown only then: for an irreversible transition it has no "
             "thermodynamic meaning, and the Tm is apparent.")
    more = st.columns(2)
    ht_max = more[0].number_input(
        "Leave out points where HT exceeds (V)", min_value=0.0, step=10.0,
        key=kept("melt_ht_max", None), placeholder="no limit",
        help="The detector voltage is drawn under the curves. No limit is "
             "set for you.")
    window = more[1].number_input(
        "Derivative window (points)", 3, 51, step=2,
        key=kept("melt_window", cvs.DERIVATIVE_WINDOW),
        help="Width of the Savitzky-Golay window the derivative is taken "
             "through. Wider is smoother and blunter.")

    rows, fits = [], {}
    for index, (label, name, t, y, ht) in enumerate(melts):
        style = cvs.spectrum_style(index)
        payload = next(p for (n, p) in _held("melt") if n == name)
        info = curves_info(payload, *_reading_choice("melt"))
        fit = curves_melt(tuple(t), tuple(y),
                          None if ht is None else tuple(ht), low, high,
                          ht_max, int(window))
        fits[label] = fit
        record = {"spectrum": label, "colour": style["colour"],
                  "line": style["line"], "file": name,
                  "wavelength": info.get(
                      "[Measurement Information] Monitor wavelength", ""),
                  "ramp": _ramp(info), "points": fit["n"],
                  "Tm fit (\u00b0C)": fit.get("tm"),
                  "Tm low": fit.get("tm_low"), "Tm high": fit.get("tm_high"),
                  "Tm derivative (\u00b0C)": fit["tm_derivative"]}
        if reversible:
            record.update({"dH vH (kJ/mol)": fit.get("dh"),
                           "dH low": fit.get("dh_low"),
                           "dH high": fit.get("dh_high")})
        edges = fit.get("edges") or (None, None)
        record.update({
            f"T at {cvs.MELT_EDGES[0]:.0%} unfolded": edges[0],
            f"T at {cvs.MELT_EDGES[1]:.0%} unfolded": edges[1],
            "note": fit["message"] or "; ".join(fit["notes"])})
        rows.append(record)
    table = pd.DataFrame(rows)

    _png(png_melt(tuple((label, tuple(t), tuple(y),
                         None if ht is None else tuple(ht))
                        for label, _name, t, y, ht in melts),
                  low, high, ht_max, int(window), unit),
         "thermal_melt.png", "melt_png")
    colours = dict(zip(table["spectrum"], table["colour"]))
    st.dataframe(_coloured(table, colours,
                           ["colour"] + ([] if len(melts) > 10
                                         else ["line"])),
                 hide_index=True, **FIT)
    st.caption(
        _style_note(len(melts)) + f" Tm low and high bound its "
        f"{cvs.CONFIDENCE:.0%} confidence interval from the fit; the "
        "derivative Tm has none. "
        + ("The enthalpy is van 't Hoff, from the steepness of a two-state "
           "curve: it assumes the transition is reversible and two-state, "
           "and is not a calorimetric enthalpy."
           if reversible else
           "Reversibility not checked: every Tm here is **apparent**, and "
           "for an irreversible transition it depends on the heating rate, "
           "which is why the ramp each file states is in the table. No "
           "enthalpy is shown."))
    if any(r["note"] for r in rows):
        st.warning("Read the *note* column: a baseline that is not reached "
                   "inside the range makes the Tm rest on an extrapolation.")
    data_download("Results", table, "thermal_melt_results.csv",
                  key="melt_dl_results")
    points = [fit["points"].assign(spectrum=label)
              for label, fit in fits.items() if fit.get("ok")]
    if points:
        data_download("Every point, fitted and normalised",
                      pd.concat(points, ignore_index=True),
                      "thermal_melt_points.csv", key="melt_dl_points")
    with st.expander("The model, its assumptions and its reference"):
        st.code("signal = N(T) (1 - f) + U(T) f,  N(T) = aN + bN T,  "
                "U(T) = aU + bU T\n"
                "f = K / (1 + K),  K = exp(-dH/R (1/T - 1/Tm)),  T in K",
                language=None, wrap_lines=True)
        st.markdown(
            "Two states, native and unfolded, in equilibrium at every "
            "temperature, each with a signal that drifts linearly with "
            "temperature. R is the molar gas constant, computed as the "
            "product of the Avogadro and Boltzmann constants, both exact "
            "since 2019. A VHH that aggregates or unfolds through an "
            "intermediate breaks the model; the residuals, in the points "
            "download, are where that shows.")
        st.markdown(f"**Reference.** {cvs.MELT_REFERENCE}")
    usage_prompt("Curves & spectra")


def _ramp(info: dict) -> str:
    """The temperature programme as a Jasco file states it, untouched."""
    stages = [value for key, value in info.items()
              if key.split()[-1].lower().startswith("stage")]
    return "; ".join(stages)



# --------------------------------------------------------------------------- #
# Custom fit
# --------------------------------------------------------------------------- #

def _fit() -> None:
    st.subheader("Custom fit")
    st.markdown(
        "Any x, y data, fitted by least squares to one or several models "
        "of a fixed list, with an interval on every parameter, the "
        "residuals and an AICc. The list is fixed on purpose: an equation "
        "typed by a visitor and run on a public server is a way in for "
        "arbitrary code, and a free choice of model invites trying until "
        "one fits. The parameters are **derived**, and worth what the "
        "model's form is worth for your system.")
    tables = _files("fit", "Data files, one or several",
                    "Text tables: one column of x, one or several of y. "
                    "Several files or columns are fitted one by one and "
                    "drawn together, each in its own colour.",
                    example="fit")
    if not tables:
        st.info("No data yet. Upload a table, or load the examples.")
        return
    pool = st.checkbox(
        "The y columns of a file are replicates: fit them together",
        key=kept("fit_pool", False),
        help="Off, each y column is its own dataset with its own fit. On, "
             "the y columns of a file are stacked against the same x and "
             "fitted once.")
    datasets, x_name, y_name = _fit_columns(tables, pool)
    if not datasets:
        return

    keys = st.multiselect(
        "Models", list(cvs.FIT_MODELS),
        format_func=lambda k: cvs.FIT_MODELS[k].name,
        key=kept("fit_models", ["linear"], among=list(cvs.FIT_MODELS)),
        help="Each model chosen is fitted to each dataset. When several "
             "are, the app does not choose between them.")
    if not keys:
        st.info("Choose at least one model.")
        return
    lowest = float(min(np.nanmin(x) for _, x, _ in datasets))
    highest = float(max(np.nanmax(x) for _, x, _ in datasets))
    low, high = lowest, highest
    if highest > lowest:
        low, high = st.slider(
            "Fit between (x)", lowest, highest,
            key=kept("fit_range", (lowest, highest),
                     follows=(round(lowest, 6), round(highest, 6))))
    labels = st.columns(2)
    x_label = labels[0].text_input("x axis label", key=kept(
        "fit_xlabel", x_name, follows=x_name))
    y_label = labels[1].text_input("y axis label", key=kept(
        "fit_ylabel", y_name, follows=y_name))

    rows = []
    colours = {}
    for index, (label, x, y) in enumerate(datasets):
        colours[label] = cvs.spectrum_style(index)["colour"]
        for key in keys:
            fit = curves_fit_model(key, tuple(x), tuple(y), low, high)
            model = cvs.FIT_MODELS[key]
            common = {"dataset": label, "model": model.name, "n": fit["n"]}
            if not fit["ok"]:
                rows.append({**common, "note": fit["message"]})
                continue
            if fit["dropped"]:
                common["note_points"] = (f"{fit['dropped']} point(s) at x <= 0 "
                                         "left out: the model needs x > 0")
            for _, p in fit["parameters"].iterrows():
                rows.append({**common, **p.to_dict(), "R2": fit["r2"],
                             "AICc": fit["aicc"]})
    table = pd.DataFrame(rows, columns=[
        "dataset", "model", "parameter", "estimate", "low", "high", "unit",
        "note", "n", "R2", "AICc", "note_points"])
    if table["note_points"].isna().all():
        table = table.drop(columns=["note_points"])

    _png(png_fits(tuple((label, tuple(x), tuple(y))
                        for label, x, y in datasets), tuple(keys), low, high,
                  x_label, y_label),
         "custom_fit.png", "fit_png")
    st.dataframe(_coloured(table, colours, [], name="dataset"),
                 hide_index=True, **FIT)
    st.caption(
        f"*low* and *high* bound each parameter's "
        f"{cvs.CONFIDENCE:.0%} confidence interval. The *unit* column is "
        "written in terms of the units of x and y, which the app does not "
        "know: K in the unit of x, k in one over it. Points are each "
        "dataset's colour; each model has its own line style; the "
        "residuals are drawn underneath, and a pattern in them says the "
        "model does not follow the data, whatever the R2."
        + (" Several models on the same points: the AICc is beside each. "
           "Lower means a closer fit for the number of parameters on the "
           "same points, not a truer mechanism, and a difference of a few "
           "units is no difference." if len(keys) > 1 else ""))
    data_download("Fitted parameters", table, "custom_fit_parameters.csv",
                  key="fit_dl_params")
    for key in keys:
        model = cvs.FIT_MODELS[key]
        with st.expander(f"{model.name}: equation, parameters, reference"):
            st.code(model.equation, language=None, wrap_lines=True)
            st.dataframe(pd.DataFrame({"parameter": model.params,
                                       "unit": model.units}),
                         hide_index=True)
            if model.positive_x:
                st.caption("Defined for x > 0 only: points at or below zero "
                           "are left out, and the table says how many.")
            st.markdown(f"**Reference.** {model.reference}")
    usage_prompt("Curves & spectra")


def _fit_columns(tables, pool: bool) -> tuple[list[tuple], str, str]:
    """Which column is x and which are y, per file.

    By default the first column is x and every other column a y. Returns
    (label, x, y) per dataset, and the first file's x and y column names
    for the axis labels.
    """
    datasets, x_name, y_name = [], "", ""
    with st.expander("Columns of each file", expanded=False):
        st.caption("By default the first column is x and every other column "
                   "a y.")
        for label, name, _prepared, data in tables:
            columns = list(data.columns)
            if len(columns) < 2:
                st.error(f"{name}: a single column of numbers; a fit needs "
                         "x and y.")
                continue
            pick = st.columns([1, 2])
            x_col = pick[0].selectbox(f"{name}: x", columns,
                                      key=kept(f"fit_x::{name}",
                                               among=columns))
            others = [c for c in columns if c != x_col]
            y_cols = pick[1].multiselect(
                f"{name}: y", others,
                key=kept(f"fit_y::{name}", others, among=others))
            if not y_cols:
                continue
            x_name = x_name or str(x_col)
            y_name = y_name or str(y_cols[0])
            x = data[x_col].to_numpy(float)
            if pool:
                datasets.append((label, np.tile(x, len(y_cols)),
                                 np.concatenate([data[c].to_numpy(float)
                                                 for c in y_cols])))
            else:
                for column in y_cols:
                    datasets.append((label if len(y_cols) == 1
                                     else f"{label} · {column}", x,
                                     data[column].to_numpy(float)))
    return datasets, x_name, y_name
