"""
curves - instrument exports and the spectra in them.

The algorithms behind the Curves & spectra section, importable from a notebook
the way `gel` and `bench` are. Nothing here draws on a page: the figures are
matplotlib objects, and the screen in `sections/curves.py` shows them.

What it holds, in order:

1. **Reading a text export.** Decoding, then the field separator and the
   decimal mark, each detected unless given. Laboratory software writes the
   same numbers as ``0.25,0.31`` or ``0,25;0,31`` depending on a setting or on
   the locale of the computer, and a reader that guessed wrong without saying
   so would read 0.25 as 25. `prepare` returns what it decided, so the screen
   can show it and let the user overrule it.
2. **Two layouts of file**, each seen on a real export before it was
   written: a Jasco Spectra Manager CSV (header, ``XYDATA``, data, extended
   information), and a plain table of numbers with or without a header row,
   which is what the Specord export is.
3. **Absorbance at named wavelengths** and the A280/A260 ratio, raw and with
   the reading at a scatter wavelength taken off both terms, for one spectrum
   or several side by side.
4. **The extrema of a far-UV CD spectrum**, each set beside the nearest
   published band of the same sign, as an indication and not a
   deconvolution.
5. **A thermal melt followed by CD**: a two-state transition with sloping
   baselines fitted to the signal, the curve normalised to fraction
   unfolded, and, beside the fitted Tm, the temperature where the signal
   changes fastest.
6. **Custom fitting** of any x, y data to one or several models of a fixed
   list, `FIT_MODELS`, with intervals, residuals and an AICc.

**What the numbers are.** An absorbance and a ratio of absorbances are
*measured*: readings off the spectrum you supply, with nothing computed but a
quotient. So are the extrema of a CD spectrum; what they are set beside, the
bands of reference secondary structures, is *published*, and the nearness of
the two is a hint about structure, never a measurement of it. A Tm and an
enthalpy are *derived* from a model fitted to measured points, and so is the
fraction unfolded of each point, which rests on the fitted baselines. Nothing here is theoretical in the app's sense (computed from a
sequence).

An inhibition analysis (initial rates from a plate reader's kinetics, IC50
and Morrison fits) was written in December 2026 and set aside before release;
it is not in this module.
"""

from __future__ import annotations

import dataclasses
import math
import re

import numpy as np
import pandas as pd

__version__ = "2026.12.07d"

__all__ = [
    "CurvesError", "ReadOptions", "Prepared", "SEPARATORS", "DECIMALS",
    "ENCODINGS", "decode", "prepare", "detect_format", "to_number",
    "read_table", "read_jasco", "read_xy",
    "PROTEIN_NM", "NUCLEIC_NM", "SCATTER_NM", "PURITY_RATIO_MIN",
    "absorbance_at", "absorbance_summary", "spectrum_style",
    "figure_spectra", "CD_BANDS", "CD_BANDS_SOURCE", "EXTREMUM_PROMINENCE",
    "cd_extrema", "figure_cd", "AVOGADRO", "BOLTZMANN", "GAS_CONSTANT",
    "KELVIN_OFFSET", "MELT_EDGES", "DERIVATIVE_WINDOW", "CONFIDENCE",
    "MELT_REFERENCE", "derivative_tm", "fit_melt", "figure_melt",
    "FitModel", "FIT_MODELS", "fit_model", "figure_fits", "__version__",
]


class CurvesError(ValueError):
    """A file or an input this module cannot read, with the reason in words."""


# --------------------------------------------------------------------------- #
# 1. Reading a text export
# --------------------------------------------------------------------------- #

# The three separators met on the instruments this was written against: the
# Jasco export uses a comma and the Specord export a semicolon, and a tab is
# what many other programs write. Named, because the screen offers them by
# name.
SEPARATORS = {"comma": ",", "semicolon": ";", "tab": "\t"}
DECIMALS = {"point": ".", "comma": ","}

# Tried in this order when none is given. UTF-8 first because it fails loudly
# on bytes that are not UTF-8, which is what makes it safe to try first. The
# fallback is Windows-1252, the usual encoding of software running on a
# Windows instrument PC in western Europe. Mac Roman cannot be told from it by
# the bytes alone (the same byte is a degree sign in one and an inverted
# exclamation mark in the other), so it is offered on the screen and never
# guessed. Latin-1 decodes any byte, which makes it the last resort.
ENCODINGS = {"utf-8-sig": "UTF-8", "cp1252": "Windows-1252",
             "mac_roman": "Mac Roman", "latin-1": "Latin-1"}


@dataclasses.dataclass(frozen=True)
class ReadOptions:
    """How to read a text export. ``None`` means detect it."""

    separator: str | None = None
    decimal: str | None = None
    encoding: str | None = None


@dataclasses.dataclass(frozen=True)
class Prepared:
    """A decoded export cut into lines, with what was decided about it.

    ``detected`` names the settings that were guessed rather than given, so
    that the screen can say "detected" beside them and nothing else.
    """

    lines: tuple
    encoding: str
    separator: str
    decimal: str
    detected: frozenset

    def fields(self, line: str) -> list[str]:
        return [field.strip() for field in line.split(self.separator)]


def decode(payload: bytes, encoding: str | None = None) -> tuple[str, str]:
    """The text of an export and the encoding that read it."""
    if encoding:
        try:
            return payload.decode(encoding), encoding
        except (UnicodeDecodeError, LookupError) as exc:
            raise CurvesError(
                f"The file cannot be read as {encoding}: {exc}") from exc
    for candidate in ENCODINGS:
        if candidate == "mac_roman":
            continue
        try:
            return payload.decode(candidate), candidate
        except UnicodeDecodeError:
            continue
    # latin-1 decodes every byte, so the loop cannot fall through; this keeps
    # the function total all the same.
    return payload.decode("latin-1", errors="replace"), "latin-1"


def _sniff_separator(lines: list[str]) -> str:
    """Tab, then semicolon, then comma: the first present on most lines.

    A comma loses ties on purpose. In a file written with a decimal comma
    and a semicolon separator, every data line holds both, and taking the
    comma would cut every number in two.
    """
    sample = [line for line in lines if line.strip()][:200]
    if not sample:
        return ","
    for candidate in ("\t", ";", ","):
        if sum(candidate in line for line in sample) * 2 >= len(sample):
            return candidate
    return ","


_POINT_NUMBER = re.compile(r"^[-+]?\d+\.\d+(?:[eE][-+]?\d+)?$")
_COMMA_NUMBER = re.compile(r"^[-+]?\d+,\d+(?:[eE][-+]?\d+)?$")


def _sniff_decimal(lines: list[str], separator: str) -> str:
    """A comma when numbers written with one outnumber those with a point.

    Never a comma when the comma separates the fields: the two cannot be the
    same character in a file a program can read back.
    """
    if separator == ",":
        return "."
    point = comma = 0
    for line in lines[:400]:
        for field in line.split(separator):
            field = field.strip()
            point += bool(_POINT_NUMBER.match(field))
            comma += bool(_COMMA_NUMBER.match(field))
    return "," if comma > point else "."


def prepare(payload: bytes, options: ReadOptions | None = None) -> Prepared:
    """Decode an export and settle its separator and decimal mark."""
    options = options or ReadOptions()
    text, encoding = decode(payload, options.encoding)
    lines = text.replace("\r\n", "\n").replace("\r", "\n").split("\n")
    detected = set()
    if not options.encoding:
        detected.add("encoding")
    separator = options.separator
    if not separator:
        separator = _sniff_separator(lines)
        detected.add("separator")
    decimal = options.decimal
    if not decimal:
        decimal = _sniff_decimal(lines, separator)
        detected.add("decimal")
    if separator == decimal:
        raise CurvesError(
            "The field separator and the decimal mark are the same character. "
            "Choose one of them by hand.")
    return Prepared(tuple(lines), encoding, separator, decimal,
                    frozenset(detected))


def to_number(text: str, decimal: str = ".") -> float:
    """A field as a float, or NaN when it holds no number."""
    text = (text or "").strip().replace(" ", "").replace(" ", "")
    if not text:
        return math.nan
    if decimal == ",":
        text = text.replace(",", ".")
    try:
        return float(text)
    except ValueError:
        return math.nan


def detect_format(prepared: Prepared) -> str:
    """``"jasco"`` or ``"table"``, from the file's own markers.

    Read from the content, never from the file name: an export renamed by a
    colleague is still the same layout.
    """
    head = [line.strip() for line in prepared.lines[:60]]
    keys = {prepared.fields(line)[0].upper() for line in head if line}
    if "XYDATA" in keys and ({"ORIGIN", "XUNITS", "YUNITS"} & keys):
        return "jasco"
    return "table"


def _numeric_run(prepared: Prepared) -> tuple[int, int]:
    """First and one-past-last index of the longest run of numeric rows.

    A row is numeric when at least two of its fields read as numbers. That
    rejects the ``KEY,value`` header lines of a Jasco file (one number) and
    keeps a table of any width from two columns up.
    """
    best = (0, 0)
    start = None
    for index, line in enumerate(prepared.lines + ("",)):
        fields = prepared.fields(line) if line.strip() else []
        numbers = sum(not math.isnan(to_number(f, prepared.decimal))
                      for f in fields)
        if numbers >= 2:
            if start is None:
                start = index
        else:
            if start is not None and index - start > best[1] - best[0]:
                best = (start, index)
            start = None
    return best


def read_table(prepared: Prepared) -> tuple[pd.DataFrame, str]:
    """The longest block of numbers in the file, as a table.

    The column names come from the line just above the block when that line
    has text in it, and are numbered otherwise. Returns the table and one
    sentence saying which lines were read, because a reader that skipped the
    first half of a file without saying so would look exactly like one that
    read it all.
    """
    first, last = _numeric_run(prepared)
    if last - first < 2:
        raise CurvesError(
            "No block of at least two rows of numbers was found. Check the "
            "separator and the decimal mark: with the wrong ones, every field "
            "reads as text.")
    rows = [prepared.fields(line) for line in prepared.lines[first:last]]
    width = max(len(row) for row in rows)
    header = []
    if first > 0:
        above = prepared.fields(prepared.lines[first - 1])
        if any(f and math.isnan(to_number(f, prepared.decimal)) for f in above):
            header = above
    names = []
    for i in range(width):
        name = header[i] if i < len(header) and header[i] else f"column {i + 1}"
        while name in names:
            name += "'"
        names.append(name)
    data = pd.DataFrame(
        [[to_number(row[i], prepared.decimal) if i < len(row) else math.nan
          for i in range(width)] for row in rows], columns=names)
    data = data.dropna(axis=1, how="all")
    told = (f"Read lines {first + 1} to {last} of {len(prepared.lines)}"
            + (f", with line {first} as the column names" if header else
               ", with no header line above them")
            + ".")
    return data, told


def read_jasco(prepared: Prepared) -> dict:
    """A Jasco Spectra Manager CSV export.

    Seen on J-1500 exports of a CD spectrum (X in nanometres) and of a
    thermal ramp at one wavelength (X in degrees), both with two Y columns,
    the CD signal and the photomultiplier voltage (HT). Returns the data with
    the column names the file gives, the header as a mapping, and the
    extended information as a mapping of ``"[Section] key"`` to its text.

    The extended information is shown, never trusted for a computation. On
    the export this was written against, the concentration field held
    "0.2 mol/L" for a protein solution, which is not a concentration a VHH
    reaches, so a concentration is always asked for on the screen.
    """
    header: dict[str, str] = {}
    lines = prepared.lines
    start = None
    for index, line in enumerate(lines):
        fields = prepared.fields(line)
        if fields and fields[0].upper() == "XYDATA":
            start = index + 1
            break
        if fields and fields[0]:
            header[fields[0].upper()] = (prepared.separator.join(fields[1:])
                                         .strip())
    if start is None:
        raise CurvesError("This Jasco file has no XYDATA line.")
    rows = []
    end = start
    for end in range(start, len(lines)):
        fields = prepared.fields(lines[end]) if lines[end].strip() else []
        values = [to_number(f, prepared.decimal) for f in fields]
        if len(values) < 2 or math.isnan(values[0]):
            break
        rows.append(values)
    if len(rows) < 2:
        raise CurvesError("The XYDATA block of this Jasco file is empty.")
    width = max(len(row) for row in rows)
    names = [header.get("XUNITS") or "X", header.get("YUNITS") or "Y",
             header.get("Y2UNITS") or "Y2"]
    names += [f"Y{i}" for i in range(3, width)]
    data = pd.DataFrame([row + [math.nan] * (width - len(row)) for row in rows],
                        columns=names[:width])
    info: dict[str, str] = {}
    section = ""
    for line in lines[end:]:
        text = line.strip()
        if text.startswith("[") and text.endswith("]"):
            section = text
            continue
        fields = prepared.fields(line)
        if len(fields) >= 2 and fields[0] and not fields[0].startswith("#"):
            key = f"{section} {fields[0]}".strip()
            info[key] = prepared.separator.join(fields[1:]).strip()
    return {"data": data, "header": header, "info": info}


def read_xy(prepared: Prepared) -> tuple[pd.DataFrame, str]:
    """Numbers in columns from either a Jasco export or a plain table."""
    if detect_format(prepared) == "jasco":
        jasco = read_jasco(prepared)
        return jasco["data"], "Read as a Jasco Spectra Manager export."
    return read_table(prepared)


# --------------------------------------------------------------------------- #
# 2. Absorbance spectra
# --------------------------------------------------------------------------- #

# The two wavelengths every protein purity ratio is built on: aromatic side
# chains absorb near 280 nm, nucleic acid bases near 260 nm.
PROTEIN_NM = 280
NUCLEIC_NM = 260

# Where the absorbance is read as light scattering rather than absorption,
# the laboratory's choice. Protocols also use 320, 330 or 340 nm, further
# from the tail of tryptophan absorption; the screen lets the user move it.
SCATTER_NM = 310

# The laboratory's convention for a clean protein preparation. No source was
# found for it, and the ratio a pure protein reaches depends on its content of
# tryptophan and tyrosine, so a protein poor in both can sit under it while
# clean. It labels a reading, it decides nothing.
PURITY_RATIO_MIN = 1.8


def absorbance_at(wavelengths, absorbance, target: float) -> tuple[float, str]:
    """The absorbance at ``target`` nm, and how it was obtained.

    Read directly when the spectrum has that wavelength, interpolated
    linearly between the two nearest when it lies between them, and NaN when
    it lies outside the spectrum. The second value says which, because an
    interpolated reading is not a reading.
    """
    wl = np.asarray(wavelengths, float)
    a = np.asarray(absorbance, float)
    keep = ~(np.isnan(wl) | np.isnan(a))
    wl, a = wl[keep], a[keep]
    if not len(wl):
        return math.nan, "no data"
    exact = np.isclose(wl, target)
    if exact.any():
        return float(a[exact][0]), "read"
    if target < wl.min() or target > wl.max():
        return math.nan, "outside the spectrum"
    order = np.argsort(wl)
    return float(np.interp(target, wl[order], a[order])), "interpolated"


def absorbance_summary(wavelengths, absorbance, *, scatter_nm=None,
                       ratio_min=None) -> dict:
    """A260, A280, the scatter reading and the A280/A260 ratio, two ways.

    ``ratio_raw`` divides the two readings as they are. ``ratio_corrected``
    takes the scatter reading off both first, which is the right thing when
    the baseline is lifted by turbidity and the wrong thing when the protein
    still absorbs at the scatter wavelength; both are returned because the
    app cannot tell which case it is looking at. The verdict compares the raw
    ratio with ``ratio_min`` and says only "at or above" or "below": it is a
    convention, not a test of purity.
    """
    scatter_nm = SCATTER_NM if scatter_nm is None else scatter_nm
    ratio_min = PURITY_RATIO_MIN if ratio_min is None else ratio_min
    a280, how280 = absorbance_at(wavelengths, absorbance, PROTEIN_NM)
    a260, how260 = absorbance_at(wavelengths, absorbance, NUCLEIC_NM)
    a_sc, how_sc = absorbance_at(wavelengths, absorbance, scatter_nm)
    ratio = a280 / a260 if a260 and not math.isnan(a260) else math.nan
    if not math.isnan(a_sc) and (a260 - a_sc) > 0:
        corrected = (a280 - a_sc) / (a260 - a_sc)
    else:
        corrected = math.nan
    if math.isnan(ratio):
        verdict = "no ratio"
    elif ratio >= ratio_min:
        verdict = f"at or above {ratio_min:g}"
    else:
        verdict = f"below {ratio_min:g}"
    return {"A260": a260, "A260 from": how260, "A280": a280,
            "A280 from": how280, f"A{scatter_nm:g}": a_sc,
            f"A{scatter_nm:g} from": how_sc,
            "A280/A260": ratio, "A280/A260, scatter removed": corrected,
            "against the convention": verdict}


# --------------------------------------------------------------------------- #
# 3. Figure
# --------------------------------------------------------------------------- #

# One colour per spectrum, the same in the figure and in the table, so that a
# row can be matched to its line without a legend. Matplotlib's ten
# categorical colours, in their order; past ten the colours come round again
# with a dashed line, then a dotted one, and the table names the style too.
_COLOURS = ("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
            "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf")
_STYLES = (("solid", "-"), ("dashed", "--"), ("dotted", ":"))


def spectrum_style(index: int) -> dict:
    """The colour and line style of the spectrum at ``index``, from 0."""
    name, dash = _STYLES[(index // len(_COLOURS)) % len(_STYLES)]
    return {"colour": _COLOURS[index % len(_COLOURS)], "line": name,
            "dash": dash}


def figure_spectra(spectra, scatter_nm: float | None = None):
    """Absorbance spectra overlaid, with the three wavelengths read marked.

    ``spectra`` is a sequence of ``(label, wavelengths, absorbances)``; the
    spectrum at position i is drawn in `spectrum_style` (i), which is what
    the screen's table uses to colour the same row.
    """
    import matplotlib.pyplot as plt

    scatter_nm = SCATTER_NM if scatter_nm is None else scatter_nm
    fig, ax = plt.subplots(figsize=(8, 4.4))
    for index, (label, wl, a) in enumerate(spectra):
        style = spectrum_style(index)
        ax.plot(wl, a, lw=1.5, color=style["colour"], ls=style["dash"],
                label=label)
    for nm in (NUCLEIC_NM, PROTEIN_NM, scatter_nm):
        ax.axvline(nm, color="0.5", ls="--", lw=0.8)
        ax.text(nm, 1.0, f" {nm:g} nm", transform=ax.get_xaxis_transform(),
                fontsize=8, va="top", color="0.35")
    ax.axhline(0, color="0.7", lw=0.6)
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel("Absorbance")
    if len(spectra) > 1:
        ax.legend(fontsize=8, frameon=False, loc="upper left",
                  bbox_to_anchor=(1.01, 1))
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------------- #
# 4. Far-UV CD spectra
# --------------------------------------------------------------------------- #

# The bands of reference secondary structures, as Greenfield states them:
# structure, sign of the band, position in nm. "Disordered" has a single band
# here because the source gives it one, near 195 nm, and says otherwise that
# its ellipticity is very low above 210 nm.
CD_BANDS = (
    ("alpha-helix", "negative", 222),
    ("alpha-helix", "negative", 208),
    ("alpha-helix", "positive", 193),
    ("beta-sheet", "negative", 218),
    ("beta-sheet", "positive", 195),
    ("disordered", "negative", 195),
)
CD_BANDS_SOURCE = ("Greenfield NJ (2006) Using circular dichroism spectra to "
                   "estimate protein secondary structure. Nat Protoc "
                   "1(6):2876-2890. doi:10.1038/nprot.2006.202. Alpha-helical "
                   "proteins: negative bands at 222 and 208 nm, positive at "
                   "193 nm; well-defined antiparallel beta-sheets: negative "
                   "at 218 nm, positive at 195 nm; disordered proteins: very "
                   "low ellipticity above 210 nm and a negative band near "
                   "195 nm.")

# How prominent a bump must be, as a fraction of the spectrum's range, to be
# listed as a maximum or a minimum. Set on a single J-1500 spectrum of a VHH
# (four accumulations, 260 to 180 nm), where 0.05 missed the minimum at
# 217 nm, the one nearest a beta-sheet band: the deep band at 186 nm widens
# the range and the 217 nm minimum stands only 1.26 mdeg above its shoulder.
# A default, adjustable on the screen; much lower and read noise is listed.
EXTREMUM_PROMINENCE = 0.03


def cd_extrema(wavelengths, signal, ht=None, ht_max=None,
               prominence=None) -> pd.DataFrame:
    """Maxima and minima of a CD spectrum, each beside the nearest band.

    The spectrum is sorted by wavelength, and, when ``ht`` and ``ht_max``
    are given, the points where the detector voltage exceeds ``ht_max`` are
    left out, since the signal there is no longer reliable. An extremum is a
    local maximum or minimum whose prominence is at least ``prominence``
    (default `EXTREMUM_PROMINENCE`) times the range of what is left; the
    first and last points are never extrema, because an edge is where the
    scan stopped, not where the signal turned.

    Each extremum is set beside the nearest band of `CD_BANDS` of the same
    sign: a maximum above zero beside a positive band, a minimum below zero
    beside a negative one, with the distance in nm. A maximum below zero (a
    shoulder between two minima) or a minimum above zero is listed with no
    band. No tolerance decides a match. The distance is
    shown, and how close is close enough is the reader's call.
    """
    from scipy.signal import find_peaks

    prominence = EXTREMUM_PROMINENCE if prominence is None else prominence
    wl = np.asarray(wavelengths, float)
    y = np.asarray(signal, float)
    keep = ~(np.isnan(wl) | np.isnan(y))
    if ht is not None and ht_max is not None:
        h = np.asarray(ht, float)
        keep &= ~(h > ht_max)
    wl, y = wl[keep], y[keep]
    order = np.argsort(wl)
    wl, y = wl[order], y[order]
    columns = ["kind", "wavelength_nm", "signal", "nearest band",
               "distance_nm"]
    if len(wl) < 3:
        return pd.DataFrame(columns=columns)
    span = float(np.nanmax(y) - np.nanmin(y))
    needed = prominence * span if span else np.inf
    rows = []
    for kind, values, sign in (("maximum", y, "positive"),
                               ("minimum", -y, "negative")):
        found, _ = find_peaks(values, prominence=needed)
        for i in found:
            row = {"kind": kind, "wavelength_nm": float(wl[i]),
                   "signal": float(y[i])}
            if (y[i] > 0) != (sign == "positive") or y[i] == 0:
                # A maximum below zero is a shoulder between two minima, and
                # a minimum above zero a dip between two maxima: neither is
                # a band of the sign it would be compared with.
                row["nearest band"] = ("none: a maximum below zero"
                                       if kind == "maximum"
                                       else "none: a minimum above zero")
                row["distance_nm"] = math.nan
            else:
                distance, structure, nm = min(
                    (abs(wl[i] - nm), structure, nm)
                    for structure, band_sign, nm in CD_BANDS
                    if band_sign == sign)
                row["nearest band"] = f"{structure}, {sign} at {nm} nm"
                row["distance_nm"] = float(distance)
            rows.append(row)
    out = pd.DataFrame(rows, columns=columns)
    return out.sort_values("wavelength_nm", ascending=False,
                           ignore_index=True)


def figure_cd(spectra, extrema, ht_max=None, unit: str = "CD"):
    """CD spectra overlaid, extrema marked, the reference bands that some
    extremum was set beside drawn faint and named, and the detector voltage
    underneath when the files carry it.

    ``spectra`` is a sequence of ``(label, wavelengths, signal, ht)``, ``ht``
    None when absent; ``extrema`` maps a label to its `cd_extrema` table.
    """
    import matplotlib.pyplot as plt

    has_ht = any(ht is not None for *_, ht in spectra)
    if has_ht:
        fig, (ax, hx) = plt.subplots(2, 1, figsize=(8, 5.6), sharex=True,
                                     gridspec_kw={"height_ratios": [3, 1]})
    else:
        fig, ax = plt.subplots(figsize=(8, 4.4))
        hx = None
    # Only the bands some extremum was set beside, the "nearest band" of the
    # tables: a line for every reference band put six lines on every
    # figure, most of them next to nothing. Labels alternate between two
    # heights so that two bands a few nanometres apart do not overwrite.
    used = sorted({(nm, structure, sign)
                   for table in extrema.values() if table is not None
                   for text in table.get("nearest band", [])
                   for structure, sign, nm in CD_BANDS
                   if text == f"{structure}, {sign} at {nm} nm"})
    for i, (nm, structure, sign) in enumerate(used):
        ax.axvline(nm, color="0.8", lw=0.8, ls=":", zorder=0)
        ax.text(nm, 1.0 + 0.05 * (i % 2),
                f"{nm} {structure} {'+' if sign == 'positive' else '-'}",
                transform=ax.get_xaxis_transform(), fontsize=7,
                va="bottom", ha="center", color="0.4")
    for index, (label, wl, y, ht) in enumerate(spectra):
        style = spectrum_style(index)
        ax.plot(wl, y, lw=1.4, color=style["colour"], ls=style["dash"],
                label=label)
        marks = extrema.get(label)
        if marks is not None and len(marks):
            ax.scatter(marks.wavelength_nm, marks.signal, s=28,
                       color=style["colour"], edgecolor="black", lw=0.6,
                       zorder=3)
        if hx is not None and ht is not None:
            hx.plot(wl, ht, lw=1, color=style["colour"], ls=style["dash"])
    ax.axhline(0, color="0.6", lw=0.7)
    ax.set_ylabel(unit)
    ax.spines[["top", "right"]].set_visible(False)
    if len(spectra) > 1:
        ax.legend(fontsize=8, frameon=False, loc="upper left",
                  bbox_to_anchor=(1.01, 1))
    if hx is not None:
        if ht_max is not None:
            hx.axhline(ht_max, color="tab:red", ls="--", lw=0.8)
        hx.set_ylabel("HT (V)")
        hx.set_xlabel("Wavelength (nm)")
        hx.spines[["top", "right"]].set_visible(False)
    else:
        ax.set_xlabel("Wavelength (nm)")
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------------- #
# 5. Thermal melts followed by CD
# --------------------------------------------------------------------------- #

# The two defining constants of the SI whose product is the molar gas
# constant, both exact since the 2019 redefinition (NIST, CODATA 2022). R is
# computed from them rather than typed, so that there is one value of it.
AVOGADRO = 6.02214076e23          # mol-1, exact
BOLTZMANN = 1.380649e-23          # J K-1, exact
GAS_CONSTANT = AVOGADRO * BOLTZMANN   # J mol-1 K-1

# Zero degrees Celsius in kelvin, exact by the definition of the Celsius
# scale.
KELVIN_OFFSET = 273.15

# The fractions unfolded that bound "the transition": a fit whose
# temperatures at these fractions fall outside the range fitted has not seen
# both baselines, and its Tm rests on an extrapolated one. A convention.
MELT_EDGES = (0.1, 0.9)

# Width, in points, of the Savitzky-Golay window the derivative is taken
# through, on the data resampled to an even step. Set on a single J-1500
# ramp (0.5 C steps, 145 points), where 9 points (4.5 C) gave a derivative
# with one clear peak; adjustable on the screen.
DERIVATIVE_WINDOW = 9

# Of every interval this section reports.
CONFIDENCE = 0.95

# How much effort the optimiser may spend before a fit is reported as failed.
MAX_EVALUATIONS = 20000

MELT_REFERENCE = ("Greenfield NJ (2006) Using circular dichroism collected "
                  "as a function of temperature to determine the "
                  "thermodynamics of protein unfolding and binding "
                  "interactions. Nat Protoc 1(6):2527-2535. "
                  "doi:10.1038/nprot.2006.204")


def _two_state(t, a_n, b_n, a_u, b_u, tm, dh):
    """Signal of a two-state transition with sloping baselines.

    ``t`` and ``tm`` in degrees Celsius, ``dh`` the van 't Hoff enthalpy in
    kJ/mol. The baselines are straight lines in temperature, N(t) = a_n +
    b_n t and U(t) = a_u + b_u t, and the fraction unfolded follows the van
    't Hoff equation, K = exp(-dH/R (1/T - 1/Tm)), f = K / (1 + K).
    """
    t = np.asarray(t, float)
    exponent = (-dh * 1000 / GAS_CONSTANT
                * (1 / (t + KELVIN_OFFSET) - 1 / (tm + KELVIN_OFFSET)))
    unfolded = 1 / (1 + np.exp(-np.clip(exponent, -700, 700)))
    return (a_n + b_n * t) * (1 - unfolded) + (a_u + b_u * t) * unfolded


def _fraction(t, tm, dh):
    exponent = (-dh * 1000 / GAS_CONSTANT
                * (1 / (np.asarray(t, float) + KELVIN_OFFSET)
                   - 1 / (tm + KELVIN_OFFSET)))
    return 1 / (1 + np.exp(-np.clip(exponent, -700, 700)))


def _temperature_at(fraction, tm, dh) -> float:
    """The temperature (C) at which the fitted fraction unfolded is this."""
    k = fraction / (1 - fraction)
    inverse = 1 / (tm + KELVIN_OFFSET) - GAS_CONSTANT * math.log(k) / (dh * 1000)
    return 1 / inverse - KELVIN_OFFSET if inverse > 0 else math.nan


def derivative_tm(temperatures, signal, window=None) -> tuple[float, pd.DataFrame]:
    """Tm as the temperature where the signal changes fastest.

    The data are sorted, resampled to their median temperature step, and
    differentiated through a Savitzky-Golay filter of ``window`` points
    (`DERIVATIVE_WINDOW` by default, made odd), order 2. The Tm is where the
    absolute derivative peaks. No model, no baseline, and no interval: a
    second estimate beside the fit, not a check of it. Returns NaN and an
    empty table when the window is wider than the data.
    """
    from scipy.signal import savgol_filter

    window = DERIVATIVE_WINDOW if window is None else int(window)
    window += (window + 1) % 2
    t = np.asarray(temperatures, float)
    y = np.asarray(signal, float)
    keep = ~(np.isnan(t) | np.isnan(y))
    t, y = t[keep], y[keep]
    order = np.argsort(t)
    t, y = t[order], y[order]
    empty = pd.DataFrame(columns=["temperature_c", "derivative"])
    if len(t) < max(window, 3):
        return math.nan, empty
    step = float(np.median(np.diff(t)))
    if not step > 0:
        return math.nan, empty
    grid = np.arange(t[0], t[-1] + step / 2, step)
    if len(grid) < window:
        return math.nan, empty
    resampled = np.interp(grid, t, y)
    slope = savgol_filter(resampled, window, 2, deriv=1, delta=step)
    peak = int(np.argmax(np.abs(slope)))
    return float(grid[peak]), pd.DataFrame({"temperature_c": grid,
                                            "derivative": slope})


def fit_melt(temperatures, signal, *, low=None, high=None, ht=None,
             ht_max=None, window=None) -> dict:
    """A two-state transition with sloping baselines, fitted by least squares.

    ``temperatures`` in degrees Celsius; only points with ``low <= t <=
    high`` are used when those are given, and, with ``ht`` and ``ht_max``,
    only those whose detector voltage does not exceed ``ht_max``. Returns a
    mapping with ``ok``,
    ``message``, the parameters (``tm``, ``dh`` in kJ/mol, the four baseline
    terms) with their intervals at `CONFIDENCE`, the temperatures at the two
    `MELT_EDGES` fractions, the points used with their fitted value, their
    residual and their fraction unfolded, and ``notes``.

    The fraction unfolded of a *point* is (y - N(t)) / (U(t) - N(t)) with the
    fitted baselines: derived, and only as good as the baselines are. The
    van 't Hoff enthalpy carries thermodynamic meaning only for a reversible
    two-state transition; it is returned either way, because it shapes the
    curve, and the screen shows it only when the user says reversibility was
    checked.

    ``tm_derivative`` is `derivative_tm` on the same points, with ``window``,
    so that the two estimates of Tm always rest on the same data.
    """
    from scipy import optimize, stats

    t = np.asarray(temperatures, float)
    y = np.asarray(signal, float)
    keep = ~(np.isnan(t) | np.isnan(y))
    if low is not None:
        keep &= t >= low
    if high is not None:
        keep &= t <= high
    if ht is not None and ht_max is not None:
        keep &= ~(np.asarray(ht, float) > ht_max)
    t, y = t[keep], y[keep]
    order = np.argsort(t)
    t, y = t[order], y[order]
    result = {"ok": False, "message": "", "notes": [], "n": int(len(t)),
              "tm_derivative": derivative_tm(t, y, window)[0]}
    if len(t) < 8:
        result["message"] = f"{len(t)} points in the range: too few for six parameters."
        return result

    tm0, _ = derivative_tm(t, y)
    if math.isnan(tm0):
        tm0 = float(np.median(t))
    edge = max(3, len(t) // 7)
    b_n, a_n = np.polyfit(t[:edge], y[:edge], 1)
    b_u, a_u = np.polyfit(t[-edge:], y[-edge:], 1)
    # The steepest slope of a two-state curve is (U - N) dH / (4 R Tm^2), so
    # the derivative at its peak gives a starting enthalpy.
    _tm, derivative = derivative_tm(t, y)
    span = (a_u + b_u * tm0) - (a_n + b_n * tm0)
    peak = (float(np.max(np.abs(derivative["derivative"])))
            if len(derivative) else 0.0)
    dh0 = (4 * GAS_CONSTANT * (tm0 + KELVIN_OFFSET) ** 2 * peak
           / abs(span) / 1000) if span and peak else 300.0
    start = [a_n, b_n, a_u, b_u, tm0, max(dh0, 1.0)]
    lower = [-np.inf, -np.inf, -np.inf, -np.inf, t.min() - 50, 0.0]
    upper = [np.inf, np.inf, np.inf, np.inf, t.max() + 50, np.inf]
    start[4] = min(max(start[4], lower[4] + 1), upper[4] - 1)
    try:
        estimate, covariance = optimize.curve_fit(
            _two_state, t, y, p0=start, bounds=(lower, upper),
            maxfev=MAX_EVALUATIONS)
    except (RuntimeError, ValueError) as exc:
        result["message"] = f"The fit did not converge: {exc}"
        return result
    a_n, b_n, a_u, b_u, tm, dh = estimate
    fitted = _two_state(t, *estimate)
    residual = y - fitted
    dof = len(t) - len(estimate)
    if dof > 0 and np.all(np.isfinite(covariance)):
        se = np.sqrt(np.clip(np.diag(covariance), 0, None))
        half = stats.t.ppf(0.5 + CONFIDENCE / 2, dof) * se
    else:
        half = np.full(len(estimate), np.nan)
        result["notes"].append("intervals not determined")
    native = a_n + b_n * t
    unfolded = a_u + b_u * t
    gap = unfolded - native
    with np.errstate(divide="ignore", invalid="ignore"):
        point_fraction = np.where(gap != 0, (y - native) / gap, np.nan)
    edges = tuple(_temperature_at(f, tm, dh) for f in MELT_EDGES)
    if not t.min() <= tm <= t.max():
        result["notes"].append("Tm outside the range fitted: extrapolated")
    if edges[0] < t.min() or math.isnan(edges[0]):
        result["notes"].append(
            f"below {MELT_EDGES[0]:.0%} unfolded is not reached in the range: "
            "the native baseline is extrapolated")
    if edges[1] > t.max() or math.isnan(edges[1]):
        result["notes"].append(
            f"above {MELT_EDGES[1]:.0%} unfolded is not reached in the range: "
            "the unfolded baseline is extrapolated")
    if np.isclose(dh, upper[5]) or np.isclose(dh, 0):
        result["notes"].append("enthalpy at the limit of the search")
    result.update(
        ok=True, tm=float(tm), tm_low=float(tm - half[4]),
        tm_high=float(tm + half[4]), dh=float(dh),
        dh_low=float(dh - half[5]), dh_high=float(dh + half[5]),
        baselines=tuple(float(v) for v in (a_n, b_n, a_u, b_u)),
        edges=edges, estimate=tuple(float(v) for v in estimate),
        ssr=float((residual ** 2).sum()),
        points=pd.DataFrame({"temperature_c": t, "signal": y,
                             "fitted": fitted, "residual": residual,
                             "fraction_unfolded": point_fraction}))
    return result


def figure_melt(melts, fits: dict, ht_max=None, unit: str = "CD"):
    """Thermal melts: the signal with its fit above, the normalised curve of
    fraction unfolded below, and the detector voltage at the bottom when the
    files carry it.

    ``melts`` is a sequence of ``(label, temperatures_c, signal, ht)``;
    ``fits`` maps a label to its `fit_melt` result. The fitted Tm of each is
    a dashed line in its colour on both panels.
    """
    import matplotlib.pyplot as plt

    has_ht = any(ht is not None for *_, ht in melts)
    rows = 3 if has_ht else 2
    fig, axes = plt.subplots(rows, 1, figsize=(8, 7.4 if has_ht else 6.2),
                             sharex=True, gridspec_kw={
                                 "height_ratios": [3, 3, 1][:rows]})
    ax, fx = axes[0], axes[1]
    for index, (label, t, y, ht) in enumerate(melts):
        style = spectrum_style(index)
        colour, dash = style["colour"], style["dash"]
        ax.plot(t, y, ".", ms=3, color=colour, alpha=0.6)
        fit = fits.get(label) or {}
        if fit.get("ok"):
            points = fit["points"]
            grid = np.linspace(points.temperature_c.min(),
                               points.temperature_c.max(), 300)
            ax.plot(grid, _two_state(grid, *fit["estimate"]), color=colour,
                    ls=dash, lw=1.6, label=label)
            fx.plot(points.temperature_c, points.fraction_unfolded, ".",
                    ms=3, color=colour, alpha=0.6)
            fx.plot(grid, _fraction(grid, fit["tm"], fit["dh"]),
                    color=colour, ls=dash, lw=1.6)
            for target in (ax, fx):
                target.axvline(fit["tm"], color=colour, ls="--", lw=0.8)
        else:
            ax.plot([], [], color=colour, ls=dash, label=f"{label} (no fit)")
        if has_ht and ht is not None:
            axes[2].plot(t, ht, lw=1, color=colour, ls=dash)
    ax.set_ylabel(unit)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=8, frameon=False, loc="upper left",
              bbox_to_anchor=(1.01, 1))
    fx.axhline(0, color="0.8", lw=0.6)
    fx.axhline(1, color="0.8", lw=0.6)
    fx.set_ylabel("Fraction unfolded")
    fx.spines[["top", "right"]].set_visible(False)
    bottom = axes[-1]
    if has_ht:
        if ht_max is not None:
            bottom.axhline(ht_max, color="tab:red", ls="--", lw=0.8)
        bottom.set_ylabel("HT (V)")
        bottom.spines[["top", "right"]].set_visible(False)
    bottom.set_xlabel("Temperature (°C)")
    fig.tight_layout()
    return fig


# --------------------------------------------------------------------------- #
# 6. Custom fitting: a fixed list of models
# --------------------------------------------------------------------------- #
#
# A list, not an equation box. An equation typed by a visitor and evaluated on
# a public server is a way in for arbitrary code, and a free choice of model
# invites trying until one fits. Each model states its equation, what each
# parameter is measured in (in terms of the units of x and y, which the app
# does not know), and its reference where one was checked; the common forms
# with no single paper behind them say so.

_STANDARD = ("A standard form; no single paper is behind it in this app's "
             "reading.")


@dataclasses.dataclass(frozen=True)
class FitModel:
    """One model of `FIT_MODELS`.

    ``units`` gives each parameter's unit in terms of x and y, ``x_like``
    names the parameters that are positions on the x axis (checked against
    the range of the data), and ``positive_x`` says the model is only
    defined for x > 0, in which case points at or below zero are left out
    and the screen says how many.
    """

    key: str
    name: str
    equation: str
    params: tuple
    units: tuple
    function: object
    guess: object
    lower: tuple
    upper: tuple
    x_like: tuple = ()
    positive_x: bool = False
    reference: str = _STANDARD


def _ends(x, y):
    order = np.argsort(x)
    return np.asarray(x, float)[order], np.asarray(y, float)[order]


def _x_at_half(x, y, low, high):
    """The x where y is closest to halfway between ``low`` and ``high``."""
    half = (low + high) / 2
    return float(x[int(np.argmin(np.abs(y - half)))])


def _guess_linear(x, y):
    slope, intercept = np.polyfit(x, y, 1)
    return [slope, intercept]


def _guess_quadratic(x, y):
    return list(np.polyfit(x, y, 2))


def _guess_decay(x, y):
    xs, ys = _ends(x, y)
    span = max(float(xs[-1] - xs[0]), 1e-12)
    return [float(ys[0] - ys[-1]), 3 / span, float(ys[-1])]


def _guess_rise(x, y):
    xs, ys = _ends(x, y)
    span = max(float(xs[-1] - xs[0]), 1e-12)
    return [float(ys[-1] - ys[0]), 3 / span, float(ys[0])]


def _guess_growth(x, y):
    xs, ys = _ends(x, y)
    positive = ys > 0
    if positive.sum() >= 2:
        rate, log_a = np.polyfit(xs[positive], np.log(ys[positive]), 1)
        return [float(np.exp(log_a)), float(rate)]
    return [float(np.nanmax(np.abs(ys))) or 1.0, 0.0]


def _guess_two_phase(x, y):
    amplitude, rate, plateau = _guess_decay(x, y)
    return [amplitude / 2, rate * 3, amplitude / 2, rate / 3, plateau]


def _guess_hyperbola(x, y):
    xs, ys = _ends(x, y)
    top = float(np.nanmax(ys))
    return [top, _x_at_half(xs, ys, 0.0, top) or float(np.median(xs))]


def _guess_hill(x, y):
    top, half = _guess_hyperbola(x, y)
    return [top, half, 1.0]


def _guess_four_pl(x, y):
    xs, ys = _ends(x, y)
    low, high = float(np.nanmin(ys)), float(np.nanmax(ys))
    rising = ys[-1] >= ys[0]
    mid = _x_at_half(xs, ys, low, high)
    return [low, high, mid if mid > 0 else float(np.median(xs)),
            1.0 if rising else -1.0]


def _guess_boltzmann(x, y):
    xs, ys = _ends(x, y)
    low, high = float(ys[0]), float(ys[-1])
    span = max(float(xs[-1] - xs[0]), 1e-12)
    return [low, high, _x_at_half(xs, ys, low, high), span / 10]


def _guess_logistic(x, y):
    xs, ys = _ends(x, y)
    top = float(np.nanmax(ys))
    span = max(float(xs[-1] - xs[0]), 1e-12)
    return [top, 8 / span, _x_at_half(xs, ys, 0.0, top)]


def _guess_gaussian(x, y):
    xs, ys = _ends(x, y)
    base = float(np.nanmedian(ys))
    peak = int(np.argmax(np.abs(ys - base)))
    span = max(float(xs[-1] - xs[0]), 1e-12)
    return [float(ys[peak] - base), float(xs[peak]), span / 10, base]


def _guess_power(x, y):
    xs, ys = _ends(x, y)
    keep = (xs > 0) & (ys > 0)
    if keep.sum() >= 2:
        b, log_a = np.polyfit(np.log(xs[keep]), np.log(ys[keep]), 1)
        return [float(np.exp(log_a)), float(b)]
    return [1.0, 1.0]


def _power(base, exponent):
    return np.power(np.clip(np.asarray(base, float), 1e-300, None), exponent)


_INF = np.inf

# The list. The screen's choices, the equations, units and references it
# prints are read from here; the table in MANUAL.md section 7d.5 is checked
# against it by a test.
FIT_MODELS = {model.key: model for model in (
    FitModel("linear", "Straight line", "y = a x + b", ("a", "b"),
             ("y/x", "y"), lambda x, a, b: a * x + b, _guess_linear,
             (-_INF, -_INF), (_INF, _INF)),
    FitModel("quadratic", "Second-order polynomial",
             "y = a x^2 + b x + c", ("a", "b", "c"), ("y/x^2", "y/x", "y"),
             lambda x, a, b, c: a * x ** 2 + b * x + c, _guess_quadratic,
             (-_INF,) * 3, (_INF,) * 3),
    FitModel("exp_decay", "One-phase exponential decay",
             "y = A exp(-k x) + C", ("A", "k", "C"), ("y", "1/x", "y"),
             lambda x, a, k, c: a * np.exp(-k * x) + c, _guess_decay,
             (-_INF, 0, -_INF), (_INF, _INF, _INF)),
    FitModel("exp_rise", "One-phase exponential rise to a plateau",
             "y = Y0 + A (1 - exp(-k x))", ("A", "k", "Y0"),
             ("y", "1/x", "y"),
             lambda x, a, k, y0: y0 + a * (1 - np.exp(-k * x)), _guess_rise,
             (-_INF, 0, -_INF), (_INF, _INF, _INF)),
    FitModel("exp_growth", "Exponential growth", "y = A exp(k x)",
             ("A", "k"), ("y", "1/x"),
             lambda x, a, k: a * np.exp(k * x), _guess_growth,
             (-_INF, -_INF), (_INF, _INF)),
    FitModel("two_phase_decay", "Two-phase exponential decay",
             "y = A1 exp(-k1 x) + A2 exp(-k2 x) + C",
             ("A1", "k1", "A2", "k2", "C"), ("y", "1/x", "y", "1/x", "y"),
             lambda x, a1, k1, a2, k2, c: (a1 * np.exp(-k1 * x)
                                           + a2 * np.exp(-k2 * x) + c),
             _guess_two_phase, (-_INF, 0, -_INF, 0, -_INF), (_INF,) * 5),
    FitModel("hyperbola", "Michaelis-Menten (one-site saturation)",
             "y = Ymax x / (K + x)", ("Ymax", "K"), ("y", "x"),
             lambda x, top, k: top * x / (k + x), _guess_hyperbola,
             (-_INF, 0), (_INF, _INF), x_like=("K",),
             reference="Michaelis L, Menten ML (1913) Die Kinetik der "
                       "Invertinwirkung. Biochem Z 49:333-369; English "
                       "translation: Johnson KA, Goody RS (2011) Biochemistry "
                       "50:8264-8269, doi:10.1021/bi201284u. The same "
                       "hyperbola is the one-site binding isotherm, with "
                       "Ymax as Bmax and K as Kd."),
    FitModel("hill", "Hill equation",
             "y = Ymax x^n / (K^n + x^n)", ("Ymax", "K", "n"),
             ("y", "x", ""),
             lambda x, top, k, n: top / (1 + _power(k / _power(x, 1), n)),
             _guess_hill, (-_INF, 0, 0), (_INF, _INF, _INF),
             x_like=("K",), positive_x=True,
             reference="Hill AV (1910) The possible effects of the "
                       "aggregation of the molecules of haemoglobin on its "
                       "dissociation curves. J Physiol 40:iv-vii."),
    FitModel("four_pl", "Four-parameter logistic (EC50 / IC50)",
             "y = bottom + (top - bottom) / (1 + (EC50 / x)^h)",
             ("bottom", "top", "EC50", "h"), ("y", "y", "x", ""),
             lambda x, bottom, top, ec50, h: bottom + (top - bottom)
             / (1 + _power(ec50 / _power(x, 1), h)),
             _guess_four_pl, (-_INF, -_INF, 0, -_INF), (_INF,) * 4,
             x_like=("EC50",), positive_x=True),
    FitModel("boltzmann", "Boltzmann sigmoid",
             "y = bottom + (top - bottom) / (1 + exp((x0 - x) / s))",
             ("bottom", "top", "x0", "s"), ("y", "y", "x", "x"),
             lambda x, bottom, top, x0, s: bottom + (top - bottom)
             / (1 + np.exp(np.clip((x0 - x) / s, -700, 700))),
             _guess_boltzmann, (-_INF,) * 4, (_INF,) * 4, x_like=("x0",)),
    FitModel("logistic", "Logistic growth",
             "y = K / (1 + exp(-r (x - x0)))", ("K", "r", "x0"),
             ("y", "1/x", "x"),
             lambda x, k, r, x0: k / (1 + np.exp(np.clip(-r * (x - x0),
                                                         -700, 700))),
             _guess_logistic, (-_INF, 0, -_INF), (_INF,) * 3,
             x_like=("x0",)),
    FitModel("gaussian", "Gaussian peak",
             "y = A exp(-(x - mu)^2 / (2 sigma^2)) + C",
             ("A", "mu", "sigma", "C"), ("y", "x", "x", "y"),
             lambda x, a, mu, sigma, c: a * np.exp(-(x - mu) ** 2
                                                   / (2 * sigma ** 2)) + c,
             _guess_gaussian, (-_INF, -_INF, 0, -_INF), (_INF,) * 4,
             x_like=("mu",)),
    FitModel("power", "Power law", "y = a x^b", ("a", "b"), ("y/x^b", ""),
             lambda x, a, b: a * _power(x, b), _guess_power,
             (-_INF, -_INF), (_INF, _INF), positive_x=True),
)}


def fit_model(key: str, x, y, *, low=None, high=None) -> dict:
    """Fit one model of `FIT_MODELS` to ``(x, y)`` by least squares.

    Only points with ``low <= x <= high`` are used when those are given,
    and, for a model defined only for x > 0, only points with x > 0; the
    result says how many were left out for that. Intervals are the estimate
    plus or minus the t quantile at `CONFIDENCE` times the standard error
    from the covariance matrix: they assume the model is nearly linear in
    its parameters near the optimum, which is false when the data barely
    constrain a parameter, and such an interval comes out wide. One that
    cannot be computed is "not determined", never zero.

    Returns a mapping with ``ok``, ``message``, ``parameters`` (a table:
    parameter, estimate, low, high, unit, note), ``n``, ``k``, ``r2``,
    ``aicc``, ``dropped`` and ``points`` (x, y, fitted, residual).
    """
    from scipy import optimize, stats

    model = FIT_MODELS[key]
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    keep = ~(np.isnan(x) | np.isnan(y))
    if low is not None:
        keep &= x >= low
    if high is not None:
        keep &= x <= high
    dropped = 0
    if model.positive_x:
        dropped = int((keep & (x <= 0)).sum())
        keep &= x > 0
    x, y = x[keep], y[keep]
    k = len(model.params)
    result = {"ok": False, "message": "", "n": int(len(x)), "k": k,
              "dropped": dropped, "model_key": key}
    if len(x) <= k:
        result["message"] = (f"{len(x)} points for {k} parameters: at least "
                             f"{k + 1} are needed.")
        return result
    if len(np.unique(x)) < min(k, 3):
        result["message"] = "Too few distinct x values for this model."
        return result
    start = np.clip(np.asarray(model.guess(x, y), float),
                    np.asarray(model.lower, float) + 1e-12,
                    np.asarray(model.upper, float) - 1e-12)
    try:
        with np.errstate(all="ignore"):
            estimate, covariance = optimize.curve_fit(
                model.function, x, y, p0=start,
                bounds=(model.lower, model.upper), maxfev=MAX_EVALUATIONS)
    except (RuntimeError, ValueError) as exc:
        result["message"] = f"The fit did not converge: {exc}"
        return result
    with np.errstate(all="ignore"):
        fitted = model.function(x, *estimate)
    residual = y - fitted
    ssr = float((residual ** 2).sum())
    total = float(((y - y.mean()) ** 2).sum())
    dof = len(x) - k
    determined = dof > 0 and np.all(np.isfinite(covariance))
    if determined:
        half = (stats.t.ppf(0.5 + CONFIDENCE / 2, dof)
                * np.sqrt(np.clip(np.diag(covariance), 0, None)))
    else:
        half = np.full(k, np.nan)
    rows = []
    for i, (name, unit) in enumerate(zip(model.params, model.units)):
        notes = []
        if not determined:
            notes.append("interval not determined")
        if name in model.x_like and not x.min() <= estimate[i] <= x.max():
            notes.append("outside the x range of the data: extrapolated")
        if (np.isfinite(model.lower[i]) and np.isclose(estimate[i], model.lower[i])) \
                or (np.isfinite(model.upper[i])
                    and np.isclose(estimate[i], model.upper[i])):
            notes.append("at the limit of the search")
        rows.append({"parameter": name, "estimate": float(estimate[i]),
                     "low": float(estimate[i] - half[i]),
                     "high": float(estimate[i] + half[i]),
                     "unit": unit, "note": "; ".join(notes)})
    if ssr > 0:
        aic = len(x) * math.log(ssr / len(x)) + 2 * k
        aicc = (aic + 2 * k * (k + 1) / (len(x) - k - 1)
                if len(x) - k - 1 > 0 else math.nan)
    else:
        aicc = math.nan
    result.update(ok=True, parameters=pd.DataFrame(rows),
                  estimate=tuple(float(v) for v in estimate),
                  r2=1 - ssr / total if total else math.nan, aicc=aicc,
                  points=pd.DataFrame({"x": x, "y": y, "fitted": fitted,
                                       "residual": residual}))
    return result


def figure_fits(datasets, fits: dict, x_label: str = "x", y_label: str = "y"):
    """Each dataset's points in its colour, each model's curve over them
    (one line style per model), and the residuals underneath.

    ``datasets`` is a sequence of ``(label, x, y)``; ``fits`` maps
    ``(label, model key)`` to a `fit_model` result.
    """
    import matplotlib.pyplot as plt

    fig, (ax, rx) = plt.subplots(2, 1, figsize=(8, 6.2), sharex=True,
                                 gridspec_kw={"height_ratios": [3, 1.2]})
    keys = list(dict.fromkeys(key for _label, key in fits))
    dashes = ["-", "--", ":", "-."]
    for index, (label, x, y) in enumerate(datasets):
        colour = spectrum_style(index)["colour"]
        ax.plot(x, y, "o", ms=4, color=colour, alpha=0.75, label=label)
        for m, key in enumerate(keys):
            fit = fits.get((label, key))
            if not fit or not fit["ok"]:
                continue
            points = fit["points"]
            grid = np.linspace(points.x.min(), points.x.max(), 300)
            model = FIT_MODELS[key]
            with np.errstate(all="ignore"):
                curve = model.function(grid, *fit["estimate"])
            ax.plot(grid, curve, color=colour, ls=dashes[m % len(dashes)],
                    lw=1.5, label=f"{label}: {model.name}"
                    if len(keys) > 1 or len(datasets) > 1 else model.name)
            rx.plot(points.x, points.residual, "o", ms=3, color=colour,
                    alpha=0.75)
    rx.axhline(0, color="0.5", lw=0.8)
    ax.set_ylabel(y_label)
    rx.set_ylabel("Residual")
    rx.set_xlabel(x_label)
    for target in (ax, rx):
        target.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=7, frameon=False, loc="upper left",
              bbox_to_anchor=(1.01, 1))
    fig.tight_layout()
    return fig
