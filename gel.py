"""
gel - lanes, bands and relative band areas on an SDS-PAGE gel image.

A port of `gel_quant.ipynb`, the notebook this was written and validated in,
December 2026, on a single gel (15 lanes, Pierce unstained marker in lane 1,
lanes 4 and 5 empty) imaged twice: the raw 16-bit TIFF from a Bio-Rad Gel Doc
EZ and an 8-bit RGB PNG export of the same gel. The functions below are the
notebook's, with the algorithm unchanged. What changed is around them: the
numbers the notebook wrote inline as tuning values are named constants here,
with the same values, so the provenance register can say what each is worth;
the column names and notes are in English; and the pipeline is split into
stages so that the slow one, the rolling-ball background, can be cached on its
own and is not recomputed when only a detection threshold moves.

What it does, in order:

1. Reads the image (TIFF through tifffile, anything else through Pillow) and
   averages colour channels to grey.
2. Decides whether bands are darker or lighter than the background, from the
   skew of the residuals after a median filter.
3. Finds the lanes: a filter that keeps horizontal structures (bands) and
   drops vertical ones (the gel edges), peaks of its column profile, and a
   grid of N evenly spaced lanes fitted to those peaks. A lane with no clear
   band is placed by interpolation between its neighbours.
4. Subtracts a rolling-ball background whose radius follows the lane spacing.
5. Finds the marker bands and fits log10(MW) against Rf with a polynomial of
   order 2 (order 1 under four bands). The match is checked, and called
   doubtful when a chosen peak looks like noise or the fit is poor
   (`check_ladder`, not in the notebook); the positions can be typed in.
6. Finds the bands of every lane, integrates each above a local straight
   baseline, and flags faint, saturated and out-of-range bands. "Faint" is
   judged against a noise reference measured on the profiles of the empty
   lanes (`profile_noise`, not in the notebook).

**What the numbers are.** A band's area is a relative quantity in arbitrary
units: comparable between bands of the same image, not a mass and not a
concentration, because there is no standard curve. A band's molecular weight
is derived from the marker calibration, not measured: it inherits the
marker's own accuracy, and for a prestained marker that accuracy is the
vendor's apparent molecular weight in one buffer system.

**What it does not correct.** Smiling: the calibration comes from the marker
lane alone, so a lane far from the marker on a gel that ran unevenly gets a
shifted molecular weight.

**Where it departs from the notebook**, both in "Additions to the notebook"
below: the marker check, which warns and changes nothing, with positions
that can be typed in, and the noise reference, which the
notebook took from the bands detected in the empty lanes and which therefore
vanished at a high detection threshold. The lanes, the calibration, the band
positions, areas and count are the notebook's; on the validation gel, only
the "faint" notes differ.

Tested on the gel named above only. Any other imager, stain or gel format is
untested; the control figures exist so that a wrong lane grid or a wrong
analysed zone is seen rather than trusted.
"""

from __future__ import annotations

import dataclasses
import io
import pathlib

import numpy as np
import pandas as pd

__version__ = "2026.12.07b"

__all__ = [
    "LADDERS", "CUSTOM_LADDER", "DETECT_FRAC", "TOP_MARGIN", "BOTTOM_MARGIN",
    "MIN_PROM_SIGMA", "MIN_REL_AREA", "ROLLING_BALL_FACTOR",
    "ROLLING_BALL_MIN_RADIUS", "HALF_WIDTH_FRACTION", "HALF_WINDOW_FRACTION",
    "LANE_PEAK_MIN_REL", "FAINT_FACTOR", "LADDER_EDGE_TOLERANCE",
    "MARKER_MIN_REL_PROMINENCE", "MARKER_MAX_ERROR_PCT", "ladder_fit_error",
    "check_ladder", "profile_noise",
    "GelError", "GelParams", "GelResult", "BAND_COLUMNS", "CALIBRATION_COLUMNS",
    "load_image", "bands_are_dark", "saturation_mask", "signal_image",
    "band_map", "find_lanes", "lane_profile", "robust_sigma", "find_ladder",
    "quantify_lane", "parse_numbers", "analyze", "figure_lanes",
    "figure_zone", "figure_summary", "__version__",
]


# --------------------------------------------------------------------------
# Molecular-weight markers
# --------------------------------------------------------------------------
# The two the laboratory uses, from the top of the gel to the bottom. Each
# value list was checked on 2026-12-07 against the manufacturer's product page
# (the "Molecular Weight" specification line), cited in `source`. A marker not
# listed here is typed in by hand on the screen, which is the honest default
# for a product nobody has checked.
LADDERS = {
    "Pierce Unstained Protein MW Marker (Thermo 26610)": {
        "kda": (116.0, 66.2, 45.0, 35.0, 25.0, 18.4, 14.4),
        "prestained": False,
        "source": "Thermo Scientific product page for catalogue number "
                  "26610, specification 'Molecular Weight: 116, 66.2, 45, 35, "
                  "25, 18.4, 14.4 kDa', a mixture of seven native proteins. "
                  "https://www.thermofisher.com/order/catalog/product/26610",
    },
    "PageRuler Plus Prestained Protein Ladder (Thermo 26619)": {
        "kda": (250.0, 130.0, 100.0, 70.0, 55.0, 35.0, 25.0, 15.0, 10.0),
        "prestained": True,
        "source": "Thermo Scientific product page for catalogue number "
                  "26619, specification 'Molecular Weight: 250, 130, 100, 70, "
                  "55, 35, 25, 15, 10 kDa', nine proteins stained blue, "
                  "orange (70 and 25 kDa) and green (10 kDa). "
                  "https://www.thermofisher.com/order/catalog/product/26619",
        "note": "Apparent molecular weights. The same product page says that "
                "coupling a dye shifts a protein's mobility, that these "
                "values were calibrated in the Tris-glycine Laemmli system, "
                "and that mobility may differ in other buffer and gel "
                "systems. A molecular weight read off this marker on a "
                "Bis-Tris or Tricine gel inherits that difference.",
    },
}

# The selector entry for a marker typed by hand.
CUSTOM_LADDER = "Other marker (type the values)"


# --------------------------------------------------------------------------
# Tuning values
# --------------------------------------------------------------------------
# Every one of these was written inline in the notebook, with these values.
# Naming them changes no result. Those the register calls "observed here" were
# set while developing the notebook on the single gel named in the module
# docstring and are not validated on anything else.

# Horizontal band, as fractions of the image height, searched for lanes and
# for the marker bands when no explicit vertical range is given.
DETECT_FRAC = (0.33, 0.73)
# The analysed zone runs from this many median marker-band gaps above the top
# marker band to this many below the bottom one (staying above the dye front).
TOP_MARGIN = 0.8
BOTTOM_MARGIN = 0.7
# A peak is a band when its prominence exceeds this many times the robust
# noise of the lane profile. 30 keeps only clear bands.
MIN_PROM_SIGMA = 20
# Final filter: a band whose area is under this fraction of the strongest band
# of the gel is dropped. Zero keeps everything.
MIN_REL_AREA = 0.0
# Rolling-ball radius, as a fraction of the lane spacing, and its floor in px.
ROLLING_BALL_FACTOR = 0.8
ROLLING_BALL_MIN_RADIUS = 15
# Half-width of the strip integrated across a lane, as a fraction of the lane
# spacing (0.28, so the strip is 56 per cent of the spacing), and its floor.
HALF_WIDTH_FRACTION = 0.28
MIN_HALF_WIDTH = 3
# Half-window along the lane over which one band is integrated, as a fraction
# of the lane spacing, and its floor.
HALF_WINDOW_FRACTION = 0.33
MIN_HALF_WINDOW = 4
# Column-profile peaks weaker than this fraction of the strongest are ignored
# when fitting the lane grid.
LANE_PEAK_MIN_REL = 0.03
# A band under this multiple of the noise reference is called faint.
FAINT_FACTOR = 2
# A band further than this many marker gaps outside the marker's first and
# last bands has an extrapolated molecular weight.
LADDER_EDGE_TOLERANCE = 0.25

# Marker check. The notebook takes the most prominent peaks of the marker lane
# as its bands and nothing tells it when one of them is noise. A chosen peak
# weaker than this fraction of the median prominence of the chosen peaks is
# probably not a marker band (on the validation gel, the weakest real marker
# band sits at 0.50 of that median and the strongest peak left out at 0.04),
# and a calibration that misses a marker value by more than this many per
# cent is suspect. Either makes the match "doubtful": the screen warns, and
# the remedy is the user's, fewer marker values, another zone, or the
# positions typed in. Nothing is re-matched automatically: on a synthetic gel
# a re-match by best fit picked the wrong bands at 4.5 per cent error, because
# a quadratic in log MW fits almost any descending series of peaks.
MARKER_MIN_REL_PROMINENCE = 0.2
MARKER_MAX_ERROR_PCT = 10.0

# Column order of the two tables, named once for the screen, the CSVs and the
# tests.
BAND_COLUMNS = ["band", "lane", "y_px", "Rf", "MW_kDa", "area",
                "saturated_px", "pct_lane", "note"]
CALIBRATION_COLUMNS = ["MW_kDa", "y_px", "Rf", "MW_fitted_kDa", "error_pct"]


class GelError(ValueError):
    """An analysis that cannot go on, with a message a user can act on."""


# --------------------------------------------------------------------------
# The notebook's functions, algorithm unchanged
# --------------------------------------------------------------------------

def load_image(source, name: str | None = None):
    """The image in grey levels (float), and its bit depth.

    ``source`` is a path, or the bytes of a file with ``name`` giving its
    extension. TIFF goes through tifffile, which keeps 16 bits; anything else
    through Pillow. Colour channels are averaged.
    """
    from PIL import Image

    if isinstance(source, (bytes, bytearray)):
        suffix = pathlib.Path(name or "").suffix.lower()
        handle = io.BytesIO(source)
    else:
        suffix = pathlib.Path(source).suffix.lower()
        handle = source
    if suffix in (".tif", ".tiff"):
        import tifffile
        with tifffile.TiffFile(handle) as tf:
            page = tf.pages[0]
            arr = page.asarray()
            bits = page.bitspersample
    else:
        arr = np.array(Image.open(handle))
        bits = 16 if arr.dtype == np.uint16 else 8
    arr = arr.astype(float)
    if arr.ndim == 3:
        arr = arr[..., :3].mean(axis=2)
    if arr.ndim != 2:
        raise GelError("This file does not read as a single 2D image.")
    return arr, int(bits)


def bands_are_dark(arr, polarity="auto"):
    """True when bands have lower values than the background."""
    from scipy.ndimage import median_filter
    from scipy.stats import skew

    if polarity in ("dark", "light"):
        return polarity == "dark"
    h, w = arr.shape
    c = arr[int(.3 * h):int(.75 * h), int(.15 * w):int(.85 * w)][::2, ::2]
    resid = c - median_filter(c, size=25)
    return bool(skew(resid.ravel()) < 0)


def saturation_mask(arr, bits, dark):
    """Pixels at the extreme value on the band side (saturated)."""
    if dark:
        return arr <= (1 if bits == 8 else 0)
    return arr >= (2 ** bits - 1) - (1 if bits == 8 else 0)


def signal_image(arr, dark, radius):
    """Oriented signal (band = high value), rolling-ball background, and the
    signal minus the background."""
    from scipy.ndimage import median_filter
    from skimage.restoration import rolling_ball

    s = (arr.max() - arr) if dark else (arr - arr.min())
    s = median_filter(s, size=3)
    bg = rolling_ball(s, radius=radius)
    return s, bg, s - bg


def band_map(s, width):
    """Bring out horizontal structures (bands), ignore the gel's vertical edges."""
    from scipy.ndimage import gaussian_filter

    g = gaussian_filter(s, sigma=(1.5, 0.008 * width))
    return np.clip(-np.gradient(np.gradient(g, axis=0), axis=0), 0, None)


def find_lanes(s, n_lanes, x_range, rows, min_rel=LANE_PEAK_MIN_REL):
    """Find the columns carrying bands, then fit a grid of n_lanes lanes to them.
    A lane with no clear band is placed by interpolation between its neighbours."""
    from scipy.ndimage import uniform_filter1d
    from scipy.signal import find_peaks

    x0, x1 = x_range
    hp = uniform_filter1d(band_map(s, s.shape[1])[rows[0]:rows[1], x0:x1].mean(axis=0), 5)
    pk, pr = find_peaks(hp, prominence=0, distance=8)
    if len(pk) == 0:
        raise GelError("No band-like structure found in the search zone, so "
                       "no lane could be placed. Check the vertical detection "
                       "zone, or give the lane centres by hand.")
    keep = pr["prominences"] >= min_rel * pr["prominences"].max()
    p, wgt = pk[keep].astype(float), pr["prominences"][keep]
    width = x1 - x0
    best = (-np.inf, None, None)
    for sp in np.arange(0.3 * width / n_lanes, width / (n_lanes - 1), 0.1):
        tol = 0.3 * sp
        starts = np.arange(p.min() - (n_lanes - 1) * sp, p.max() + 0.5, 0.5)
        starts = starts[(starts >= 0) & (starts + (n_lanes - 1) * sp <= width - 1)]
        if len(starts) == 0:
            continue
        k = np.clip(np.round((p[None, :] - starts[:, None]) / sp), 0, n_lanes - 1)
        d = np.abs(p[None, :] - (starts[:, None] + k * sp))
        score = (wgt[None, :] * np.clip(1 - (d / tol) ** 2, 0, None)).sum(axis=1)
        j = int(np.argmax(score))
        if score[j] > best[0]:
            best = (score[j], sp, starts[j])
    _, sp, st = best
    if sp is None:
        raise GelError(f"No grid of {n_lanes} lanes fits in the search zone. "
                       "Check the number of lanes and the horizontal range.")
    grid = st + sp * np.arange(n_lanes)
    centers, found = grid.copy(), np.zeros(n_lanes, bool)
    for i, g in enumerate(grid):
        d = np.abs(p - g)
        if d.min() <= 0.35 * sp:
            centers[i], found[i] = p[np.argmin(d)], True
    idx = np.arange(n_lanes)
    if found.sum() >= 2:
        f = idx[found]
        inner = ~found & (idx > f.min()) & (idx < f.max())
        centers[inner] = np.interp(idx[inner], f, centers[found])
        centers[idx < f.min()] = centers[f.min()] - sp * (f.min() - idx[idx < f.min()])
        centers[idx > f.max()] = centers[f.max()] + sp * (idx[idx > f.max()] - f.max())
    return np.round(centers + x0).astype(int), sp, found, hp


def lane_profile(S, c, hw):
    return S[:, c - hw:c + hw + 1].mean(axis=1)


def robust_sigma(seg):
    d = np.diff(seg)
    return 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2)


def find_ladder(prof, n_bands, rows):
    from scipy.signal import find_peaks

    seg = prof[rows[0]:rows[1]]
    pk, pr = find_peaks(seg, prominence=0, distance=5)
    top = pk[np.argsort(pr["prominences"])[::-1][:n_bands]]
    return np.sort(top) + rows[0]


def quantify_lane(prof, y_range, half_window, min_prom, hw):
    """Peaks of the profile and the area of each band above a local baseline."""
    from scipy.signal import find_peaks

    y0, y1 = y_range
    seg = prof[y0:y1]
    pk, pr = find_peaks(seg, prominence=min_prom, distance=max(4, half_window // 2))
    out = []
    for k, l, r in zip(pk, pr["left_bases"], pr["right_bases"]):
        l, r = max(l, k - half_window), min(r, k + half_window)
        l = l + int(np.argmin(seg[l:k + 1]))
        r = k + int(np.argmin(seg[k:r + 1]))
        base = np.interp(np.arange(l, r + 1), [l, r], [seg[l], seg[r]])
        area = np.clip(seg[l:r + 1] - base, 0, None).sum() * (2 * hw + 1)
        out.append(dict(y_px=k + y0, y_from=l + y0, y_to=r + y0, area=area))
    return out


# --------------------------------------------------------------------------
# Additions to the notebook
# --------------------------------------------------------------------------
# Three places where gel.py departs from gel_quant.ipynb (the third, marker
# positions typed in, is a parameter of `analyze`), each kept apart from
# the notebook's own functions above so that the departure is visible.

def ladder_fit_error(ys, kda) -> float:
    """Largest calibration error, in per cent, if these peaks are the marker.

    The same fit as the analysis, log10(MW) against position, order 2 from
    four bands. Computed on the pixel position rescaled to 0-1 rather than on
    Rf: Rf is an affine function of the position, a polynomial fit is
    unchanged by an affine change of variable, so the error is the one the
    calibration table will show, without needing the analysed zone, which
    itself depends on which peaks are the marker.
    """
    ys, kda = np.asarray(ys, float), np.asarray(kda, float)
    span = max(ys[-1] - ys[0], 1.0)
    x = (ys - ys[0]) / span
    coef = np.polyfit(x, np.log10(kda), 2 if len(kda) >= 4 else 1)
    fitted = 10 ** np.polyval(coef, x)
    return float(np.max(np.abs(100 * (fitted - kda) / kda)))


def check_ladder(prof, ys, kda, rows) -> tuple[str, list[str], float]:
    """Whether these peaks look like the marker bands, and why not.

    Returns ``(status, reasons, error)``: "ok" or "doubtful", the reasons in
    words for the screen, and the largest calibration error in per cent.
    Checks, never changes, the choice: the notebook's, or the user's typed
    positions. A doubtful match is not proof of a wrong one, and an "ok" is not
    proof of a right one: a spot as strong as a band, standing in for a faint
    marker band, passes both checks. The orange marks on the zone figure are
    the check that catches it.
    """
    from scipy.signal import peak_prominences

    ys = np.asarray(ys, int)
    error = ladder_fit_error(ys, kda)
    reasons = []
    seg = prof[rows[0]:rows[1]]
    inside = (ys >= rows[0]) & (ys < rows[1])
    if inside.all() and len(ys) > 1:
        prom = peak_prominences(seg, ys - rows[0])[0]
        median = float(np.median(prom))
        weak = [(y, w) for y, w in zip(ys, prom)
                if median > 0 and w < MARKER_MIN_REL_PROMINENCE * median]
        for y, w in weak:
            reasons.append(
                f"the peak at y = {y} px is {w / median:.2f} times as "
                f"prominent as the median marker band, more like noise than a "
                f"band (a marker band outside the detection zone, or a real "
                f"but very faint one)")
    if error > MARKER_MAX_ERROR_PCT:
        reasons.append(f"the calibration misses a marker value by "
                       f"{error:.1f} %, above {MARKER_MAX_ERROR_PCT:g} %")
    return ("doubtful" if reasons else "ok"), reasons, error


def profile_noise(S, centers, empty_lanes, hw, y_range, half_window) -> float:
    """The noise reference, measured on the empty lanes themselves.

    Every local maximum of each empty lane's profile inside the analysed zone
    is integrated exactly as a band would be (`quantify_lane` with no
    prominence threshold), and the largest area is the reference. The notebook
    took the largest area among the bands *detected* in those lanes, which
    depends on the detection threshold: with a high one, nothing is detected,
    the reference is zero and no band can be called faint. This does not
    depend on the threshold. It is never smaller than the notebook's, up to
    the rounding of the band table: scipy applies the minimum distance between
    peaks before the prominence threshold, so the peaks detected at any
    threshold are among these, with the same bases and the same areas.
    """
    areas = [b["area"]
             for lane in empty_lanes
             for b in quantify_lane(lane_profile(S, centers[lane - 1], hw),
                                    y_range, half_window, 0, hw)]
    return float(max(areas)) if areas else 0.0


# --------------------------------------------------------------------------
# The pipeline: the notebook's cells, in their order
# --------------------------------------------------------------------------

def parse_numbers(text: str) -> tuple[float, ...]:
    """Numbers from a comma-, semicolon- or space-separated string.

    Used for the marker values and the lane centres a user types. Raises
    `GelError` naming the token it could not read, rather than skipping it.
    """
    out = []
    for token in str(text or "").replace(";", " ").replace(",", " ").split():
        try:
            out.append(float(token))
        except ValueError:
            raise GelError(f"'{token}' is not a number.") from None
    return tuple(out)


@dataclasses.dataclass(frozen=True)
class GelParams:
    """The notebook's parameter cell. Lanes are numbered from 1, left to right.

    ``None`` means automatic for the optional ones, as in the notebook.
    Frozen and made of tuples so that it can key a cache.
    """

    n_lanes: int
    ladder_kda: tuple
    ladder_lane: int = 1
    empty_lanes: tuple = ()
    lane_centers: tuple | None = None
    ladder_positions: tuple | None = None
    x_range: tuple | None = None
    y_range: tuple | None = None
    polarity: str = "auto"
    lane_width: float | None = None
    detect_frac: tuple = DETECT_FRAC
    top_margin: float = TOP_MARGIN
    bottom_margin: float = BOTTOM_MARGIN
    min_prom_sigma: float = MIN_PROM_SIGMA
    min_rel_area: float = MIN_REL_AREA

    def problems(self) -> list[str]:
        """What makes these parameters unusable, before any pixel is read."""
        out = []
        if self.n_lanes < 2:
            out.append("At least two lanes are needed, the marker included.")
        if not 1 <= self.ladder_lane <= self.n_lanes:
            out.append(f"The marker lane must be between 1 and {self.n_lanes}.")
        if len(self.ladder_kda) < 2:
            out.append("The marker needs at least two molecular weights.")
        elif any(v <= 0 for v in self.ladder_kda):
            out.append("Marker molecular weights must be positive.")
        elif list(self.ladder_kda) != sorted(self.ladder_kda, reverse=True):
            out.append("Give the marker values from the top of the gel to the "
                       "bottom, largest first.")
        if self.ladder_lane in self.empty_lanes:
            out.append("The marker lane cannot also be an empty lane.")
        if self.lane_centers is not None:
            if len(self.lane_centers) != self.n_lanes:
                out.append(f"{len(self.lane_centers)} lane centres given for "
                           f"{self.n_lanes} lanes.")
            elif list(self.lane_centers) != sorted(self.lane_centers):
                out.append("Give the lane centres from left to right.")
        if self.ladder_positions is not None:
            if len(self.ladder_positions) != len(self.ladder_kda):
                out.append(f"{len(self.ladder_positions)} marker positions "
                           f"given for {len(self.ladder_kda)} marker values.")
            elif list(self.ladder_positions) != sorted(set(self.ladder_positions)):
                out.append("Give the marker positions from the top of the "
                           "gel down, each once.")
        if self.polarity not in ("auto", "dark", "light"):
            out.append("Polarity is auto, dark or light.")
        return out


@dataclasses.dataclass
class GelResult:
    """Everything one analysis produced, as far as it got.

    ``error`` is set when the analysis stopped: after the lanes were placed,
    so the lane figure can still be drawn to show why. ``display`` is the
    oriented signal before background subtraction, kept in float32 for the
    figures, ``background`` the rolling-ball background in the same type.
    ``noise`` is the reference that decides "faint", measured on the empty
    lanes' profiles (`profile_noise`); ``noise_detected`` is the notebook's,
    from the bands detected in them, kept to be shown beside it.
    ``ladder_match`` is "ok" or "doubtful", with ``ladder_reasons``
    (`check_ladder`).
    """

    params: GelParams
    shape: tuple
    bits: int
    dark: bool
    rows_detect: tuple
    centers: np.ndarray
    spacing: float
    found: np.ndarray
    hw: int
    half_window: int
    radius: int
    display: np.ndarray
    lo: float
    hi: float
    background: np.ndarray | None = None
    error: str | None = None
    ladder_y: np.ndarray | None = None
    gap: float | None = None
    y_range: tuple | None = None
    coef: np.ndarray | None = None
    calibration: pd.DataFrame | None = None
    bands: pd.DataFrame | None = None
    main: pd.DataFrame | None = None
    noise: float | None = None
    noise_detected: float | None = None
    ladder_match: str | None = None
    ladder_reasons: list | None = None
    ladder_error: float | None = None

    @property
    def saturated_lanes(self) -> list[int]:
        if self.bands is None or not len(self.bands):
            return []
        return sorted(self.bands.loc[self.bands.saturated_px > 0, "lane"]
                      .unique().tolist())

    def to_rf(self, y):
        y0, y1 = self.y_range
        return (np.asarray(y, float) - y0) / (y1 - y0)

    def mw_of(self, y):
        return 10 ** np.polyval(self.coef, self.to_rf(y))


def _note(r, p: GelParams, ladder_y, gap, noise) -> str:
    f = []
    if r.lane in p.empty_lanes:
        f.append("empty lane (noise reference)")
    if (r.y_px < ladder_y[0] - LADDER_EDGE_TOLERANCE * gap
            or r.y_px > ladder_y[-1] + LADDER_EDGE_TOLERANCE * gap):
        f.append("outside the marker range, MW extrapolated")
    if noise and r.area < FAINT_FACTOR * noise and r.lane not in p.empty_lanes:
        f.append(f"faint (< {FAINT_FACTOR:g}x noise)")
    if r.saturated_px > 0:
        f.append("saturated pixels: area underestimated")
    return "; ".join(f)


def analyze(arr, bits: int, p: GelParams, signal=signal_image) -> GelResult:
    """Run the notebook on one image, stage by stage.

    ``signal`` is `signal_image` or anything with its signature; the app
    passes a cached wrapper so that the rolling ball, which takes seconds on a
    megapixel image, is computed once per image, polarity and radius.

    Raises `GelError` on parameters that cannot work. A failure after the
    lanes are placed (the marker not found as expected) is returned in
    ``error`` instead, with the lanes, so that the screen can show them.
    """
    problems = p.problems()
    if problems:
        raise GelError(" ".join(problems))
    H, W = arr.shape
    dark = bands_are_dark(arr, p.polarity)
    sat = saturation_mask(arr, bits, dark)
    rows_detect = tuple(p.y_range) if p.y_range else (
        int(p.detect_frac[0] * H), int(p.detect_frac[1] * H))
    xr = tuple(p.x_range) if p.x_range else (0, W)
    if rows_detect[1] - rows_detect[0] < 10 or xr[1] - xr[0] < 2 * p.n_lanes:
        raise GelError("The search zone is too small to hold the lanes.")
    s_or = (arr.max() - arr) if dark else (arr - arr.min())

    # Lanes
    if p.lane_centers is not None:
        centers = np.asarray(p.lane_centers, int)
        spacing = float(np.median(np.diff(centers)))
        found = np.ones(p.n_lanes, bool)
    else:
        centers, spacing, found, _ = find_lanes(s_or, p.n_lanes, xr, rows_detect)
    hw = (max(MIN_HALF_WIDTH, int(round(p.lane_width / 2))) if p.lane_width
          else max(MIN_HALF_WIDTH, int(round(HALF_WIDTH_FRACTION * spacing))))
    half_window = max(MIN_HALF_WINDOW, int(round(HALF_WINDOW_FRACTION * spacing)))
    if centers.min() - hw < 0 or centers.max() + hw >= W:
        raise GelError("A lane strip runs off the image. Check the lane "
                       "centres and the lane width.")
    radius = max(ROLLING_BALL_MIN_RADIUS, int(round(ROLLING_BALL_FACTOR * spacing)))
    raw_s, bg, S = signal(arr, dark, radius)
    lo_, hi_ = np.percentile(
        raw_s[rows_detect[0]:rows_detect[1], centers[0]:centers[-1]], [1, 99.9])
    res = GelResult(params=p, shape=(H, W), bits=bits, dark=dark,
                    rows_detect=rows_detect, centers=centers,
                    spacing=float(spacing), found=found, hw=hw,
                    half_window=half_window, radius=radius,
                    display=np.asarray(raw_s, np.float32), lo=float(lo_),
                    hi=float(hi_), background=np.asarray(bg, np.float32))

    # Marker and calibration
    mw = np.asarray(p.ladder_kda, float)
    lad_prof = lane_profile(S, centers[p.ladder_lane - 1], hw)
    if p.ladder_positions is not None:
        ladder_y = np.asarray(p.ladder_positions, int)
    else:
        ladder_y = find_ladder(lad_prof, len(mw), rows_detect)
    if len(ladder_y) == len(mw):
        res.ladder_match, res.ladder_reasons, res.ladder_error = check_ladder(
            lad_prof, ladder_y, mw, rows_detect)
    if len(ladder_y) != len(mw):
        res.error = (f"{len(ladder_y)} bands found in the marker lane for "
                     f"{len(mw)} expected. Widen the vertical detection zone "
                     f"or set the vertical range so that every marker band "
                     f"sits inside it, or remove from the marker list the "
                     f"bands that are off the gel.")
        return res
    gap = float(np.median(np.diff(ladder_y)))
    y_range = tuple(p.y_range) if p.y_range else (
        max(0, int(ladder_y[0] - p.top_margin * gap)),
        min(H - 1, int(ladder_y[-1] + p.bottom_margin * gap)))
    res.ladder_y, res.gap, res.y_range = ladder_y, gap, y_range
    rf_lad = res.to_rf(ladder_y)
    res.coef = np.polyfit(rf_lad, np.log10(mw), 2 if len(mw) >= 4 else 1)
    calib = pd.DataFrame({"MW_kDa": mw, "y_px": ladder_y, "Rf": rf_lad.round(3),
                          "MW_fitted_kDa": res.mw_of(ladder_y).round(1)})
    calib["error_pct"] = (100 * (calib.MW_fitted_kDa - mw) / mw).round(1)
    res.calibration = calib[CALIBRATION_COLUMNS]

    # Bands
    rows = []
    for i, c in enumerate(centers, start=1):
        if i == p.ladder_lane:
            continue
        prof = lane_profile(S, c, hw)
        min_prom = p.min_prom_sigma * robust_sigma(prof[y_range[0]:y_range[1]])
        for b in quantify_lane(prof, y_range, half_window, min_prom, hw):
            n_sat = int(sat[b["y_from"]:b["y_to"] + 1, c - hw:c + hw + 1].sum())
            rows.append(dict(lane=i, y_px=b["y_px"],
                             Rf=round(float(res.to_rf(b["y_px"])), 3),
                             MW_kDa=round(float(res.mw_of(b["y_px"])), 1),
                             area=round(b["area"]), saturated_px=n_sat))
    bands = pd.DataFrame(rows, columns=["lane", "y_px", "Rf", "MW_kDa", "area",
                                        "saturated_px"])
    if p.min_rel_area and len(bands):
        bands = bands[bands.area >= p.min_rel_area * bands.area.max()].reset_index(drop=True)
    bands["pct_lane"] = (100 * bands.area / bands.groupby("lane").area.transform("sum")).round(1)
    # The notebook's reference, kept to be shown beside the one used.
    detected = bands.loc[bands.lane.isin(p.empty_lanes), "area"].max() if p.empty_lanes else np.nan
    res.noise_detected = 0.0 if pd.isna(detected) else float(detected)
    noise = profile_noise(S, centers, p.empty_lanes, hw, y_range, half_window)
    bands["note"] = [_note(r, p, ladder_y, gap, noise) for r in bands.itertuples()]
    # The number the summary figure writes beside each band, so that a band
    # on the picture is found in the table without counting.
    bands.insert(0, "band", np.arange(1, len(bands) + 1))
    res.bands = bands[BAND_COLUMNS]
    res.noise = float(noise)
    real = bands[~bands.lane.isin(p.empty_lanes)]
    res.main = (real.loc[real.groupby("lane").area.idxmax()].reset_index(drop=True)
                if len(real) else real.iloc[0:0])
    return res


# --------------------------------------------------------------------------
# Figures, from a result and nothing else
# --------------------------------------------------------------------------

def _gel_axes(ax, res: GelResult, aspect="equal"):
    ax.imshow(res.display, cmap="gray_r", vmin=res.lo, vmax=res.hi, aspect=aspect)


def figure_lanes(res: GelResult):
    """Lane control: each rectangle should sit on a lane. Dashed lanes had no
    clear band and were placed by interpolation."""
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(9, 5))
    _gel_axes(ax, res)
    r0, r1 = res.rows_detect
    for i, c in enumerate(res.centers):
        ax.add_patch(plt.Rectangle((c - res.hw, r0), 2 * res.hw, r1 - r0,
                                   fill=False, ec="tab:red", lw=0.8,
                                   ls="-" if res.found[i] else "--"))
        ax.text(c, r0 - 8, str(i + 1), color="tab:red", ha="center",
                va="bottom", fontsize=8)
    ax.set_xlim(res.centers[0] - 2 * res.spacing, res.centers[-1] + 2 * res.spacing)
    ax.set_ylim(r1 + res.spacing, r0 - res.spacing)
    ax.set_title("Lane control")
    return fig


def figure_zone(res: GelResult):
    """The zone actually analysed, lane by lane."""
    import matplotlib.pyplot as plt

    height = res.shape[0]
    y0, y1 = res.y_range
    fig, ax = plt.subplots(figsize=(9, 5))
    _gel_axes(ax, res)
    for i, c in enumerate(res.centers):
        ax.add_patch(plt.Rectangle((c - res.hw, y0), 2 * res.hw, y1 - y0,
                                   fill=False, ec="tab:blue", lw=0.8))
        ax.text(c, y0 - 6, str(i + 1), color="tab:blue", ha="center",
                va="bottom", fontsize=8)
    ax.set_xlim(res.centers[0] - 2 * res.spacing, res.centers[-1] + 2 * res.spacing)
    ax.set_ylim(min(height - 1, y1 + 2 * res.gap), max(0, y0 - 2 * res.gap))
    lad = res.centers[res.params.ladder_lane - 1]
    for y, m in zip(res.ladder_y, res.params.ladder_kda):
        ax.plot([lad - res.hw, lad + res.hw], [y, y], color="tab:orange", lw=1.2)
        ax.text(lad - res.hw - 3, y, f"{m:g}", color="tab:orange", fontsize=7,
                ha="right", va="center")
    ax.set_title("Analysed zone, and the marker bands as matched (orange, kDa)")
    return fig


def figure_summary(res: GelResult):
    """The notebook's final figure, with each band's number beside it."""
    import matplotlib.pyplot as plt

    p, bands, main = res.params, res.bands, res.main
    centers, spacing, hw, gap = res.centers, res.spacing, res.hw, res.gap
    y0, y1 = res.y_range
    mw = np.asarray(p.ladder_kda, float)
    fig = plt.figure(figsize=(10, 7.5))
    gs = fig.add_gridspec(2, 3, height_ratios=[1.3, 1], hspace=0.35, wspace=0.4)
    ax = fig.add_subplot(gs[0, :])
    _gel_axes(ax, res, aspect="auto")
    ax.set_xlim(centers[0] - spacing, centers[-1] + spacing)
    ax.set_ylim(y1, y0 - 0.5 * gap)
    for i, c in enumerate(centers):
        ax.text(c, y0 - 0.45 * gap, str(i + 1), ha="center", va="bottom", fontsize=8)
    shown = bands[~bands.lane.isin(p.empty_lanes) & (bands.area >= res.noise)]
    for _, r in shown.iterrows():
        col = ("tab:orange" if "faint" in r.note
               else ("tab:red" if r.saturated_px else "tab:cyan"))
        c = centers[r.lane - 1]
        ax.plot([c - hw, c + hw], [r.y_px] * 2, color=col, lw=1.3)
        ax.text(c + hw + 1, r.y_px, str(r.band), color="black", fontsize=6.5,
                ha="left", va="center",
                bbox=dict(boxstyle="square,pad=0.1", fc="white", ec=col,
                          lw=0.6, alpha=0.85))
    ax.set_yticks(res.ladder_y)
    ax.set_yticklabels([f"{m:g}" for m in mw])
    ax.set_ylabel("Marker (kDa)")
    ax.set_xticks([])
    ax.set_title("Detected bands, numbered as in the table "
                 "(cyan: clear, orange: faint, red: saturated)", loc="left",
                 pad=16)

    bx = fig.add_subplot(gs[1, 0])
    yb = (int(res.ladder_y[-1] - 0.5 * gap) if len(res.ladder_y) > 1
          else res.rows_detect[0])
    xs = np.arange(centers[0] - int(spacing), centers[-1] + int(spacing))
    bx.plot(xs, res.display[yb - 3:yb + 4, xs].mean(axis=0), color="0.6", lw=1,
            label="signal")
    bx.plot(xs, res.background[yb - 3:yb + 4, xs].mean(axis=0), color="tab:blue",
            lw=1.5, label="estimated background")
    bx.set_xlabel("Position (px)")
    bx.set_ylabel("Intensity")
    bx.set_title("Background", loc="left")
    bx.legend(frameon=False)

    cx = fig.add_subplot(gs[1, 1])
    rr = np.linspace(0, 1, 100)
    cx.plot(rr, 10 ** np.polyval(res.coef, rr), color="0.6")
    cx.scatter(res.to_rf(res.ladder_y), mw, color="tab:blue", zorder=3,
               label="marker")
    cx.scatter(main.Rf, main.MW_kDa, facecolor="none", edgecolor="tab:orange",
               zorder=4, label="main band")
    cx.set_yscale("log")
    cx.set_yticks([10, 20, 50, 100, 200])
    cx.set_yticklabels(["10", "20", "50", "100", "200"])
    cx.set_xlabel("Rf")
    cx.set_ylabel("MW (kDa)")
    cx.set_title("Calibration", loc="left")
    cx.legend(frameon=False)

    dx = fig.add_subplot(gs[1, 2])
    dx.bar(main.lane.astype(str), main.area,
           color=["tab:red" if s else "tab:blue" for s in main.saturated_px])
    dx.set_xlabel("Lane")
    dx.set_ylabel("Area (a.u.)")
    dx.set_title("Main band", loc="left")
    for s in ("top", "right"):
        for a in (bx, cx, dx):
            a.spines[s].set_visible(False)
    for s_ in ax.spines.values():
        s_.set_visible(False)
    return fig
