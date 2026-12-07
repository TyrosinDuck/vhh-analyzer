"""Gel quantification (gel.py), on synthetic gels whose truth is known.

The module was validated on a real gel that is not in the repository (it is
unpublished laboratory data). `test_the_validation_gel_*` reproduces those
numbers when the image is available locally: put its path in the environment
variable GEL_VALIDATION_TIFF (and GEL_VALIDATION_PNG for the 8-bit export),
otherwise they are skipped. Everything else runs on gels drawn here, where
lane positions, band positions and band amounts are set by the test, so a
regression shows as a number that moved away from a known answer rather than
from a previous output.
"""

from __future__ import annotations

import io
import os

import numpy as np
import pandas as pd
import pytest
from PIL import Image

import gel

PIERCE = gel.LADDERS["Pierce Unstained Protein MW Marker (Thermo 26610)"]["kda"]

# The synthetic gel: 15 lanes 45 px apart, marker in lane 1, lanes 4 and 5
# empty, light bands on a sloping background, 16 bits.
H, W = 500, 760
N_LANES = 15
X0, SPACING = 60, 45
LADDER_Y = (180, 210, 238, 262, 298, 328, 348)
SAMPLE_Y = 255


def _band(img, x, y, amplitude, half_width=14, sigma=3.0):
    yy = np.arange(img.shape[0])[:, None]
    xx = np.arange(img.shape[1])[None, :]
    profile_x = 1 / (1 + np.exp((np.abs(xx - x) - half_width) / 1.5))
    img += amplitude * np.exp(-0.5 * ((yy - y) / sigma) ** 2) * profile_x


def synthetic_gel(dark=False, saturate_lane=None, amplitudes=None, seed=0):
    """A gel image and its truth. ``amplitudes`` maps lane -> amplitude of the
    sample band; lane 2 also carries a second band at half its amplitude."""
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:H, 0:W]
    img = 6000 + 4 * xx + 2 * yy + rng.normal(0, 20, (H, W))
    centers = [X0 + SPACING * i for i in range(N_LANES)]
    for y in LADDER_Y:
        _band(img, centers[0], y, 9000)
    amplitudes = amplitudes or {lane: 8000 for lane in range(2, N_LANES + 1)
                                if lane not in (4, 5)}
    for lane, amp in amplitudes.items():
        _band(img, centers[lane - 1], SAMPLE_Y, amp)
    _band(img, centers[1], 320, amplitudes[2] / 2)
    if saturate_lane:
        _band(img, centers[saturate_lane - 1], SAMPLE_Y, 60000)
    img = np.clip(img, 0, 65535)
    if dark:
        img = 65535 - img
    return img.astype(np.uint16), centers


def _tiff_bytes(img) -> bytes:
    import tifffile
    buf = io.BytesIO()
    tifffile.imwrite(buf, img)
    return buf.getvalue()


def _params(**kw):
    base = dict(n_lanes=N_LANES, ladder_kda=PIERCE, ladder_lane=1,
                empty_lanes=(4, 5))
    base.update(kw)
    return gel.GelParams(**base)


@pytest.fixture(scope="module")
def light_result():
    img, centers = synthetic_gel()
    arr, bits = gel.load_image(_tiff_bytes(img), "synthetic.tif")
    return gel.analyze(arr, bits, _params()), centers


# --------------------------------------------------------------------------
# The markers
# --------------------------------------------------------------------------

def test_the_marker_presets_are_the_vendor_lists():
    """Checked against the Thermo product pages on 2026-12-07; a change here
    has to come with a new check, not a tidy-up."""
    assert PIERCE == (116.0, 66.2, 45.0, 35.0, 25.0, 18.4, 14.4)
    assert gel.LADDERS["PageRuler Plus Prestained Protein Ladder (Thermo 26619)"]["kda"] == \
        (250.0, 130.0, 100.0, 70.0, 55.0, 35.0, 25.0, 15.0, 10.0)


@pytest.mark.parametrize("name", list(gel.LADDERS))
def test_every_marker_runs_top_to_bottom_and_cites_its_source(name):
    ladder = gel.LADDERS[name]
    assert list(ladder["kda"]) == sorted(ladder["kda"], reverse=True)
    assert ladder["source"].startswith("Thermo") and "https://" in ladder["source"]


def test_the_prestained_marker_says_its_weights_are_apparent():
    for ladder in gel.LADDERS.values():
        if ladder["prestained"]:
            assert "pparent" in ladder["note"]


# --------------------------------------------------------------------------
# Reading the image
# --------------------------------------------------------------------------

def test_a_16_bit_tiff_keeps_its_16_bits():
    img, _ = synthetic_gel()
    arr, bits = gel.load_image(_tiff_bytes(img), "x.TIF")
    assert bits == 16 and arr.shape == (H, W)
    assert np.array_equal(arr, img.astype(float))


def test_an_rgb_png_is_8_bits_and_averaged_to_grey():
    rgb = np.zeros((10, 12, 3), np.uint8)
    rgb[..., 0], rgb[..., 1], rgb[..., 2] = 30, 60, 90
    buf = io.BytesIO()
    Image.fromarray(rgb).save(buf, format="PNG")
    arr, bits = gel.load_image(buf.getvalue(), "x.png")
    assert bits == 8 and arr.shape == (10, 12)
    assert np.allclose(arr, 60.0)


def test_a_path_and_the_same_bytes_read_alike(tmp_path):
    img, _ = synthetic_gel()
    path = tmp_path / "g.tif"
    path.write_bytes(_tiff_bytes(img))
    a, _ = gel.load_image(path)
    b, _ = gel.load_image(path.read_bytes(), "g.tif")
    assert np.array_equal(a, b)


# --------------------------------------------------------------------------
# The analysis, against the truth
# --------------------------------------------------------------------------

def test_polarity_is_read_from_the_image():
    light, _ = synthetic_gel()
    dark, _ = synthetic_gel(dark=True)
    assert gel.bands_are_dark(light.astype(float)) is False
    assert gel.bands_are_dark(dark.astype(float)) is True
    assert gel.bands_are_dark(light.astype(float), "dark") is True


def test_the_lanes_land_on_the_lanes(light_result):
    res, centers = light_result
    assert res.error is None
    assert np.max(np.abs(res.centers - np.asarray(centers))) <= 2
    assert abs(res.spacing - SPACING) < 1.5
    # Lanes 4 and 5 hold nothing and were interpolated
    assert not res.found[3] and not res.found[4]


def test_the_marker_bands_are_found_where_they_were_drawn(light_result):
    res, _ = light_result
    assert np.max(np.abs(res.ladder_y - np.asarray(LADDER_Y))) <= 1
    calib = res.calibration
    assert list(calib.columns) == gel.CALIBRATION_COLUMNS
    assert len(calib) == len(PIERCE)


def test_a_sample_band_gets_the_weight_the_calibration_gives_its_position(light_result):
    res, _ = light_result
    lane6 = res.bands[res.bands.lane == 6]
    assert len(lane6) == 1
    row = lane6.iloc[0]
    assert abs(row.y_px - SAMPLE_Y) <= 1
    assert row.MW_kDa == pytest.approx(float(res.mw_of(row.y_px)), abs=0.06)
    # between the 45 and 35 kDa marker bands (y 238 and 262), which bracket it
    assert 35 < row.MW_kDa < 45


def test_half_the_protein_gives_half_the_area(light_result):
    """Lane 2 carries a second band drawn at half the amplitude of the first,
    same shape: the ratio of areas is the one quantity this module claims."""
    res, _ = light_result
    lane2 = res.bands[res.bands.lane == 2].sort_values("y_px")
    assert len(lane2) == 2
    ratio = lane2.area.iloc[1] / lane2.area.iloc[0]
    assert ratio == pytest.approx(0.5, rel=0.1)
    assert lane2.pct_lane.sum() == pytest.approx(100, abs=0.2)


def test_equal_loads_give_equal_areas_across_the_gel(light_result):
    """Same band drawn in every sample lane, on a sloping background: the
    rolling ball has to remove the slope for these to agree."""
    res, _ = light_result
    main = res.main.set_index("lane").area
    assert main.drop(2).std() / main.drop(2).mean() < 0.05


def test_the_bands_are_numbered_in_table_order(light_result):
    res, _ = light_result
    bands = res.bands
    assert list(bands.columns) == gel.BAND_COLUMNS
    assert list(bands.band) == list(range(1, len(bands) + 1))
    assert bands.equals(bands.sort_values(["lane", "y_px"]).reset_index(drop=True)
                        .assign(band=bands.band.values)) or \
        list(bands.lane) == sorted(bands.lane)


def test_the_marker_lane_is_not_quantified(light_result):
    res, _ = light_result
    assert 1 not in set(res.bands.lane)


def test_a_band_below_the_marker_is_flagged_extrapolated():
    img, centers = synthetic_gel()
    img = img.astype(float)
    _band(img, centers[6], 395, 8000)
    res = gel.analyze(img, 16, _params(bottom_margin=3.0))
    low = res.bands[(res.bands.lane == 7) & (res.bands.y_px > 380)]
    assert len(low) == 1
    assert "extrapolated" in low.iloc[0].note


def test_saturated_pixels_are_counted_and_named():
    img, _ = synthetic_gel(saturate_lane=9)
    res = gel.analyze(img.astype(float), 16, _params())
    assert res.saturated_lanes == [9]
    row = res.main.set_index("lane").loc[9]
    assert row.saturated_px > 0 and "saturated" in row.note


def test_a_band_in_an_empty_lane_sets_the_noise_and_marks_faint_bands():
    img, centers = synthetic_gel(amplitudes={lane: 8000 for lane in
                                             (2, 3, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15)})
    img = img.astype(float)
    _band(img, centers[3], 300, 1500)     # a smear in "empty" lane 4
    _band(img, centers[9], 300, 1000)     # a weaker band in lane 10
    res = gel.analyze(img, 16, _params(min_prom_sigma=5))
    assert res.noise > 0
    empty = res.bands[res.bands.lane == 4]
    assert (empty.note.str.contains("empty lane")).all()
    weak = res.bands[(res.bands.lane == 10) & (abs(res.bands.y_px - 300) <= 2)]
    assert len(weak) == 1 and "faint" in weak.iloc[0].note


def test_no_empty_lane_means_no_noise_reference(light_result):
    img, _ = synthetic_gel()
    res = gel.analyze(img.astype(float), 16, _params(empty_lanes=()))
    assert res.noise == 0
    assert not res.bands.note.str.contains("faint").any()


def test_the_area_filter_drops_small_bands_and_renumbers():
    img, _ = synthetic_gel()
    res = gel.analyze(img.astype(float), 16, _params(min_rel_area=0.6))
    assert (res.bands.area >= 0.6 * res.bands.area.max()).all()
    assert list(res.bands.band) == list(range(1, len(res.bands) + 1))


def test_forced_lane_centres_are_used_as_given():
    img, centers = synthetic_gel()
    forced = tuple(c + 1 for c in centers)
    res = gel.analyze(img.astype(float), 16, _params(lane_centers=forced))
    assert tuple(res.centers) == forced and res.found.all()


def test_a_marker_with_the_wrong_band_count_stops_after_the_lanes():
    """More marker values than peaks in the zone: the lanes are returned, so
    the screen can show them, with an error saying what to change.

    Only fewer *peaks* than values stops it. A zone that misses marker bands
    but holds enough noise peaks is matched to them, as in the notebook; the
    calibration table's error column is where that shows.
    """
    img, _ = synthetic_gel()
    res = gel.analyze(img.astype(float), 16, _params(y_range=(172, 188)))
    assert res.error and "marker" in res.error
    assert res.bands is None and len(res.centers) == N_LANES


def test_a_dark_gel_gives_the_same_bands_as_its_light_twin():
    light, _ = synthetic_gel()
    dark, _ = synthetic_gel(dark=True)
    a = gel.analyze(light.astype(float), 16, _params())
    b = gel.analyze(dark.astype(float), 16, _params())
    assert b.dark and not a.dark
    assert a.bands[["lane", "y_px"]].equals(b.bands[["lane", "y_px"]])


def test_the_signal_function_is_the_one_called():
    """The app passes a cached wrapper; the analysis must go through it."""
    img, _ = synthetic_gel()
    calls = []

    def spy(arr, dark, radius):
        calls.append(radius)
        return gel.signal_image(arr, dark, radius)

    res = gel.analyze(img.astype(float), 16, _params(), signal=spy)
    assert calls == [res.radius]
    assert res.radius == max(gel.ROLLING_BALL_MIN_RADIUS,
                             round(gel.ROLLING_BALL_FACTOR * res.spacing))


# --------------------------------------------------------------------------
# Parameters
# --------------------------------------------------------------------------

@pytest.mark.parametrize("kw, words", [
    (dict(n_lanes=1), "two lanes"),
    (dict(ladder_lane=20), "marker lane"),
    (dict(ladder_kda=(14.4, 116.0)), "largest first"),
    (dict(ladder_kda=(50.0,)), "at least two"),
    (dict(empty_lanes=(1,)), "cannot also be an empty"),
    (dict(lane_centers=(10, 20)), "lane centres given"),
    (dict(ladder_positions=(10, 20)), "marker positions given"),
    (dict(ladder_positions=(70, 60, 50, 40, 30, 20, 10)), "top of the gel down"),
    (dict(polarity="sideways"), "Polarity"),
])
def test_unusable_parameters_are_refused_by_name(kw, words):
    with pytest.raises(gel.GelError, match=words):
        gel.analyze(np.zeros((50, 50)), 8, _params(**kw))


def test_typed_numbers_are_read_or_refused():
    assert gel.parse_numbers("116, 66.2;45  35") == (116.0, 66.2, 45.0, 35.0)
    assert gel.parse_numbers("") == ()
    with pytest.raises(gel.GelError, match="'kDa'"):
        gel.parse_numbers("116 kDa")


def test_the_defaults_are_the_notebooks():
    """The notebook's parameter cell, which the validation used."""
    p = _params()
    assert (p.detect_frac, p.top_margin, p.bottom_margin, p.min_prom_sigma,
            p.min_rel_area, p.polarity) == ((0.33, 0.73), 0.8, 0.7, 20, 0.0, "auto")


# --------------------------------------------------------------------------
# Figures and the cached layer
# --------------------------------------------------------------------------

def test_the_three_figures_draw(light_result):
    import matplotlib.pyplot as plt
    res, _ = light_result
    for draw in (gel.figure_lanes, gel.figure_zone, gel.figure_summary):
        fig = draw(res)
        assert fig.axes
        plt.close(fig)


def test_the_summary_figure_writes_each_drawn_band_number(light_result):
    import matplotlib.pyplot as plt
    res, _ = light_result
    fig = gel.figure_summary(res)
    labels = {t.get_text() for t in fig.axes[0].texts}
    shown = res.bands[~res.bands.lane.isin(res.params.empty_lanes)
                      & (res.bands.area >= res.noise)]
    assert {str(b) for b in shown.band} <= labels
    plt.close(fig)


def test_the_cached_analysis_is_the_plain_one():
    import compute
    img, _ = synthetic_gel()
    raw = _tiff_bytes(img)
    plain = gel.analyze(*gel.load_image(raw, "s.tif"), _params())
    cached = compute.gel_analysis(raw, "s.tif", _params())
    pd.testing.assert_frame_equal(plain.bands, cached.bands)
    assert compute.gel_image_info(raw, "s.tif") == (H, W, 16)
    assert compute.png_gel(raw, "s.tif", _params(), "summary")[:4] == b"\x89PNG"


# --------------------------------------------------------------------------
# The validation gel, when it is available locally
# --------------------------------------------------------------------------

def _validation(var):
    path = os.environ.get(var)
    if not path or not os.path.exists(path):
        pytest.skip(f"{var} not set: the validation gel is not in the repository")
    arr, bits = gel.load_image(path)
    return gel.analyze(arr, bits, _params())


# --------------------------------------------------------------------------
# Where gel.py departs from the notebook
# --------------------------------------------------------------------------

def test_a_correct_marker_passes_the_check(light_result):
    res, _ = light_result
    assert res.ladder_match == "ok" and res.ladder_reasons == []
    assert res.ladder_error <= gel.MARKER_MAX_ERROR_PCT


def test_the_fit_error_is_the_one_the_calibration_table_shows(light_result):
    """Computed on pixels rather than Rf, which an affine change leaves alone.
    The table rounds the fitted weight to 0.1 kDa first, hence the slack."""
    res, _ = light_result
    error = gel.ladder_fit_error(res.ladder_y, PIERCE)
    assert error == pytest.approx(res.calibration.error_pct.abs().max(), abs=0.5)


def test_a_marker_band_outside_the_zone_is_called_doubtful():
    """The 14.4 kDa band sits below the detection zone and a noise peak takes
    its place. The fit does not notice (it stays under the error threshold,
    which is why the error alone is a weak test); the noise peak's prominence
    does."""
    img, _ = synthetic_gel()
    res = gel.analyze(img.astype(float), 16, _params(detect_frac=(0.33, 0.68)))
    assert res.ladder_match == "doubtful"
    assert any("prominent" in reason for reason in res.ladder_reasons)


def _spot_gel(faint=3000):
    """A weaker 18.4 kDa band and a strong spot between the 35 and 25 kDa
    bands: the notebook takes the spot and drops the weaker band."""
    img, centers = synthetic_gel()
    img = img.astype(float)
    _band(img, centers[0], LADDER_Y[5], faint - 9000)
    _band(img, centers[0], 280, 6000, sigma=2.0)   # the spot
    return img


def test_a_spot_standing_in_for_a_band_is_called_doubtful_here():
    """Caught by the fit error on this geometry, not by construction: a spot
    placed where the shifted series still fits would pass, and the manual
    says so. The orange marks on the zone figure are the check that counts."""
    res = gel.analyze(_spot_gel(), 16, _params())
    assert 280 in set(res.ladder_y) and LADDER_Y[5] not in set(res.ladder_y)
    assert res.ladder_match == "doubtful"
    assert any("calibration misses" in reason for reason in res.ladder_reasons)


def test_typed_marker_positions_fix_the_spot():
    res = gel.analyze(_spot_gel(), 16, _params(ladder_positions=LADDER_Y))
    assert tuple(res.ladder_y) == LADDER_Y
    assert res.ladder_match == "ok"


def test_a_real_but_very_faint_marker_band_is_flagged_and_named_as_possible():
    res = gel.analyze(_spot_gel(faint=1500), 16, _params(ladder_positions=LADDER_Y))
    assert res.ladder_match == "doubtful"
    assert any("very faint" in reason for reason in res.ladder_reasons)


def test_the_noise_reference_does_not_depend_on_the_threshold():
    """The notebook's reference vanished at the default threshold on these
    noise-only empty lanes; this one does not, and is never below it."""
    img, _ = synthetic_gel()
    low = gel.analyze(img.astype(float), 16, _params(min_prom_sigma=3))
    high = gel.analyze(img.astype(float), 16, _params(min_prom_sigma=20))
    assert low.noise == high.noise > 0
    # never below the notebook's, up to the rounding of the band table
    assert low.noise >= low.noise_detected - 0.5 and low.noise_detected > 0
    assert high.noise_detected == 0


def test_the_noise_reference_is_the_largest_bump_in_the_empty_lanes():
    img, _ = synthetic_gel()
    res = gel.analyze(img.astype(float), 16, _params())
    S = gel.signal_image(img.astype(float), False, res.radius)[2]
    manual = max(b["area"] for lane in (4, 5) for b in gel.quantify_lane(
        gel.lane_profile(S, res.centers[lane - 1], res.hw), res.y_range,
        res.half_window, 0, res.hw))
    assert res.noise == pytest.approx(manual)


def test_the_validation_gel_tiff():
    res = _validation("GEL_VALIDATION_TIFF")
    assert res.bits == 16
    assert res.centers.tolist() == [346, 392, 437, 482, 536, 590, 645, 693,
                                    743, 793, 843, 893, 941, 993, 1035]
    assert res.calibration.error_pct.between(-6.5, 6.5).all()
    real = res.bands[~res.bands.lane.isin((4, 5))]
    assert len(real) == 23
    main = res.main.set_index("lane").MW_kDa.loc[6:15]
    assert main.min() == 28.3 and main.max() == 31.0
    # The two departures from the notebook: the marker passes its check, and the
    # noise measured on the empty lanes (3916) is above the notebook's (3340),
    # which calls nine bands faint where the notebook called six.
    assert res.ladder_match == "ok"
    assert round(res.noise_detected) == 3340 and round(res.noise) == 3916
    assert res.bands.note.str.contains("faint").sum() == 9


def test_the_validation_gel_png():
    res = _validation("GEL_VALIDATION_PNG")
    assert res.bits == 8
    assert len(res.calibration) == 7
    assert len(res.bands[~res.bands.lane.isin((4, 5))]) == 18
    assert res.saturated_lanes == [8, 9, 12]
    # The notebook detected nothing in the empty lanes here, so its noise
    # reference was zero and no band was faint; measured on the profiles it
    # is 501, and three bands are.
    assert res.ladder_match == "ok"
    assert res.noise_detected == 0 and round(res.noise) == 501
    assert res.bands.note.str.contains("faint").sum() == 3
