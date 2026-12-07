"""curves.py: reading instrument exports, UV absorbance and CD spectra.

The files here are synthetic, built with the exact layout of the exports the
module was written against (a Specord spectrum, a Jasco J-1500 CD spectrum
and thermal ramp), with numbers whose answer is known. The real exports are not in the repository; the last
test reads them when their folder is given through
``CURVES_VALIDATION_DIR``, and checks what was read off them by hand.
"""

from __future__ import annotations

import math
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import curves as cv


# --------------------------------------------------------------------------- #
# Synthetic exports
# --------------------------------------------------------------------------- #

def specord_bytes(decimal_comma: bool = True) -> bytes:
    """A Specord-style export: ``nm;A`` then one line per nanometre."""
    lines = ["nm;A" if decimal_comma else "nm,A"]
    for nm in range(250, 321):
        a = 0.2 * math.exp(-((nm - 278) / 12) ** 2) + 0.1 * math.exp(
            -((nm - 260) / 15) ** 2) + 0.01
        if decimal_comma:
            lines.append(f"{nm},000000;{a:.6f}".replace(".", ","))
        else:
            lines.append(f"{nm}.000000,{a:.6f}")
    return ("\r\n".join(lines) + "\r\n").encode("utf-8")


def jasco_bytes() -> bytes:
    """A Jasco Spectra Manager CSV, with its header and extended block."""
    head = ["TITLE,Sample", "DATA TYPE,", "ORIGIN,JASCO", "OWNER,",
            "DATE,25/04/28", "TIME,08:49:47", "XUNITS,NANOMETERS",
            "YUNITS,CD [mdeg]", "Y2UNITS,HT [V]", "FIRSTX,  260.0000",
            "LASTX,  250.0000", "NPOINTS,      11", "XYDATA"]
    data = [f"{nm:.4f},{-0.1 * (260 - nm):.6f},{200 + nm / 10:.3f}"
            for nm in range(260, 249, -1)]
    tail = ["", "##### Extended Information", "[Comments]",
            "Sample name,Sample", "", "[Measurement Information]",
            "Instrument name,Jasco J-1500", "Concentration,0.2 mol/L",
            "Monitor wavelength,203 nm", ""]
    return "\r\n".join(head + data + tail).encode("utf-8")


def jasco_cd_bytes() -> bytes:
    """A Jasco CD export whose spectrum has extrema, see `_beta_like`."""
    wl, y = _beta_like()
    head = ["TITLE,Sample", "ORIGIN,JASCO", "XUNITS,NANOMETERS",
            "YUNITS,CD [mdeg]", "Y2UNITS,HT [V]", "XYDATA"]
    data = [f"{w:.4f},{v:.6f},{300 + max(0, 200 - w) * 30:.3f}"
            for w, v in zip(wl, y)]
    return "\r\n".join(head + data + ["", "##### Extended Information"]
                       ).encode("utf-8")


def prep(payload: bytes, **options) -> cv.Prepared:
    return cv.prepare(payload, cv.ReadOptions(**options))


# --------------------------------------------------------------------------- #
# Reading
# --------------------------------------------------------------------------- #

def test_a_semicolon_file_with_decimal_commas_is_detected_as_such():
    p = prep(specord_bytes())
    assert (p.separator, p.decimal) == (";", ",")
    assert {"separator", "decimal", "encoding"} <= p.detected


@pytest.mark.parametrize("payload, separator", [
    (jasco_bytes(), ","), (b"nm\tA\n250\t0.1\n251\t0.2\n", "\t"),
    (specord_bytes(decimal_comma=False), ",")])
def test_the_separator_is_detected(payload, separator):
    p = prep(payload)
    assert p.separator == separator and p.decimal == "."


def test_options_given_are_used_and_not_called_detected():
    p = prep(specord_bytes(), separator=";", decimal=",", encoding="utf-8")
    assert not p.detected


def test_the_same_character_for_both_is_refused():
    with pytest.raises(cv.CurvesError, match="same character"):
        prep(specord_bytes(), separator=",", decimal=",")


def test_a_number_read_with_the_wrong_decimal_mark_is_not_silently_scaled():
    assert cv.to_number("0,25", ".") != 0.25
    assert math.isnan(cv.to_number("0,25", "."))
    assert cv.to_number("0,25", ",") == 0.25
    assert cv.to_number(" 1 234,5 ", ",") == 1234.5
    assert math.isnan(cv.to_number("", "."))


def test_mac_roman_is_offered_but_never_guessed():
    payload = "Temperature(°C)\n1;2\n3;4\n".encode("mac_roman")
    detected = prep(payload)
    assert detected.encoding != "mac_roman"
    chosen = prep(payload, encoding="mac_roman")
    assert "°" in chosen.lines[0]


@pytest.mark.parametrize("payload, kind", [
    (jasco_bytes(), "jasco"), (specord_bytes(), "table")])
def test_the_layout_is_recognised_from_the_content(payload, kind):
    assert cv.detect_format(prep(payload)) == kind


def test_a_plain_table_takes_its_header_from_the_line_above():
    data, told = cv.read_table(prep(specord_bytes()))
    assert list(data.columns) == ["nm", "A"]
    assert len(data) == 71 and data["nm"].iloc[0] == 250
    assert "line 1 as the column names" in told


def test_a_table_with_no_numbers_says_so():
    with pytest.raises(cv.CurvesError, match="separator"):
        cv.read_table(prep(b"a;b\nc;d\ne;f\n"))


def test_a_jasco_export_gives_its_columns_header_and_extended_block():
    jasco = cv.read_jasco(prep(jasco_bytes()))
    data = jasco["data"]
    assert list(data.columns) == ["NANOMETERS", "CD [mdeg]", "HT [V]"]
    assert len(data) == 11
    assert data["NANOMETERS"].iloc[0] == 260
    assert jasco["header"]["YUNITS"] == "CD [mdeg]"
    assert jasco["info"]["[Measurement Information] Monitor wavelength"] \
        == "203 nm"


def test_read_xy_dispatches_on_the_layout():
    data, told = cv.read_xy(prep(jasco_bytes()))
    assert "Jasco" in told and data.shape == (11, 3)


# --------------------------------------------------------------------------- #
# Absorbance
# --------------------------------------------------------------------------- #

def test_a_wavelength_is_read_interpolated_or_missing_and_says_which():
    wl, a = [250, 252, 254], [0.1, 0.3, 0.5]
    assert cv.absorbance_at(wl, a, 252) == (0.3, "read")
    value, how = cv.absorbance_at(wl, a, 253)
    assert how == "interpolated" and value == pytest.approx(0.4)
    assert cv.absorbance_at(wl, a, 280)[1] == "outside the spectrum"


def test_the_ratio_is_given_raw_and_with_the_scatter_removed():
    wl = [260, 280, 310]
    summary = cv.absorbance_summary(wl, [0.13, 0.25, 0.01])
    assert summary["A280/A260"] == pytest.approx(0.25 / 0.13)
    assert summary["A280/A260, scatter removed"] == pytest.approx(0.24 / 0.12)
    assert summary["against the convention"] == "at or above 1.8"
    low = cv.absorbance_summary(wl, [0.2, 0.25, 0.01])
    assert low["against the convention"] == "below 1.8"
    moved = cv.absorbance_summary(wl, [0.2, 0.25, 0.01], ratio_min=1.2)
    assert moved["against the convention"] == "at or above 1.2"


def test_the_scatter_wavelength_can_be_moved():
    summary = cv.absorbance_summary([260, 280, 320], [0.13, 0.25, 0.02],
                                    scatter_nm=320)
    assert summary["A320"] == 0.02
    assert summary["A320 from"] == "read"


def test_the_specord_example_reads_to_the_expected_ratio():
    data, _ = cv.read_table(prep(specord_bytes()))
    summary = cv.absorbance_summary(data["nm"], data["A"])
    a280 = 0.2 * math.exp(-(2 / 12) ** 2) + 0.1 * math.exp(-(20 / 15) ** 2) + 0.01
    a260 = 0.2 * math.exp(-(18 / 12) ** 2) + 0.1 + 0.01
    assert summary["A280"] == pytest.approx(a280, abs=1e-6)
    assert summary["A280/A260"] == pytest.approx(a280 / a260, rel=1e-5)


# --------------------------------------------------------------------------- #
# Several spectra, one colour each
# --------------------------------------------------------------------------- #

def test_each_spectrum_gets_its_own_colour_then_a_new_line_style():
    styles = [cv.spectrum_style(i) for i in range(25)]
    assert len({s["colour"] for s in styles[:10]}) == 10
    assert styles[10]["colour"] == styles[0]["colour"]
    assert (styles[0]["line"], styles[10]["line"], styles[20]["line"]) == (
        "solid", "dashed", "dotted")


def test_the_figure_draws_each_spectrum_in_its_colour():
    import matplotlib.colors as mc
    import matplotlib.pyplot as plt

    spectra = [(f"s{i}", [250, 260, 280], [0.1, 0.2 + i / 10, 0.3])
               for i in range(3)]
    fig = cv.figure_spectra(spectra)
    lines = [l for l in fig.axes[0].lines if l.get_label().startswith("s")]
    assert [l.get_label() for l in lines] == ["s0", "s1", "s2"]
    for i, line in enumerate(lines):
        assert mc.to_hex(line.get_color()) == cv.spectrum_style(i)["colour"]
    plt.close(fig)


# --------------------------------------------------------------------------- #
# CD spectra
# --------------------------------------------------------------------------- #

def _beta_like():
    """A spectrum with a maximum near 197, a minimum at 217, a shoulder
    below zero near 225 and a second minimum at 230, on 180-260 nm."""
    wl = np.arange(260, 179, -1.0)
    y = (10 * np.exp(-((wl - 197) / 6) ** 2)
         - 3 * np.exp(-((wl - 217) / 4) ** 2)
         - 3.5 * np.exp(-((wl - 231) / 2.5) ** 2)
         - 1.5 * np.exp(-((wl - 224) / 12) ** 2))
    return wl, y


def test_cd_extrema_are_found_and_set_beside_a_band_of_the_same_sign():
    wl, y = _beta_like()
    ext = cv.cd_extrema(wl, y).set_index("wavelength_nm")
    assert ext.loc[217, "kind"] == "minimum"
    assert ext.loc[217, "nearest band"] == "beta-sheet, negative at 218 nm"
    assert ext.loc[217, "distance_nm"] == 1
    assert ext.loc[197, "kind"] == "maximum"
    assert ext.loc[197, "nearest band"] == "beta-sheet, positive at 195 nm"


def test_a_maximum_below_zero_is_compared_with_no_band():
    wl, y = _beta_like()
    ext = cv.cd_extrema(wl, y)
    shoulders = ext[(ext.kind == "maximum") & (ext.signal < 0)]
    assert len(shoulders)
    assert all(b.startswith("none") for b in shoulders["nearest band"])
    assert shoulders.distance_nm.isna().all()


def test_the_edges_of_a_scan_are_never_extrema():
    wl = np.arange(200, 241, 1.0)
    ext = cv.cd_extrema(wl, -(wl - 200))
    assert ext.empty


def test_points_above_the_ht_limit_are_left_out():
    wl, y = _beta_like()
    deep = y - 15 * np.exp(-((wl - 186) / 2) ** 2)
    ht = np.where(wl < 190, 700.0, 300.0)
    with_all = cv.cd_extrema(wl, deep)
    limited = cv.cd_extrema(wl, deep, ht, 600)
    assert (with_all.wavelength_nm < 190).any()
    assert not (limited.wavelength_nm < 190).any()


def test_a_lower_prominence_lists_more():
    wl, y = _beta_like()
    rng = np.random.default_rng(0)
    noisy = y + rng.normal(0, 0.05, len(y))
    assert len(cv.cd_extrema(wl, noisy, prominence=0.002)) > len(
        cv.cd_extrema(wl, noisy))


def test_the_bands_are_the_ones_the_source_states():
    for structure, sign, nm in cv.CD_BANDS:
        assert f"{nm} nm" in cv.CD_BANDS_SOURCE or f"{nm} and" in \
            cv.CD_BANDS_SOURCE, (structure, nm)
    assert "doi:10.1038/nprot.2006.202" in cv.CD_BANDS_SOURCE


def test_the_cd_figure_draws_with_and_without_ht():
    import matplotlib.pyplot as plt

    wl, y = _beta_like()
    ext = {"a": cv.cd_extrema(wl, y)}
    with_ht = cv.figure_cd([("a", wl, y, np.full_like(wl, 300.0))], ext, 600)
    without = cv.figure_cd([("a", wl, y, None)], ext)
    assert len(with_ht.axes) == 2 and len(without.axes) == 1
    plt.close(with_ht)
    plt.close(without)


# --------------------------------------------------------------------------- #
# Thermal melts
# --------------------------------------------------------------------------- #

def _melt(tm=62.0, dh=400.0, noise=0.0, start=20.0, stop=95.0, seed=0):
    t = np.arange(start, stop, 0.5)
    y = cv._two_state(t, 10, -0.02, -15, 0.01, tm, dh)
    if noise:
        y = y + np.random.default_rng(seed).normal(0, noise, len(t))
    return t, y


def jasco_melt_bytes(tm=62.0) -> bytes:
    """A Jasco thermal ramp export, X in degrees, with its stage line."""
    t, y = _melt(tm=tm, noise=0.15)
    head = ["TITLE,", "ORIGIN,JASCO", "XUNITS,Temperature[C]",
            "YUNITS,CD [mdeg]", "Y2UNITS,HT [V]", "XYDATA"]
    data = [f"{a:.4f},{b:.6f},{317 + a / 10:.3f}" for a, b in zip(t, y)]
    tail = ["", "##### Extended Information", "[Measurement Information]",
            "Monitor wavelength,203 nm", "",
            "Stage-1,Target 97 C, Interval 0.5 C, Ramp rate 0.5 C/min"]
    return "\r\n".join(head + data + tail).encode("utf-8")


def test_the_gas_constant_is_the_product_of_the_two_exact_constants():
    assert cv.GAS_CONSTANT == pytest.approx(8.31446261815324, rel=1e-12)


def test_the_model_is_the_van_t_hoff_form_with_temperature_in_kelvin():
    """K = exp(-dH/R (1/T - 1/Tm)) is the same as exp(-dH (1 - T/Tm) / RT).
    The form without the division by T fits Tm alike and gives dH/Tm."""
    t = np.array([40.0, 62.0, 80.0])
    f = cv._fraction(t, 62.0, 400.0)
    T, Tm = t + 273.15, 62.0 + 273.15
    k = np.exp(-400e3 * (1 - T / Tm) / (cv.GAS_CONSTANT * T))
    assert f == pytest.approx(k / (1 + k))
    assert f[1] == pytest.approx(0.5)


def test_a_known_melt_is_recovered_with_its_intervals():
    t, y = _melt(noise=0.2)
    fit = cv.fit_melt(t, y)
    assert fit["ok"] and not fit["notes"]
    assert fit["tm_low"] < 62 < fit["tm_high"]
    assert fit["dh_low"] < 400 < fit["dh_high"]
    assert fit["tm_derivative"] == pytest.approx(62, abs=1)
    assert fit["edges"][0] < 62 < fit["edges"][1]


def test_the_normalised_points_run_from_zero_to_one():
    t, y = _melt()
    points = cv.fit_melt(t, y)["points"]
    assert points.fraction_unfolded.iloc[0] == pytest.approx(0, abs=1e-3)
    assert points.fraction_unfolded.iloc[-1] == pytest.approx(1, abs=1e-3)


def test_a_melt_cut_before_its_unfolded_baseline_says_so():
    t, y = _melt(noise=0.1)
    fit = cv.fit_melt(t, y, high=66)
    assert any("unfolded baseline is extrapolated" in n for n in fit["notes"])


def test_the_range_and_the_ht_limit_choose_the_points():
    t, y = _melt()
    ht = np.where(t > 90, 900.0, 300.0)
    assert cv.fit_melt(t, y, low=30, high=80)["n"] == len(t[(t >= 30) & (t <= 80)])
    assert cv.fit_melt(t, y, ht=ht, ht_max=600)["n"] == int((t <= 90).sum())


def test_too_few_points_are_refused_rather_than_fitted():
    t, y = _melt()
    fit = cv.fit_melt(t[:5], y[:5])
    assert not fit["ok"] and "too few" in fit["message"]


def test_the_derivative_window_is_made_odd_and_refused_when_too_wide():
    t, y = _melt()
    assert not math.isnan(cv.derivative_tm(t, y, 8)[0])
    tm, curve = cv.derivative_tm(t[:5], y[:5], 9)
    assert math.isnan(tm) and curve.empty


def test_the_melt_figure_draws_two_or_three_panels():
    import matplotlib.pyplot as plt

    t, y = _melt(noise=0.2)
    fits = {"a": cv.fit_melt(t, y)}
    with_ht = cv.figure_melt([("a", t, y, np.full_like(t, 300.0))], fits, 600)
    without = cv.figure_melt([("a", t, y, None)], fits)
    assert len(with_ht.axes) == 3 and len(without.axes) == 2
    plt.close(with_ht)
    plt.close(without)


# --------------------------------------------------------------------------- #
# Custom fitting
# --------------------------------------------------------------------------- #

KNOWN = {
    "linear": (np.linspace(0, 10, 12), (2, 1)),
    "quadratic": (np.linspace(-5, 5, 15), (0.5, -1, 3)),
    "exp_decay": (np.linspace(0, 10, 20), (5, 0.7, 1)),
    "exp_rise": (np.linspace(0, 10, 20), (4, 0.5, 1)),
    "exp_growth": (np.linspace(0, 5, 15), (0.1, 0.8)),
    "two_phase_decay": (np.linspace(0, 20, 40), (4, 2, 2, 0.2, 0.5)),
    "hyperbola": (np.array([1, 2, 5, 10, 20, 50, 100, 200.0]), (1.2, 25)),
    "hill": (np.array([1, 2, 5, 10, 20, 50, 100, 200.0]), (1, 20, 2)),
    "four_pl": (1000 / 2 ** np.arange(10), (5, 95, 40, 1.3)),
    "boltzmann": (np.linspace(20, 90, 30), (10, -5, 60, 3)),
    "logistic": (np.linspace(0, 24, 25), (1.5, 0.6, 10)),
    "gaussian": (np.linspace(0, 100, 50), (3, 40, 8, 0.5)),
    "power": (np.linspace(1, 10, 15), (2, 1.5)),
}


def test_every_model_has_a_known_case():
    assert set(KNOWN) == set(cv.FIT_MODELS)


@pytest.mark.parametrize("key", sorted(KNOWN))
def test_each_model_recovers_its_parameters(key):
    """1 per cent noise. Each estimate is within 5 per cent of the truth,
    or, when the data barely constrain it, its interval holds the truth
    (the bottom of the 4PL here, whose lower plateau the data only
    approach: 4.47 for 5, honestly wide). Not "the truth inside every
    interval": a 95 per cent interval misses it one time in twenty by
    construction, and with some forty parameters here one did (k1 of the
    two-phase decay, 2.055 for 2, interval 2.007 to 2.103)."""
    model = cv.FIT_MODELS[key]
    x, truth = KNOWN[key]
    y = model.function(x, *truth)
    y = y * (1 + np.random.default_rng(2).normal(0, 0.01, len(x)))
    fit = cv.fit_model(key, x, y)
    assert fit["ok"], fit["message"]
    for (_, row), value in zip(fit["parameters"].iterrows(), truth):
        close = row.estimate == pytest.approx(value, rel=0.05, abs=1e-3)
        assert close or row.low <= value <= row.high, \
            (key, row.parameter, value, row.estimate, row.low, row.high)
        assert row.low < row.estimate < row.high
    assert len(model.params) == len(model.units) == len(truth)
    assert set(model.x_like) <= set(model.params)


def test_a_model_for_positive_x_leaves_out_zero_and_says_how_many():
    x = np.array([0, 1, 2, 5, 10, 20, 50, 100.0])
    y = cv.FIT_MODELS["hill"].function(np.clip(x, 1e-9, None), 1, 20, 2)
    fit = cv.fit_model("hill", x, y)
    assert fit["dropped"] == 1 and fit["n"] == 7


def test_a_half_saturation_beyond_the_data_is_called_extrapolated():
    x = np.array([1, 2, 3, 4, 5, 6.0])
    y = 1.2 * x / (500 + x)
    fit = cv.fit_model("hyperbola", x, y * (1 + np.tile([0.01, -0.01], 3)))
    note = fit["parameters"].set_index("parameter").loc["K", "note"]
    assert "extrapolated" in note


def test_too_few_points_are_refused():
    fit = cv.fit_model("two_phase_decay", [1, 2, 3, 4], [4, 3, 2, 1])
    assert not fit["ok"] and "at least 6" in fit["message"]


def test_the_range_chooses_the_points():
    x, truth = KNOWN["linear"]
    fit = cv.fit_model("linear", x, 2 * x + 1, low=2, high=8)
    assert fit["n"] == int(((x >= 2) & (x <= 8)).sum())


def test_a_fit_result_can_be_cached():
    """Streamlit's cache pickles the result: no lambda may be in it."""
    import pickle

    x, truth = KNOWN["exp_decay"]
    pickle.dumps(cv.fit_model("exp_decay", x,
                              cv.FIT_MODELS["exp_decay"].function(x, *truth)))


def test_the_fit_figure_draws_points_curves_and_residuals():
    import matplotlib.pyplot as plt

    x, truth = KNOWN["hyperbola"]
    y = cv.FIT_MODELS["hyperbola"].function(x, *truth)
    fits = {("a", k): cv.fit_model(k, x, y) for k in ("hyperbola", "hill")}
    fig = cv.figure_fits([("a", x, y)], fits)
    assert len(fig.axes) == 2
    plt.close(fig)


# --------------------------------------------------------------------------- #
# The example files
# --------------------------------------------------------------------------- #

def _example(view):
    import demo

    return demo.curves_example_files(view)


def test_the_uv_examples_are_read_in_two_formats_one_clean_one_not():
    files = _example("uv")
    prepared = [prep(b) for _, b in files]
    assert {(p.separator, p.decimal) for p in prepared} == {(";", ","),
                                                            (",", ".")}
    ratios = [cv.absorbance_summary(*cv.read_xy(p)[0].T.values)["A280/A260"]
              for p in prepared]
    assert ratios[0] > cv.PURITY_RATIO_MIN > ratios[1]


def test_the_cd_examples_show_a_sheet_and_a_helix():
    (_, beta), (_, helix) = _example("cd")
    data = cv.read_jasco(prep(beta))["data"]
    bands = set(cv.cd_extrema(data.iloc[:, 0], data.iloc[:, 1])["nearest band"])
    assert "beta-sheet, negative at 218 nm" in bands
    data = cv.read_jasco(prep(helix))["data"]
    bands = set(cv.cd_extrema(data.iloc[:, 0], data.iloc[:, 1])["nearest band"])
    assert {"alpha-helix, negative at 222 nm",
            "alpha-helix, negative at 208 nm"} <= bands


def test_the_melt_examples_give_their_tm():
    for (_, payload), tm in zip(_example("melt"), (62, 70)):
        data = cv.read_jasco(prep(payload))["data"]
        fit = cv.fit_melt(data.iloc[:, 0], data.iloc[:, 1])
        assert fit["tm_low"] < tm < fit["tm_high"] and not fit["notes"]


def test_the_fit_example_gives_its_constant():
    (_, mm), = _example("fit")
    data, _ = cv.read_xy(prep(mm))
    fit = cv.fit_model("hyperbola", np.tile(data.iloc[:, 0], 2),
                       np.concatenate([data.iloc[:, 1], data.iloc[:, 2]]))
    k = fit["parameters"].set_index("parameter").loc["K"]
    assert k.low < 25 < k.high


def test_the_examples_say_they_are_simulated():
    import demo

    for view in ("cd", "melt"):
        for _, payload in _example(view):
            assert demo.CURVES_NOTE in payload.decode("utf-8")
    with pytest.raises(ValueError):
        demo.curves_example_files("nothing")


# --------------------------------------------------------------------------- #
# The manual, kept in step
# --------------------------------------------------------------------------- #

def _manual_section() -> str:
    manual = (Path(__file__).resolve().parent.parent / "MANUAL.md").read_text(
        encoding="utf-8")
    return manual.split("## 7d. Curves & spectra")[1].split("\n## 8.")[0]


def test_the_manual_quotes_the_defaults_the_code_uses():
    section = _manual_section()
    assert f"| Scatter wavelength | {cv.SCATTER_NM:g} nm |" in section
    assert f"| A280/A260 convention | {cv.PURITY_RATIO_MIN:g} |" in section
    assert f"{cv.EXTREMUM_PROMINENCE:.0%}".replace("%", " per cent") in section
    assert f"{cv.DERIVATIVE_WINDOW} points" in section
    low, high = (f"{e:.0%}".replace("%", " per cent") for e in cv.MELT_EDGES)
    assert low in section and high in section


def test_the_manual_lists_every_fit_model_as_the_code_defines_it():
    section = _manual_section()
    for model in cv.FIT_MODELS.values():
        assert f"| {model.name} | `{model.equation}` |" in section, model.key


def test_the_manual_lists_the_bands_the_code_uses():
    section = _manual_section()
    for structure, sign, nm in cv.CD_BANDS:
        assert f"| {structure} | {sign} | {nm} |" in section, (structure, nm)


# --------------------------------------------------------------------------- #
# The real exports, when given
# --------------------------------------------------------------------------- #

VALIDATION = os.environ.get("CURVES_VALIDATION_DIR")


@pytest.mark.skipif(not VALIDATION, reason="set CURVES_VALIDATION_DIR to the "
                    "folder holding the real exports")
def test_the_real_exports_read_as_they_were_read_by_hand():
    """Values read off the files by eye, December 2026."""
    folder = Path(VALIDATION)

    def find(fragment):
        return next(p for p in folder.iterdir() if fragment in p.name)

    specord = prep(find("NbLasB111-h1M1").read_bytes())
    assert (specord.separator, specord.decimal) == (";", ",")
    data, _ = cv.read_xy(specord)
    summary = cv.absorbance_summary(data.iloc[:, 0], data.iloc[:, 1])
    assert summary["A280"] == pytest.approx(0.244121)
    assert summary["A260"] == pytest.approx(0.131468)
    assert summary["A310"] == pytest.approx(0.013236)

    spectrum = cv.read_jasco(prep(find("9_CD_").read_bytes()))
    data = spectrum["data"]
    assert len(data) == 81
    assert data.iloc[:, 1].max() == pytest.approx(10.452)
    ext = cv.cd_extrema(data.iloc[:, 0], data.iloc[:, 1]).set_index(
        "wavelength_nm")
    assert list(ext.index) == [230, 225, 217, 201, 186]
    assert ext.loc[217, "nearest band"] == "beta-sheet, negative at 218 nm"
    assert ext.loc[225, "nearest band"].startswith("none")

    ramp = cv.read_jasco(prep(find("203nm").read_bytes()))
    assert len(ramp["data"]) == 145
    assert ramp["info"]["[Measurement Information] Monitor wavelength"] \
        == "203 nm"
    fit = cv.fit_melt(ramp["data"].iloc[:, 0], ramp["data"].iloc[:, 1])
    assert fit["ok"] and not fit["notes"]
    assert fit["tm"] == pytest.approx(67.27, abs=0.01)
    assert fit["tm_derivative"] == pytest.approx(67.36, abs=0.01)
