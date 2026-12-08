"""
sections.gel - lanes, bands and relative band areas on an SDS-PAGE gel image.

Its own section of the Analytics group rather than a view of Batch & QC: it needs
no sequence, and its input is an image the user comes back to while checking
the numbers, which a view among nine calculators made awkward to reach. The
algorithm lives in `gel.py`, importable from a notebook, and the cached calls
in `compute.py`; this screen draws.
"""

from __future__ import annotations

from pathlib import Path

import streamlit as st

import gel
from compute import gel_analysis, gel_image_info, png_gel
from shell import FIT, SECTIONS, Settings, data_download, kept, usage_prompt

__version__ = "2026.12.08a"


# Where the uploaded image is kept between visits to this screen, as a
# (name, bytes) pair. Streamlit forgets a file uploader's file as soon as the
# screen that draws it is left, so a reader who looked at another screen came
# back to an empty one. Held the way the Sanger screen holds its chromatograms:
# in the server's memory, for as long as the browser tab's session lasts, and
# nowhere else.
KEPT_IMAGE = "gel_kept"


def _remember_upload() -> None:
    """Keep what the uploader now holds, or forget it if it was emptied.

    Runs only when the reader changes the upload, never when the screen is
    simply drawn again with an empty uploader after a visit elsewhere, which
    is what lets the kept image outlive that empty uploader.
    """
    upload = st.session_state.get("gel_in")
    if upload is not None:
        st.session_state[KEPT_IMAGE] = (upload.name, upload.getvalue())
    else:
        st.session_state.pop(KEPT_IMAGE, None)


def render(settings: Settings) -> None:
    """Draw the Gel quantification screen (key "gel").

    Reads none of the settings: a gel image carries no sequence. See
    `shell.Settings` for why the argument is taken anyway.
    """
    icon, label, *_ = SECTIONS["gel"]
    st.title(f"{icon} {label}")
    st.markdown(
        "Lanes, bands and their relative areas on an SDS-PAGE gel image, with "
        "each band's molecular weight read off the marker. Upload the image, "
        "give the number of wells, and check the two control figures before "
        "reading any number: a lane grid placed wrong gives wrong numbers "
        "without any other sign.")
    st.divider()
    _gel()
    st.divider()
    st.caption(
        "Image analysis on the file you supply, with tuning values checked on "
        "a single gel and listed in the provenance register. Nothing here "
        "turns an area into a quantity.")
    usage_prompt("Gel quantification")


def _gel_params(height: int, width: int, preset: str):
    """The parameter form. Returns `gel.GelParams`, or None while the number
    of lanes is missing, or a message when a typed list cannot be read.

    A form, so that moving a slider does not rerun the analysis: a change of
    lane spacing reruns the rolling ball, which takes seconds.
    """
    with st.form("gel_params"):
        top = st.columns(3)
        with top[0]:
            n_lanes = st.number_input(
                "Number of wells, marker included", 2, 40, step=1,
                key=kept("gel_n_lanes", None), placeholder="required",
                help="Every well across the gel, empty ones included: the "
                     "lane grid is fitted with this exact number.")
        with top[1]:
            ladder_lane = st.number_input(
                "Marker lane", 1, 40, step=1, key=kept("gel_ladder_lane", 1),
                help="Counted from 1, the leftmost well.")
        with top[2]:
            empty_text = st.text_input(
                "Empty lanes", key=kept("gel_empty", ""),
                placeholder="e.g. 4, 5",
                help="Lanes loaded with nothing. The largest area detected in "
                     "them is the noise reference that marks a band faint. "
                     "Leave empty if none.")
        default_kda = ", ".join(f"{v:g}" for v in
                                gel.LADDERS.get(preset, {}).get("kda", ()))
        ladder_text = st.text_input(
            "Marker molecular weights (kDa), top of the gel to bottom",
            key=kept(f"gel_kda_{preset}", default_kda),
            help="Remove the bands that ran off the gel or sit outside the "
                 "analysed zone: the marker search looks for exactly this "
                 "many bands.")
        mid = st.columns(2)
        with mid[0]:
            sigma = st.slider(
                "Detection threshold (multiples of the profile noise)", 3, 60,
                key=kept("gel_sigma", gel.MIN_PROM_SIGMA),
                help="A peak is a band when its prominence exceeds this many "
                     "times the robust noise of its lane profile. 30 keeps "
                     "clear bands only.")
        with mid[1]:
            rel = st.slider(
                "Minimum area, fraction of the strongest band", 0.0, 0.5,
                step=0.01, key=kept("gel_rel", gel.MIN_REL_AREA),
                help="Applied after detection. 0 keeps everything.")

        with st.expander("Advanced: polarity, lane positions, zones, margins"):
            adv = st.columns(3)
            with adv[0]:
                polarity = st.radio(
                    "Bands are", ["auto", "dark", "light"],
                    key=kept("gel_polarity", "auto"), horizontal=True,
                    help="auto reads it from the image. dark: dark bands on a "
                         "light background, the usual Coomassie scan.")
            with adv[1]:
                lane_width = st.number_input(
                    "Integrated lane width (px), 0 for automatic", 0, 400,
                    step=1, key=kept("gel_lane_width", 0),
                    help="Automatic is 56 % of the spacing between lanes.")
            with adv[2]:
                centres_text = st.text_input(
                    "Lane centres (px), to force them", key=kept(
                        "gel_centres", "", follows=(height, width)),
                    placeholder="automatic",
                    help="One x position per lane, left to right. The "
                         "detected ones are listed under the lane figure: "
                         "paste them here and correct the wrong one.")
            marker_text = st.text_input(
                "Marker band positions (px), to force them",
                key=kept(f"gel_marker_y_{preset}", "", follows=(height, width)),
                placeholder="automatic",
                help="One y position per marker value, top to bottom. The "
                     "matched ones are listed under the zone figure: paste "
                     "them here and correct the wrong one.")
            detect = st.slider(
                "Vertical detection zone, as a fraction of the height",
                0.0, 1.0, step=0.01, key=kept("gel_detect", gel.DETECT_FRAC),
                help="Where lanes and marker bands are searched for when no "
                     "vertical range is set below.")
            margins = st.columns(2)
            with margins[0]:
                top_margin = st.number_input(
                    "Margin above the first marker band (band gaps)", 0.0,
                    5.0, step=0.1, key=kept("gel_top", gel.TOP_MARGIN))
            with margins[1]:
                bottom_margin = st.number_input(
                    "Margin below the last marker band (band gaps)", 0.0,
                    5.0, step=0.1, key=kept("gel_bottom", gel.BOTTOM_MARGIN),
                    help="Stay above the dye front.")
            zones = st.columns(2)
            with zones[0]:
                use_x = st.checkbox("Restrict the horizontal search range",
                                    key=kept("gel_use_x", False))
                x_range = st.slider(
                    "Horizontal range (px)", 0, width,
                    key=kept("gel_x", (0, width), follows=(height, width)))
            with zones[1]:
                use_y = st.checkbox(
                    "Set the vertical range by hand",
                    key=kept("gel_use_y", False),
                    help="Replaces both the detection zone and the analysed "
                         "zone, as in the notebook.")
                y_range = st.slider(
                    "Vertical range (px)", 0, height,
                    key=kept("gel_y", (0, height), follows=(height, width)))
        st.form_submit_button("Analyse", type="primary")

    if not n_lanes:
        return None
    try:
        ladder = gel.parse_numbers(ladder_text)
        empty = tuple(int(v) for v in gel.parse_numbers(empty_text))
        centres = gel.parse_numbers(centres_text)
        marker_y = gel.parse_numbers(marker_text)
    except gel.GelError as exc:
        return str(exc)
    return gel.GelParams(
        n_lanes=int(n_lanes), ladder_kda=ladder, ladder_lane=int(ladder_lane),
        empty_lanes=empty,
        lane_centers=tuple(int(round(v)) for v in centres) or None,
        ladder_positions=tuple(int(round(v)) for v in marker_y) or None,
        x_range=tuple(x_range) if use_x else None,
        y_range=tuple(y_range) if use_y else None,
        polarity=polarity, lane_width=float(lane_width) or None,
        detect_frac=tuple(detect), top_margin=float(top_margin),
        bottom_margin=float(bottom_margin), min_prom_sigma=float(sigma),
        min_rel_area=float(rel))


def _gel() -> None:
    st.info(
        "**What the numbers are.** An *area* is relative, in arbitrary "
        "units: comparable between bands of the same image, not a mass, "
        "because there is no standard curve. A *molecular weight* is derived "
        "from the marker calibration, not measured. Smiling is not corrected: "
        "lanes far from the marker on an unevenly run gel get shifted "
        "molecular weights.", icon="ℹ️")

    upload = st.file_uploader(
        "Gel image", type=["tif", "tiff", "png", "jpg", "jpeg"], key="gel_in",
        on_change=_remember_upload,
        help="Best: the raw 16-bit TIFF (Image Lab: Export for Analysis). An "
             "8-bit PNG or JPEG works, less precisely and with a higher risk "
             "of saturation. The file is held in your session while the tab "
             "is open, and not stored anywhere else.")
    if upload is not None:
        payload, name = upload.getvalue(), upload.name
    elif st.session_state.get(KEPT_IMAGE):
        # Back on the screen after a visit elsewhere: the uploader is empty
        # again, the image is not.
        name, payload = st.session_state[KEPT_IMAGE]
        held = st.columns([5, 2])
        with held[0]:
            st.info(f"**{name}, uploaded earlier in this session, is still "
                    "loaded.** Uploading another image replaces it.", icon="📎")
        with held[1]:
            if st.button("Forget this image", key="gel_kept_forget", **FIT):
                st.session_state.pop(KEPT_IMAGE, None)
                st.rerun()
    else:
        payload = name = None

    preset = st.selectbox(
        "Marker", [*gel.LADDERS, gel.CUSTOM_LADDER],
        key=kept("gel_preset"),
        help="The values of the two listed markers were checked against the "
             "manufacturer's page; the provenance register cites it.")
    ladder = gel.LADDERS.get(preset)
    if ladder and ladder.get("note"):
        st.caption(f"⚠️ {ladder['note']}")
    if payload is None:
        st.info("No image yet. The analysis starts once an image is loaded "
                "and the number of wells is given.")
        return

    try:
        height, width, bits = gel_image_info(payload, name)
    except Exception as exc:  # unreadable file: say so, do not crash
        st.error(f"Could not read {name} as an image: {exc}")
        return
    st.caption(f"{name}: {width} x {height} px, {bits} bits.")
    if bits == 8:
        st.warning("8-bit image: fewer grey levels and a higher risk of "
                   "saturation. Prefer the raw 16-bit TIFF for quantification.")

    params = _gel_params(height, width, preset)
    if params is None:
        st.info("Give the number of wells, marker included, then **Analyse**.")
        return
    if isinstance(params, str):
        st.error(params)
        return
    try:
        with st.spinner("Analysing. Fitting the background takes several "
                        "seconds the first time for a given lane spacing."):
            res = gel_analysis(payload, name, params)
    except gel.GelError as exc:
        st.error(str(exc))
        return

    st.markdown(
        f"Bands read as **{'dark' if res.dark else 'light'}**, lane spacing "
        f"**{res.spacing:.1f} px**, integrated width **{2 * res.hw + 1} px**, "
        f"rolling-ball radius **{res.radius} px**.")
    st.markdown("**Lanes.** Each rectangle should sit on a lane. A dashed one "
                "had no clear band and was placed by interpolation.")
    st.image(png_gel(payload, name, params, "lanes"), **FIT)
    st.caption("Lane centres (px): " + ", ".join(str(c) for c in res.centers)
               + ". Paste them into the advanced settings to force them.")
    if res.error:
        st.error(res.error)
        return

    st.markdown("**Analysed zone.** Bands outside the blue rectangles are not "
                "looked for. The orange marks are the peaks taken as the "
                "marker bands.")
    st.image(png_gel(payload, name, params, "zone"), **FIT)
    st.caption("Marker band positions (px), top to bottom: "
               + ", ".join(str(y) for y in res.ladder_y)
               + ". Paste them into the advanced settings to force them.")
    if res.ladder_match == "doubtful":
        st.warning(
            "**The marker match is doubtful**: "
            + "; ".join(res.ladder_reasons)
            + ". Check the orange marks. Remove from the marker list the "
              "bands that are not in the zone, move the detection zone, or "
              "type the positions in the advanced settings.")
    else:
        st.caption(
            "The marker match passed both checks, which a spot as strong as "
            "a band can also pass: the orange marks are the check that "
            "counts.")

    st.markdown("**Calibration**: log10(MW) against Rf, polynomial of order "
                f"{len(res.coef) - 1}, fitted on the marker lane.")
    st.dataframe(res.calibration, hide_index=True, **FIT)
    stem = Path(name).stem
    data_download("Calibration", res.calibration, f"{stem}_calibration.csv",
                  key="gel_calib_csv")

    bands = res.bands
    if res.saturated_lanes:
        st.warning("Saturated pixels in lane(s) "
                   + ", ".join(str(v) for v in res.saturated_lanes)
                   + ": those areas are underestimated. Image again with a "
                     "shorter exposure if they matter.")
    if params.empty_lanes:
        noise_text = (
            f"Noise reference, measured on the profiles of the empty lanes: "
            f"**{res.noise:.0f}**; a band under {gel.FAINT_FACTOR:g} times "
            f"this is called faint. The largest band *detected* in those "
            f"lanes, the reference the original notebook used, is "
            f"{res.noise_detected:.0f}"
            + (" (nothing detected at this threshold)"
               if not res.noise_detected else "")
            + ". ")
    else:
        noise_text = ("No empty lane declared, so there is no noise "
                      "reference and no band is called faint. ")
    st.markdown(
        "**Bands**, numbered as on the figure below. " + noise_text
        + "MW_kDa is derived from the calibration; area is in arbitrary "
          "units; pct_lane is the share of the lane's detected bands.")
    st.dataframe(bands, hide_index=True, **FIT)
    data_download("Bands", bands, f"{stem}_bands.csv", key="gel_bands_csv")
    if len(res.main):
        st.markdown("**Main band of each lane** (empty lanes left out)")
        st.dataframe(res.main[["band", "lane", "MW_kDa", "area", "pct_lane",
                               "note"]], hide_index=True, **FIT)

    st.markdown("**Summary figure**")
    summary = png_gel(payload, name, params, "summary", 300)
    st.image(summary, **FIT)
    st.caption("Only bands outside the empty lanes and at or above the noise "
               "reference are drawn; the table lists every detection.")
    st.download_button("Summary figure (PNG, 300 dpi)", summary,
                       file_name=f"{stem}_analysis.png", mime="image/png",
                       key="gel_png")
