"""
Navigation tests, the grouping of the sections.

The home page, the sidebar and the flow diagram all group the sections into
Protein, DNA, Bench and Analytics, and all three tint a group with the same colour. None
of them stores that grouping: each derives it from `shell.SECTIONS`, where
every section names its own group, through `shell.sections_by_group()`. What
these tests guard is that derivation, because its failure mode is silent: a
section that belongs to no group is drawn in no group, which on the home page
and in the sidebar means it is not drawn at all.
"""

from __future__ import annotations

import re
import tomllib
from pathlib import Path

import pytest

import shell


def test_every_section_belongs_to_exactly_one_known_group():
    grouped = shell.sections_by_group()
    flat = [key for keys in grouped.values() for key in keys]
    assert sorted(flat) == sorted(shell.SECTIONS), \
        f"sections missing or duplicated in the grouping: {grouped}"
    assert len(flat) == len(set(flat))
    for key, entry in shell.SECTIONS.items():
        assert len(entry) == 4, f"{key}: expected (icon, label, desc, group)"
        assert entry[3] in shell.GROUPS, f"{key}: unknown group {entry[3]!r}"


def test_groups_come_in_the_declared_order_and_none_is_empty():
    grouped = shell.sections_by_group()
    assert list(grouped) == [g for g in shell.GROUPS if g in grouped]
    assert all(grouped.values())


def test_the_agreed_grouping():
    """The grouping itself, as decided: by what a section works on. Bench
    and Analytics were one group of six until 2026-12-08.

    Pinned because it is a design decision rather than something derivable,
    so a change to it should be deliberate and show up as a failing test.
    """
    assert shell.sections_by_group() == {
        "Protein": ["analysis", "structure", "library"],
        "DNA": ["sequencing", "genes", "cloning"],
        "Bench": ["buffers", "plates", "phage"],
        "Analytics": ["bench", "gel", "curves"],
    }


def test_the_home_page_has_no_group_left_without_a_partner():
    """The home page draws the groups two per row; an odd count leaves the
    last one alone at full width, which is what splitting Bench fixed."""
    assert len(shell.sections_by_group()) % 2 == 0


def test_a_misspelt_group_raises_instead_of_hiding_the_section(monkeypatch):
    sections = dict(shell.SECTIONS)
    icon, label, desc, _group = sections["bench"]
    sections["bench"] = (icon, label, desc, "Benchh")
    monkeypatch.setattr(shell, "SECTIONS", sections)
    with pytest.raises(KeyError, match="Benchh"):
        shell.sections_by_group()


def test_group_colours_are_hex_and_distinct():
    colours = [colour for colour, _tagline in shell.GROUPS.values()]
    assert all(re.fullmatch(r"#[0-9a-fA-F]{6}", c) for c in colours), colours
    assert len(set(c.lower() for c in colours)) == len(colours)


def test_the_group_header_writes_the_name_and_not_only_the_colour():
    for name, (colour, tagline) in shell.GROUPS.items():
        html = shell.group_header_html(name, "1rem")
        assert f">{name}<" in html
        assert tagline in html
        assert colour in html
        assert "font-size:1rem" in html


def test_the_flow_diagram_tints_every_section_by_its_group():
    home = pytest.importorskip("sections.home")
    svg = home.flow_diagram()
    assert "<!--" + "BOXES-->" not in svg and "<!--" + "LEGEND-->" not in svg
    for key, (_icon, _label, _desc, group) in shell.SECTIONS.items():
        x, y, *_ = home._BOXES[key]
        rect = re.search(rf'<rect x="{x}" y="{y}"[^>]*>', svg)
        assert rect, f"{key}: no box in the diagram"
        assert f'fill="{shell.GROUPS[group][0]}"' in rect.group(0), \
            f"{key}: box not tinted with the {group} colour"
    for name in shell.sections_by_group():
        assert f'font-weight="600">{name}</text>' in svg, \
            f"{name} missing from the diagram legend"


def test_every_section_has_a_box_in_the_flow_diagram():
    home = pytest.importorskip("sections.home")
    assert set(home._BOXES) == set(shell.SECTIONS)


def test_no_section_has_the_name_of_its_group():
    """A section called like its group read as a duplicate on the home page,
    the group title "Bench" right above a card titled "Bench", which is why
    that section became "Batch & QC"."""
    for key, (_icon, label, _desc, group) in shell.SECTIONS.items():
        assert label.casefold() != group.casefold(), \
            f"{key}: the section {label!r} has the name of its group"


def test_the_flow_diagram_titles_come_from_sections_and_are_escaped():
    import html

    home = pytest.importorskip("sections.home")
    svg = home.flow_diagram()
    for key, (icon, label, *_rest) in shell.SECTIONS.items():
        assert f">{html.escape(icon + ' ' + label)}</text>" in svg, \
            f"{key}: title missing from the diagram"
    # A bare "&" is not well-formed XML; inside an SVG it can break the
    # drawing. Every ampersand must start an entity.
    assert not re.search(r"&(?![a-zA-Z]+;|#\d+;)", svg)


@pytest.mark.parametrize("a, b, expected", [
    ("#000000", "#ffffff", 21.0),     # the maximum, by definition
    ("#ffffff", "#ffffff", 1.0),      # the minimum
    ("#777777", "#ffffff", 4.48),     # the classic just-fails-AA grey
])
def test_contrast_ratio_matches_known_values(a, b, expected):
    assert shell.contrast_ratio(a, b) == pytest.approx(expected, abs=0.01)
    assert shell.contrast_ratio(b, a) == pytest.approx(expected, abs=0.01)


def test_every_open_button_text_is_readable_on_its_group_colour():
    """WCAG 2.1 SC 1.4.3, AA for normal text: at least 4.5:1, for the white
    text the Open buttons carry on every group colour."""
    home = pytest.importorskip("sections.home")
    for name, (colour, _tagline) in shell.GROUPS.items():
        ratio = shell.contrast_ratio(colour, shell.BUTTON_TEXT)
        assert ratio >= 4.5, \
            f"{name}: {shell.BUTTON_TEXT} on {colour} is only {ratio:.2f}"


def test_the_open_buttons_are_painted_with_their_group_colour():
    home = pytest.importorskip("sections.home")
    css = home._open_button_css()
    for key, (*_rest, group) in shell.SECTIONS.items():
        fill = shell.GROUPS[group][0]
        rule = re.search(rf"\.st-key-home_{key} button\{{([^}}]*)\}}", css)
        assert rule, f"{key}: no rule for its Open button"
        assert f"background-color:{fill}" in rule.group(1)
        assert f"color:{shell.BUTTON_TEXT}" in rule.group(1)


# --------------------------------------------------------------------------- #
# The three levels of navigation inside a screen
# --------------------------------------------------------------------------- #

ROOT = Path(__file__).resolve().parent.parent


def test_every_screen_takes_its_group_colour_or_the_theme_accent():
    for key, (*_rest, group) in shell.SECTIONS.items():
        assert shell.screen_accent(key) == shell.GROUPS[group][0], key
    config = tomllib.loads((ROOT / ".streamlit" / "config.toml").read_text())
    accent = config["theme"]["light"]["primaryColor"]
    for key in shell.UTILITIES:
        assert shell.screen_accent(key) == accent, key
    assert shell.screen_accent(shell.HOME) == accent


def test_the_view_bar_text_is_readable_on_every_screen_colour():
    """The chosen pill is filled with the screen colour and written in
    BUTTON_TEXT: the same 4.5:1 as the Open buttons, theme accent included."""
    colours = {shell.screen_accent(key) for key in shell.screen_keys()}
    for colour in colours:
        assert shell.contrast_ratio(colour, shell.BUTTON_TEXT) >= 4.5, colour


@pytest.mark.parametrize("colour", ["#4c72b0", "#438452", "#bb5b25",
                                    "#7c6cb0"])
def test_navigation_css_styles_each_level_in_the_given_colour(colour):
    css = shell.navigation_css(colour)
    assert css.startswith("<style>") and css.endswith("</style>")
    bar = f'[class*="st-key-{shell.VIEW_BAR_PREFIX}"]'
    # Level 1: the chosen pill filled with the colour, its text white.
    assert (f'{bar} label[data-testid="stRadioOption"][data-selected="true"]'
            f'{{background:{colour};') in css
    assert f'[data-selected="true"] p{{color:{shell.BUTTON_TEXT}}}' in css
    # Level 2: the underline in the colour; the label back to the text colour.
    assert f".react-aria-SelectionIndicator{{height:3px;background:{colour}}}" \
        in css
    assert '[aria-selected="true"] p{color:inherit}' in css
    # Level 3: tabs inside a tab are restyled and lose the underline.
    assert '.stTabs .stTabs [data-testid="stTab"]{' in css
    assert ".stTabs .stTabs .react-aria-SelectionIndicator{display:none}" in css
    # Tints are the same colour, not another one.
    red, green, blue = (int(colour[i:i + 2], 16) for i in (1, 3, 5))
    assert f"rgba({red},{green},{blue}," in css


def test_navigation_css_targets_no_generated_class_name():
    """Streamlit's st-emotion-cache-* names change between releases."""
    assert "emotion" not in shell.navigation_css("#4c72b0")


def test_every_view_selector_goes_through_view_bar():
    """A view selector written out as a bare st.radio would escape the
    stylesheet and keep the old look. The screens label their view selector
    "View", and the analysis screen its family selector "Section"; a radio
    with another label, even horizontal with its label hidden (the rpm/g
    direction, the glycerol mode), sets an option and stays a radio."""
    offenders = [path.name for path in sorted((ROOT / "sections").glob("*.py"))
                 if re.search(r'st\.radio\(\s*"(View|Section)"', path.read_text())]
    assert not offenders, f"view selector outside shell.view_bar: {offenders}"


def test_view_bar_keeps_the_radio_key():
    """Kept settings, session files and guide steps address the radio by its
    own key; the prefix is only on the container around it."""
    from streamlit.testing.v1 import AppTest

    def app():
        import shell
        shell.view_bar("View", ["One", "Two"], "demo_view")

    at = AppTest.from_function(app).run()
    assert not at.exception
    assert at.radio(key="demo_view").value == "One"
    at.radio(key="demo_view").set_value("Two").run()
    assert at.radio(key="demo_view").value == "Two"


# --------------------------------------------------------------------------- #
# The sidebar: one folding block per group
# --------------------------------------------------------------------------- #


def test_only_the_current_screens_group_is_open_on_arrival():
    for key, (*_rest, group) in shell.SECTIONS.items():
        state = shell.sidebar_groups_open(key)
        assert list(state) == list(shell.sections_by_group())
        assert [name for name, is_open in state.items() if is_open] == [group]


def test_the_home_page_and_the_utilities_open_no_group():
    for screen in [shell.HOME, *shell.UTILITIES]:
        assert shell.screen_group(screen) is None
        assert not any(shell.sidebar_groups_open(screen).values()), screen


def test_the_sidebar_css_edges_every_group_in_its_colour():
    css = shell.sidebar_group_css()
    assert css.startswith("<style>") and css.endswith("</style>")
    for name in shell.sections_by_group():
        colour = shell.GROUPS[name][0]
        assert (f".st-key-{shell.sidebar_group_key(name)} details"
                f"{{border-left:5px solid {colour}}}") in css
    assert "emotion" not in css


def test_the_router_rewrites_the_sidebar_only_on_a_change_of_screen():
    """Rewriting the open state on every run would close a group the user
    had just opened by hand, on the rerun that opening it triggers."""
    source = (ROOT / "app.py").read_text()
    assert ('if st.session_state.get("_drawn_screen") != section:\n'
            "        for group, is_open in shell.sidebar_groups_open(section)"
            ) in source
    assert 'on_change="rerun"' in source
