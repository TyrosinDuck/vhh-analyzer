"""
VHH tool box, Streamlit front-end: the router, and nothing else.

What this file does, in order: import every module of the project inside one
guard, refuse to run if any of them is older than this release expects, draw
the sidebar, and hand the run to exactly one screen.

What it does not do: compute, draw a screen, or hold a list of the screens.
Every cached computation is in `compute.py`, every screen is a `render` in
`sections/`, and the set of screens is derived from `shell.screen_keys()`,
which reads `shell.SECTIONS` and `shell.UTILITIES`. Adding a section is one
entry in `SECTIONS`, one file in `sections/`, one line in `REQUIRED_MODULES`,
and no edit here. This file was a single 3 911-line script before the screens
were pulled out of it; keeping it a router is what stops it growing back.

Data handling: submitted sequences are never written to a persistent file,
logged or sent to a third party. They are processed in the server's memory. The
result cache is deliberately short-lived (see CACHE_TTL) and the alignment step
writes a temporary FASTA that is deleted as soon as the figure is rendered.

All analysis logic lives in vhh_core.py, sanger.py, cloning.py, structure.py,
bench.py and buffers.py, which a notebook can import exactly the same way.

Run locally:   streamlit run app.py
"""

from __future__ import annotations

import importlib
import time

import streamlit as st


def _updating(exc: BaseException) -> None:
    """Say the app is updating and end this run, instead of a traceback.

    A deploy swaps the source files under a server that is already running,
    and Streamlit drops the changed modules out of ``sys.modules`` so the next
    run picks them up. A page loaded in that window can ask for a module in
    the middle of that swap and get a ``KeyError`` naming it (seen in the
    console as ``KeyError: 'generator'``), or an ``ImportError`` from a file
    caught half written. Either reaches the visitor as a raw traceback on what
    is otherwise a working app, and it is transient: the next run, a second
    later, imports fine.

    The same message would hide a file that is really missing, which is a
    plausible outcome of copying a build over a folder by hand, so the
    exception itself is printed underneath, small: a message that is still
    there after a reload is not an update.
    """
    st.info("The app is updating. Reload the page in a few seconds.",
            icon="🔄")
    st.caption(f"If this is still here after a reload, the import failed "
               f"with {type(exc).__name__}: {exc}")
    st.stop()


# Every module of this project is imported inside this block, because these
# imports are the first thing a run does and therefore the first thing a
# mid-deploy run trips on. The guard used to sit only around the version check
# further down, which runs after them and so never got the chance.
# tests/test_regressions.py fails if a project module is imported outside it.
#
# The modules are imported for their side effect of being loaded, not for what
# this file calls: a router calls one `render` and the version check. The
# screens and the cached layer import what they need themselves. This block
# used to pull in sixty-two names from `compute` and twenty from `shell`,
# left behind when the screens moved into `sections/`, and a dead import list
# is one more thing to keep in step with nothing.
try:
    import af3
    import bench
    import buffers
    import cloning
    import codons
    import compute
    import constructs
    import gel
    import generator
    import guides
    import library
    import provenance
    import ranking
    import reference
    import repertoire
    import sanger
    import specificity
    import session
    import shell
    import structure
    import triage
    import vhh_core as vc
    # Submodules, not `from sections import analysis, bench, ...`: half of
    # those names are also the name of a root module imported just above
    # (`bench`, `buffers`, `cloning`, `library`, `reference`, `structure`),
    # and the second binding would silently win. The router reaches a screen
    # through `SCREENS` rather than through any of these names.
    import sections.analysis
    import sections.bench
    import sections.buffers
    import sections.cloning
    import sections.curves
    import sections.gel
    import sections.genes
    import sections.guides
    import sections.home
    import sections.library
    import sections.manual
    import sections.phage
    import sections.provenance
    import sections.reference
    import sections.sequencing
    import sections.structure
    from shell import (APP_ICON, APP_NAME, CACHE_MAX_ENTRIES, CACHE_TTL, FIT,
                       HOME, SECTIONS, Settings, UTILITIES, anarci_status,
                       footer, go_to, screen_keys, scroll_to_top,
                       sections_by_group)
except (KeyError, ImportError) as _exc:
    _updating(_exc)


# Wall-clock start of this script run. Streamlit re-executes the whole file on
# every interaction, so this is set afresh each time and measures what the user
# actually waits for, not just the analysis loop.
_RUN_STARTED = time.perf_counter()

st.set_page_config(page_title=APP_NAME, page_icon=APP_ICON, layout="wide")

# The analysis modules live in separate files that are updated together with this
# one. Copying only app.py across used to fail deep inside a call with an opaque
# AttributeError; this turns that into a message naming the stale file.
REQUIRED_MODULES = {"vhh_core": "2026.12.08a", "sanger": "2026.12.01c",
                    "session": "2026.11.24a",
                    "provenance": "2026.12.07g",
                    "sections.provenance": "2026.12.03a",
                    "cloning": "2026.12.04b", "generator": "2026.12.04a",
                    "constructs": "2026.11.23a",
                    "gel": "2026.12.07b",
                    "curves": "2026.12.07d",
                    "repertoire": "2026.12.08a",
                    "triage": "2026.12.08a", "ranking": "2026.11.17a", "codons": "2026.11.17a",
                    "library": "2026.11.13b", "structure": "2026.12.04a",
                    "shell": "2026.12.10a", "compute": "2026.12.07e",
                    "af3": "2026.11.17a",
                    "demo": "2026.12.07a",
                    "reference": "2026.11.12a",
                    "sections.analysis": "2026.12.08a",
                    "sections.analysis._shared": "2026.12.08a",
                    "sections.analysis.screen": "2026.12.10a",
                    "sections.analysis.triage_family": "2026.12.08a",
                    "sections.analysis.identity_family": "2026.12.08a",
                    "sections.analysis.developability_family": "2026.12.08a",
                    "sections.analysis.comparison_family": "2026.12.08a",
                    "sections.analysis.repertoire_family": "2026.12.08a",
                    "sections.analysis.outputs_family": "2026.12.08b",
                    "specificity": "2026.12.04a",
                    "tnp": "2026.12.04a",
                    "sabdab": "2026.11.12a",
                    "elsewhere": "2026.11.12b",
                    "sections.bench": "2026.12.04a",
                    "sections.phage": "2026.12.04a",
                    "plates": "2026.11.23a",
                    "sections.plates": "2026.12.03a",
                    "sections.buffers": "2026.12.03a",
                    "buffers": "2026.12.04a",
                    "sections.reference": "2026.12.03a",
                    "bench": "2026.12.08a",
                    "sections.cloning": "2026.12.08a",
                    "sections.gel": "2026.12.08a",
                    "sections.curves": "2026.12.08a",
                    "sections.genes": "2026.12.08a",
                    "guides": "2026.11.24c",
                    "sections.guides": "2026.12.01a",
                    "sections.home": "2026.12.10a",
                    "sections.library": "2026.12.08a",
                    "sections.manual": "2026.12.03a",
                    "sections.sequencing": "2026.12.08a",
                    "sections.structure": "2026.12.08a"}


def _imported(name: str):
    """Import a module by name, or end the run while it is being replaced.

    The imports above have already loaded every module, so this is normally a
    lookup in ``sys.modules``. It can still race a deploy that drops a module
    between the two, and gets the same treatment, see ``_updating``.
    """
    try:
        return importlib.import_module(name)
    except (KeyError, ImportError) as exc:
        _updating(exc)


_checked = {name: _imported(name) for name in REQUIRED_MODULES}

# Resolved from the dict by name rather than from a second hand-written list of
# (name, wanted, module) triples. That list was the duplication the dict was
# supposed to avoid: adding a module meant editing both, and forgetting the
# second one meant the new module was never checked at all.
_stale = [f"`{name}.py` (has {getattr(_module, '__version__', 'no version')}, "
          f"needs {want})"
          for name, want in REQUIRED_MODULES.items()
          for _module in (_checked[name],)
          if getattr(_module, "__version__", None) != want]
if _stale:
    st.error("Some modules are out of date, update " + ", ".join(_stale) +
             " alongside `app.py`, they are released together.")
    st.stop()

# One module per screen, taken from the dict that was just version-checked
# rather than from a mapping written out here: a screen this router could draw
# without having checked its version is exactly the stale-file case the check
# exists for. `test_metadata.py` fails if a screen is missing from
# `REQUIRED_MODULES`, which is what would make this raise on a click.
SCREENS = {key: _checked[f"sections.{key}"] for key in screen_keys()}


# --------------------------------------------------------------------------- #
# Session state
# --------------------------------------------------------------------------- #

st.session_state.setdefault("section", HOME)

# A widget's state cannot be written after the widget exists, so anything that
# wants to fill a widget (the sequencing section filling the analysis text area,
# a session file restoring the sidebar settings) parks the value under
# `pending_<key>` and reruns; it is moved into place here, before any widget is
# created.
#
# Derived from whatever keys are present rather than named one by one. It was
# two explicit lines, and the third thing that needed it would have been a
# third line somewhere else: a mechanism that has to be extended for each
# caller is one that the next caller reimplements badly. The keys are listed
# first and popped afterwards, because mutating a dict while iterating over it
# raises.
for _pending in [key for key in st.session_state if key.startswith("pending_")]:
    st.session_state[_pending[len("pending_"):]] = st.session_state.pop(_pending)
# Streamlit discards a widget's state once the widget stops being rendered, and
# leaving a section is exactly that. Re-asserting these keys on every run, before
# any section draws, is what keeps an input filled when you come back to it.
for _input_key in ("seq_text", "gene_dna"):
    st.session_state.setdefault(_input_key, "")
    st.session_state[_input_key] = st.session_state[_input_key]
# The same for every setting a screen keyed through `shell.kept`, so that a
# threshold or a choice survives a visit elsewhere. The keys are collected as
# the screens draw them, not listed here. This replaces the `keep_` prefix,
# which did the same for the five widgets that used it and for none of the
# others; those five keep their names. The two inputs just above are read by
# other screens before their own screen has ever been drawn, which is why they
# are named here rather than kept.
shell.hold_kept()

# A key that is not a screen can only come from a session older than a rename.
# It lands on the home page, which is reachable, rather than on a KeyError.
section = st.session_state["section"]
if section not in SCREENS:
    section = HOME

# One stylesheet for the navigation inside a screen, in the screen's colour:
# see `shell.navigation_css`. Through `st.html`, which sends a block holding
# only a <style> to the page head rather than drawing an empty element, so it
# takes no room above the screen's title.
st.html(shell.navigation_css(shell.screen_accent(section)))


# --------------------------------------------------------------------------- #
# Sidebar
# --------------------------------------------------------------------------- #

with st.sidebar:
    st.markdown(f"### {APP_ICON} {APP_NAME}")
    st.button("🏠 Home", key="nav_home", **FIT,
              disabled=section == HOME, on_click=go_to, args=(HOME,))
    # Grouped as on the home page, one folding block per group edged in the
    # group colour, only the current screen's group open on arrival: see
    # `shell.sidebar_groups_open` for when the open state is rewritten, and
    # why only then.
    st.html(shell.sidebar_group_css())
    if st.session_state.get("_drawn_screen") != section:
        for group, is_open in shell.sidebar_groups_open(section).items():
            st.session_state[shell.sidebar_group_key(group)] = is_open
    for group, keys in sections_by_group().items():
        with st.expander(group, key=shell.sidebar_group_key(group),
                         on_change="rerun"):
            st.caption(shell.GROUPS[group][1])
            for key in keys:
                icon, label, _desc, _group = SECTIONS[key]
                st.button(f"{icon} {label}", key=f"nav_{key}", **FIT,
                          disabled=section == key, on_click=go_to,
                          args=(key,))
    st.divider()
    # The manual, the guides, the reference tables and the provenance
    # register sit below the divider rather than in SECTIONS: they are what
    # you consult, not what you run, they belong to no group, and the home
    # page cards are built from SECTIONS. They are listed in
    # `shell.UTILITIES` all the same, so that the router reaches them the
    # same way it reaches a section.
    for key, (icon, label) in UTILITIES.items():
        st.button(f"{icon} {label}", key=f"nav_{key}", **FIT,
                  disabled=section == key, on_click=go_to, args=(key,))

    st.divider()

    # The settings are only drawn where they have a visible effect, and a
    # screen that does not draw them gets the defaults rather than whatever
    # the analysis screen was last left on: see `Settings.defaults`.
    if section == "analysis":
        st.markdown("#### Settings")
        # Keyed, so that a session file can put these back where they were.
        # The keys are what `sections/analysis.py` writes as `pending_set_ph`
        # and so on before rerunning; the bounds here are the ones
        # `session.METHODS_SETTINGS` validates a file against, and a test
        # checks the two agree.
        #
        # Through `shell.kept`, because this sidebar is drawn only on the
        # analysis screen. Until 2026-12-04 these three were plain keyed
        # widgets: leaving the screen took the widget away, Streamlit dropped
        # the entry with it, and a pH set to 6.0 was back at 7.4 on return,
        # while the manual promised that a setting stays as you set it. The
        # defaults move here from the widgets' own arguments, which is what
        # `kept` asks for: a widget given both warns, and the session-state
        # entry wins anyway.
        ph = st.slider("pH for net charge", 3.0, 10.0, step=0.1,
                       key=shell.kept("set_ph", float(vc.DEFAULTS["ph"])),
                       help="Net charge and the stability flags use this pH.")
        window = st.slider("Profile window (residues)", 3, 21, step=2,
                           key=shell.kept("set_window",
                                          int(vc.DEFAULTS["profile_window"])),
                           help="Sliding window for the per-residue profiles.")
        has_anarci = anarci_status()
        options = ["auto", "regex"] + (["anarci"] if has_anarci else [])
        method = st.selectbox(
            "CDR annotation method", options,
            key=shell.kept("set_method", options[0], among=options),
            help="'auto' uses ANARCI when available and falls back to the regex "
                 "anchors otherwise.")
        st.caption(f"ANARCI: "
                   f"{'available' if has_anarci else 'not installed, regex only'}")
        st.divider()
        settings = Settings(ph=ph, window=window, method=method)
    else:
        settings = Settings.defaults()

    with st.expander("🔒 How your sequences are handled"):
        st.markdown(f"""
Sequences, chromatograms and plasmids are **never written to a persistent file,
logged, or sent to a third party**. They are processed in the server's memory and
the results are kept in a short-lived cache ({CACHE_TTL // 60} min,
{CACHE_MAX_ENTRIES} entries max) that only exists to keep the controls responsive.

This app runs on Streamlit Community Cloud, i.e. on third-party infrastructure.
Traffic is encrypted, nothing is stored, but the data does pass through a server
that is not yours.

**For confidential or unpublished material**, run the app on your own machine
instead. The code is open source: clone the repository, `pip install -r
requirements.txt`, `streamlit run app.py`, and nothing ever leaves your computer.
""")
    st.caption("All values are theoretical, derived from the sequence alone. "
               "Confirm pI and extinction coefficient experimentally before "
               "relying on them.")

    # Back to the top of the page when the screen has changed since the last
    # run, and only then. In the sidebar so that the invisible fragment takes
    # no room above the screen's title.
    if st.session_state.get("_drawn_screen") != section:
        scroll_to_top(section)
    st.session_state["_drawn_screen"] = section


# --------------------------------------------------------------------------- #
# The screen
# --------------------------------------------------------------------------- #

SCREENS[section].render(settings)

# The page is now fully built, so the status line under the Analyze button can
# be replaced with the figure the user actually experienced. A placeholder can be
# rewritten later in the same run, which is exactly what this relies on. Only
# the analysis screen sets these; on every other screen both pops return None.
_slot = st.session_state.pop("_status_slot", None)
_parts = st.session_state.pop("_status_parts", None)
if _slot is not None and _parts is not None:
    _total, _analysis = _parts
    _whole = time.perf_counter() - _RUN_STARTED
    _fmt = lambda t: f"{t * 1000:.0f} ms" if t < 1 else f"{t:.1f} s"
    _slot.success(
        f"{_total} sequence{'s' if _total != 1 else ''} · "
        f"characterised in {_fmt(_analysis)} · page built in {_fmt(_whole)}",
        icon="✅")

footer()
