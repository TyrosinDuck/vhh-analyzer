"""
sections.analysis - the Sequence analysis screen.

Fifteen views of a set of sequences, grouped into six families chosen with a
selector. Only the selected family executes: that is the point of a selector
rather than nested tabs, since Streamlit runs the body of every tab whether or
not anyone opens it. First display on seven sequences is under two seconds,
against roughly twelve when all fifteen views were tabs.

A package of one module per family since 2026-12-08, where it had been one
module of about 3300 lines. It had been kept whole on the grounds that six
files would have to thread eighteen values six ways; the `Run` object every
family receives had already removed that cost, so the single file was only
making the code harder to find one's way in. What the families share is in
`_shared`, the screen itself (the input, the run, the dispatch) in `screen`,
and each family in a module named after it. Each module carries its own
`__version__`, checked by `REQUIRED_MODULES` in `app.py` like any other, so a
deploy that updated some of them and not the others refuses to start.

The names below are re-exported so that `sections.analysis.render`, which the
router calls, and the names the tests import keep their address.
"""

from __future__ import annotations

from ._shared import (K_ADDED_MOTIFS, K_AGG_THRESHOLD, K_AGG_WINDOW,  # noqa: F401
                      K_RARE_MIN_SUPPORT, K_RARE_THRESHOLD,
                      PER_SEQUENCE_ALL_MAX, _FAMILIES, Run, detail_settings,
                      labelled, per_sequence, view_count)
from .identity_family import properties_styler
from .screen import INPUT_OPEN, input_summary, render

__version__ = "2026.12.08a"

__all__ = ["render", "Run", "detail_settings", "view_count",
           "properties_styler", "per_sequence", "labelled", "input_summary",
           "INPUT_OPEN", "PER_SEQUENCE_ALL_MAX", "K_AGG_WINDOW",
           "K_AGG_THRESHOLD", "K_RARE_THRESHOLD", "K_RARE_MIN_SUPPORT",
           "K_ADDED_MOTIFS", "__version__"]
