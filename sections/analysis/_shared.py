"""
sections.analysis._shared - what every family of the analysis screen uses.

The `Run` every family receives, the keys of the five detail settings and
`detail_settings` that reads them back, the multi-domain construct handling
that runs before any family, and the small helpers more than one family
calls. Nothing here draws a family.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field
from typing import Any

import pandas as pd
import streamlit as st

import repertoire as rep
import vhh_core as vc
from compute import (annotation_for, annotations, classify_cached,
                     dissect_cached, png_construct)
from shell import ANALYSIS_FAMILIES, FIT, kept

__version__ = "2026.12.08a"


# The five settings the detail tabs put in front of the user, each of which
# also changes a column of the triage table. Their keys are written once,
# here, because `kept(...)` at the widget and `detail_settings()` at the
# triage call are the two ends of one wire: a key spelled in two places is two
# lists of the same thing, and a typo at either end fails silently, by giving
# the triage table the module default while the tab shows something else.
#
# That is what used to happen for all five: the triage call passed none of
# them, so moving the smoothing window, the aggregation threshold, the rarity
# threshold or the minimum support, or unticking the added motifs, changed the
# detail tab and left `worst_window`, `n_apr`, `n_unusual` and
# `liability_score` in the triage table, and the ranks of the Compare view
# with them, reading off the defaults. The manual said the two could never
# disagree; now they cannot.
K_AGG_WINDOW = "agg_window"
K_AGG_THRESHOLD = "agg_threshold"
K_RARE_THRESHOLD = "rare_threshold"
K_RARE_MIN_SUPPORT = "rare_min_support"
K_ADDED_MOTIFS = "dev_added_motifs"


def detail_settings() -> dict:
    """What the detail tabs are set to, read as the triage table must read it.

    A tab that has not been opened in this session has never drawn its
    widgets, so its key is absent from the session state and the module
    default is the answer: which is also what that tab would show the first
    time it is drawn, so the two still agree.
    """
    get = st.session_state.get
    return {
        "agg_window": int(get(K_AGG_WINDOW, vc.DEFAULTS["profile_window"])),
        "agg_threshold": float(get(K_AGG_THRESHOLD, vc.APR_THRESHOLD)),
        "rare_threshold": float(get(K_RARE_THRESHOLD, rep.RARE_THRESHOLD)),
        "min_support": int(get(K_RARE_MIN_SUPPORT, rep.MIN_SUPPORT)),
        "include_added": bool(get(K_ADDED_MOTIFS, True)),
    }


@dataclass
class Run:
    """Everything the six families share, assembled once per render.

    A dataclass rather than eighteen parameters: the families need overlapping
    but different subsets of it, and a positional signature would have to be
    edited in seven places the first time one of them needs one more value.

    The last two entries are functions, not data. They are closures built in
    `render` over the classifications, and they belong to the run exactly as
    much as the classifications do - a family that wants to know whether to draw
    an antibody-only panel should ask the run, not re-derive the answer.
    """
    sequences: Any
    df: Any
    annotations: Any
    errors: Any
    kinds: Any
    heavy_names: Any
    vhh_names: Any
    other_names: Any
    heavy_sequences: Any
    heavy_annotations: Any
    _vh_only: Any
    ph: Any
    window: Any
    method: Any
    tabs: Any
    chosen: Any
    heavy_only_notice: Callable
    type_of: Callable
    # What followed each name on its FASTA header line, and the read
    # counts the Sanger screen wrote there (`sanger.READS_TAG`). Both are
    # read from the input text, which stays the only record of them.
    descriptions: dict = field(default_factory=dict)
    identical_reads: dict = field(default_factory=dict)
    # The names of those reads, when the header lists them
    # (`sanger.NAMES_TAG`), for the table of every read by family.
    read_names: dict = field(default_factory=dict)


# The families are declared in `shell.ANALYSIS_FAMILIES`, beside SECTIONS,
# because the Guides screen names them too, and a screen may not read the
# globals of another screen. The local name is kept for the code below.
_FAMILIES = ANALYSIS_FAMILIES



# --------------------------------------------------------------------------- #
# Multi-domain constructs
# --------------------------------------------------------------------------- #
#
# A bivalent or biparatopic VHH is one chain carrying two variable domains, and
# every VHH-specific reading in this screen is written for one domain. Before
# this, such a chain was classified "contains a V domain" and dropped out of all
# of them, which is correct for the chain and useless at the bench.
#
# What happens instead: the chain is cut into its domains, and each domain is
# added to the run as a sequence in its own right, named `<submitted>_D1`,
# `_D2`. From there every tab treats a domain as what it is, an independent
# VHH, with no tab needing to know that constructs exist. The submitted chain
# stays in the run as itself and keeps the readings that are valid for a whole
# protein, mass, pI, extinction, charge, aggregation, liabilities, DNA.
#
# Deriving sequences rather than teaching fourteen tabs about domains is the
# whole point: the alignment, the identity matrix and the clonal families then
# compare the two domains of a biparatopic against each other and against
# everything else in the submission, which is exactly the comparison worth
# having, and none of that code changed.

DOMAIN_SUFFIX = "_D"


def _construct_base_name(name: str, taken: set[str]) -> str:
    """A base name whose derived domain names collide with nothing submitted."""
    base = name
    while any(f"{base}{DOMAIN_SUFFIX}{i}" in taken for i in range(1, 10)):
        base = f"{base}'"
    return base


def _expand_constructs(sequences: dict, method: str, ph: float):
    """Dissect every multi-domain submission and add its domains to the run.

    Returns ``(sequences, constructs, note)``: the sequence set the screen will
    analyse, the dissection of each construct keyed by its submitted name, and
    a note when the expansion was refused.

    Only sequences that classification already called a fusion are dissected,
    so a submission of ordinary VHHs costs no extra ANARCI pass.
    """
    constructs, derived = {}, {}
    for name, seq in list(sequences.items()):
        kind = classify_cached(seq, method)
        if kind["kind"] != vc.KIND_FUSION:
            continue
        base = _construct_base_name(name, set(sequences))
        cut = dissect_cached(seq, base, method, ph)
        if not cut["domains"]:
            continue
        constructs[name] = cut
        for d in cut["domains"]:
            derived[d["name"]] = d["sequence"]

    if not derived:
        return sequences, constructs, None

    total = len(sequences) + len(derived)
    ceiling = vc.DEFAULTS["max_sequences"]
    if total > ceiling:
        return sequences, constructs, (
            f"{len(constructs)} multi-domain construct(s) were found, and "
            f"analysing their {len(derived)} domains separately would bring the "
            f"run to {total} sequences, above the {ceiling} allowed. The "
            "constructs are described below but their domains are not added; "
            "submit fewer sequences to get the per-domain analysis.")

    return {**sequences, **derived}, constructs, None


def _construct_panel(constructs: dict, expanded: bool) -> None:
    """What was found in each multi-domain chain, and what was done with it."""
    n = len(constructs)
    total_domains = sum(c["n_domains"] for c in constructs.values())
    st.success(
        f"**{n} multi-domain construct(s) detected, carrying {total_domains} "
        "variable domain(s).**"
        + (" Each domain was added to this run as a sequence of its own, named "
           "`<construct>_D1`, `_D2`, and goes through every antibody-specific "
           "analysis on its own. The submitted chain stays in the run and keeps "
           "the readings that apply to a whole protein."
           if expanded else ""), icon="🧩")

    for name, cut in constructs.items():
        with st.expander(f"🧩 {name}, {cut['n_domains']} domain(s), "
                         f"{cut['length']} aa", expanded=n == 1):
            st.image(png_construct(cut, name), **FIT)

            seg = cut["segments"]
            st.dataframe(
                seg[["label", "kind", "start", "end", "length"]],
                hide_index=True, **FIT,
                column_config={"label": "Segment", "kind": "Type",
                               "start": "Start", "end": "End",
                               "length": "Length (aa)"})

            comp = cut["composition"]
            props = cut["properties"].iloc[0]
            cols = st.columns(4)
            cols[0].metric("Whole chain", f"{cut['length']} aa")
            cols[1].metric("In domains", f"{comp['vhh']} aa")
            cols[2].metric("Linker", f"{comp['linker']} aa")
            cols[3].metric("Tags and other", f"{comp['tag'] + comp['other']} aa")

            if "mw_kda" in props and "pI" in props:
                m = st.columns(3)
                m[0].metric("Mass", f"{props['mw_kda']:.2f} kDa")
                m[1].metric("pI", f"{props['pI']:.2f}")
                if "ext_coeff_reduced" in props:
                    m[2].metric("ε (reduced)",
                                f"{props['ext_coeff_reduced']:,.0f}".replace(",", " ")
                                + " M⁻¹cm⁻¹")
                st.caption(
                    "Mass, pI and extinction coefficient are for the whole "
                    "chain. They are additive over the segments, so a fusion "
                    "does not invalidate them. They are **derived from the "
                    "sequence, not measured**; the extinction coefficient in "
                    "particular is the Gill and von Hippel prediction, which is "
                    "what the Bench section uses when it turns an A280 into a "
                    "concentration.")

            js = cut.get("junction_sites")
            if js is not None and not js.empty:
                strong = js[js["score"] >= 5]
                st.markdown("**Protease sites outside the domains**")
                st.caption(
                    f"{len(js)} predicted site(s) fall in a linker or a tag "
                    "rather than in a domain. This is where a construct is cut "
                    "in practice, and it is the one place a per-domain analysis "
                    "cannot look. Most are the generic trypsin and chymotrypsin "
                    "motifs that any sequence carries; the recognition sites "
                    "worth reading are the high-scoring ones.\n\n"
                    "Every site here was found in one pass over the whole "
                    "chain, not segment by segment: a motif's rule reads the "
                    "residues around it, so cutting the sequence first would "
                    "give a different answer on each side of every junction.")
                show = strong if not strong.empty else js
                st.dataframe(show[["segment", "protease", "position", "motif",
                                   "score", "note"]].head(25),
                             hide_index=True, **FIT)

            cd = cut.get("context_differences")
            if cd is not None and not cd.empty:
                st.markdown("**Read differently alone than in the chain**")
                st.caption(
                    "Each domain is read twice, once inside this chain and "
                    "once as the separate sequence the tabs above analyse. "
                    "These are the sites the two readings disagree about, and "
                    "they are differences rather than anything within a few "
                    "residues of a boundary. **The chain is the one to "
                    "believe**, it is the molecule.\n\n"
                    "`only in the construct` means the junction creates a site "
                    "the isolated domain cannot show. At a domain's first or "
                    "last residue this is usually the junction bond itself, "
                    "for instance an AspN-like cleavage before a domain that "
                    "starts with aspartate, which exists only because "
                    "something precedes it here. `only alone` is the opposite "
                    "and the one to watch: the isolated domain shows a site "
                    "that the construct blocks, which is what happens when a "
                    "linker begins with proline.")
                st.dataframe(cd[["domain", "protease", "position_in_domain",
                                 "position_in_chain", "motif", "score",
                                 "verdict"]],
                             hide_index=True, **FIT,
                             column_config={
                                 "domain": "Domain",
                                 "protease": "Protease",
                                 "position_in_domain": "Position in domain",
                                 "position_in_chain": "Position in chain",
                                 "motif": "Motif", "score": "Score",
                                 "verdict": "Seen"})
            elif cut["n_domains"]:
                st.caption(
                    f"Protease sites: the {cut['n_domains']} domain(s) read "
                    "the same on their own as they do inside this chain.")

            for w in cut["warnings"]:
                st.warning(w, icon="⚠️")

            st.caption(
                f"Domain boundaries: **{cut['bounds_quality']}**. "
                + ("ANARCI numbered each domain, so the boundaries are the "
                   "numbering's own and the linker is what is left between "
                   "them."
                   if cut["bounds_quality"] == "exact" else
                   "No ANARCI on this server, so the boundaries come from the "
                   "regex scanner and the N-terminal end of each domain is "
                   "placed by convention."))


def view_count() -> int:
    """How many distinct views the analysis offers.

    A family with no tab labels is one view drawn straight into the family's
    container; a family with labels is one view per label. Derived from
    ``_FAMILIES`` so the figure quoted in MANUAL.md §3.0 cannot drift from the
    screen, which is how it came to say fifteen against the code's fourteen.
    """
    return sum(len(labels) or 1 for _family, labels, _blurb in
               _FAMILIES.values())


# Detail drawn once per sequence, one block under the other, grows with the
# number of sequences: the Liabilities tab measured 5761 px tall on the six
# example sequences, and the app takes fifty. Up to PER_SEQUENCE_ALL_MAX
# sequences every block is drawn, as before; past that a selector shows one
# at a time. The summary tables above each block keep every sequence, so
# nothing is compared through the selector: it only chooses which detail to
# read. Where a per-sequence block is already a folded expander, as the
# cysteines and the aggregation windows are, it is left as it is: a folded
# expander is one line.
PER_SEQUENCE_ALL_MAX = 3


def labelled(frame: pd.DataFrame, labels: dict) -> dict:
    """A column_config giving each known column its readable header and a
    tooltip; a column with no entry keeps its own name."""
    return {column: st.column_config.Column(*labels[column][:1],
                                            help=labels[column][1])
            for column in frame.columns if column in labels}


def per_sequence(names: list[str], key: str) -> list[str]:
    """The sequences whose detail block to draw: all of them up to
    PER_SEQUENCE_ALL_MAX, otherwise the one picked in a selector."""
    if len(names) <= PER_SEQUENCE_ALL_MAX:
        return names
    picked = st.selectbox(
        f"Sequence, one of {len(names)}", names, key=kept(key, among=names),
        help="With more than "
             f"{PER_SEQUENCE_ALL_MAX} sequences the detail is shown one "
             "sequence at a time, so that the page does not grow with the "
             "set. The table above covers every sequence.")
    return [picked]


def _annotator_used(sequences: dict, method: str) -> str:
    """Which annotator actually ran, not which one was asked for.

    Under "auto" the setting says nothing: ANARCI runs if it is installed
    beside the app and the regex anchors run if it is not, and the same file
    reopened on another machine can therefore be annotated differently. The
    answer comes from annotating one sequence, through the same cached call
    the screen already made, so this costs nothing on a rerun.

    With no sequence to annotate there is nothing to report, and reporting the
    setting instead would be exactly the substitution this function exists to
    avoid.
    """
    if not sequences:
        return ""
    first = next(iter(sequences.values()))
    try:
        _annotation, used = annotation_for(first, method)
    except Exception:
        # Strict "anarci" with ANARCI missing raises, and the screen has
        # already said so where it matters.
        return ""
    return used
