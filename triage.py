"""
triage, one row per sequence, every flag the app can raise, side by side.

The app computes a great deal about each sequence, spread over a dozen tabs.
That is the right shape for studying one candidate and the wrong shape for the
moment you actually have to decide: sixteen clones out of a screening, ten slots
in a synthesis order. This module collapses everything into one table you can
sort by whichever column matters today.

**There is no composite score, deliberately.** Weighting a deamidation site
against a hydrophobic patch against three divergent framework positions means
choosing what matters, and that depends on what the VHH is for, a reagent for
your own ELISA and a candidate you intend to humanise have nothing in common.
A single number would hide that choice behind a decimal point. The columns sit
next to each other; you sort.

Every metric here is computed by the same functions that produce the individual
tabs, so a number in this table and the same number in its own tab cannot
disagree.
"""

from __future__ import annotations

import pandas as pd

import repertoire as rp
import specificity as sp
import vhh_core as vc

__all__ = ["triage_table", "COLUMN_GROUPS", "FLAG_COLUMNS", "COLUMN_LABELS",
           "__version__"]

__version__ = "2026.12.08a"

# For the UI, so a column can be shown or hidden by theme rather than one by one
COLUMN_GROUPS = {
    "Identity": ["name", "type", "length", "cdr3_len"],
    "Physico-chemical": ["mw_kda", "pI", "gravy", "instability_index"],
    "Liabilities": ["liability_score", "n_high_risk", "n_liab_in_CDR"],
    "Aggregation": ["worst_window", "n_apr"],
    "Repertoire": ["n_unusual", "rarest"],
    "Cysteines": ["n_cys", "n_orphan_cys", "extra_disulfide"],
    "Antibody": ["hallmark_score", "humanness", "closest_human"],
    # The plastic resemblance score of `specificity.py` is deliberately absent.
    # This table is read as a table of flags, every column in it is calibrated
    # against something, and an uncalibrated percentile sitting between two
    # that are not would be read as one of them. It has its own tab, where the
    # caveat is in front of the number.
    "Specificity": ["polyreactivity_pct"],
}

# Boolean columns, so the table can be filtered down to "show me only what has
# something wrong with it"
FLAG_COLUMNS = ["has_high_risk", "has_orphan_cys", "has_unusual_residue",
                "has_apr", "liab_in_CDR", "polyreactive"]

# On-screen header and tooltip for each column. The column names stay what
# they are, because they are the CSV header and what a notebook gets from
# `triage_table`; only the screen shows these. A test checks that every
# column the table can carry has an entry.
COLUMN_LABELS = {
    "name": ("Name", "From the FASTA header."),
    "type": ("Type", "VHH, conventional VH, or another protein, as classified."),
    "length": ("Length", "In residues."),
    "cdr3_len": ("CDR3 length", "In residues, from the annotation."),
    "mw_kda": ("Mass (kDa)", "Theoretical, from the sequence."),
    "pI": ("pI", "Predicted from the sequence."),
    "gravy": ("GRAVY", "Mean Kyte-Doolittle hydropathy; higher is more "
              "hydrophobic."),
    "instability_index": ("Instability index", "As computed by Biopython "
                          "ProtParam."),
    "liability_score": ("Liability score", "Summed motif scores, see "
                        "Developability > Liabilities."),
    "n_high_risk": ("High-risk motifs", "Motifs rated High."),
    "n_liab_in_CDR": ("Motifs in a CDR", "Motifs lying in a CDR."),
    "worst_window": ("Worst window", "Lowest aggregation window score; lower "
                     "is more prone. See Developability > Aggregation."),
    "n_apr": ("Prone regions", "Windows below the aggregation threshold."),
    "n_unusual": ("Unusual residues", "Framework residues rare in the "
                  "reference repertoire."),
    "rarest": ("Rarest residue", "Residue and IMGT position, with its "
               "frequency in the reference."),
    "n_cys": ("Cysteines", "Count in the sequence."),
    "n_orphan_cys": ("Unpaired Cys", "Cysteines in neither the canonical "
                     "pair nor an extra pair."),
    "extra_disulfide": ("Extra disulfide", "A second pair, inferred from "
                        "position only."),
    "hallmark_score": ("Hallmarks (0-4)", "Camelid FR2 hallmark residues "
                       "present."),
    "humanness": ("Humanness (%)", "Framework identity to the closest human "
                  "IGHV3 germline."),
    "closest_human": ("Closest human V", "That germline."),
    "polyreactivity_pct": ("Polyreactivity pct", "Percentile, see "
                           "Developability > Polyreactivity."),
    "has_high_risk": ("High-risk", "At least one High motif."),
    "has_orphan_cys": ("Unpaired Cys", "At least one unpaired cysteine."),
    "has_unusual_residue": ("Unusual", "At least one rare framework residue."),
    "has_apr": ("Prone region", "At least one aggregation-prone region."),
    "liab_in_CDR": ("Motif in CDR", "At least one motif in a CDR."),
    "polyreactive": ("Polyreactive", "Percentile at or above the flag."),
}


def _safe(fn, default=None):
    try:
        return fn()
    except Exception:
        return default


def triage_table(seqs: dict[str, str], annotations: dict,
                 kinds: dict | None = None, ph: float | None = None,
                 include_added: bool = True,
                 rare_threshold: float = rp.RARE_THRESHOLD,
                 min_support: int = rp.MIN_SUPPORT,
                 agg_window: int | None = None,
                 agg_threshold: float = vc.APR_THRESHOLD,
                 annotation_is_imgt: bool = False) -> pd.DataFrame:
    """Every per-sequence metric the app computes, one row each.

    ``kinds`` is the classification map; without it the ``type`` column reads
    "unknown". Anything that cannot be computed for a given sequence, a
    non-antibody has no hallmark score, comes back as ``None`` rather than
    raising, so one awkward sequence never empties the table.

    ``annotation_is_imgt`` says whether ``annotations`` came from ANARCI. The
    polyreactivity column needs IMGT CDRs and takes them from the annotation
    when it can; otherwise `specificity` re-annotates from its own anchors and
    leaves the cell empty when they do not hold. The regex annotation of
    `vhh_core` is never used for it, see the comment in `specificity.py`.

    ``agg_window`` and ``agg_threshold`` are here for the same reason as
    ``rare_threshold`` and ``min_support``: the screen shows this table beside
    tabs that expose all four, and a column computed at the module default
    while the tab beside it shows another number is the kind of disagreement
    nobody goes looking for. ``agg_window`` of ``None`` means
    `vhh_core.aggregation_profile`'s own default.
    """
    rows = []
    for name, seq in seqs.items():
        ann = annotations.get(name)
        kind = (kinds or {}).get(name) or {}
        row = {"name": name,
               "type": kind.get("kind", "unknown"),
               "length": len(vc.clean_sequence(seq))}

        props = _safe(lambda: vc.characterize(name, seq, ph=ph), {}) or {}
        row.update({
            "mw_kda": props.get("mw_kda"),
            "pI": props.get("pI"),
            "gravy": props.get("gravy"),
            "instability_index": props.get("instability_index"),
            "n_cys": props.get("n_Cys"),
        })

        is_domain = bool(kind.get("full_analysis"))
        row["cdr3_len"] = len(((ann or {}).get("CDR3") or {}).get("seq") or "") or None

        liab = _safe(lambda: vc.find_liabilities(seq, ann,
                                                 include_added=include_added))
        if liab is not None and len(liab):
            row.update({
                "liability_score": round(float(liab["score"].sum()), 1),
                "n_high_risk": int((liab["risk"] == "High").sum()),
                "n_liab_in_CDR": int(liab["in_CDR"].sum()),
            })
        else:
            row.update({"liability_score": 0.0, "n_high_risk": 0,
                        "n_liab_in_CDR": 0})

        def _agg():
            profile = (vc.aggregation_profile(seq) if agg_window is None
                       else vc.aggregation_profile(seq, window=agg_window))
            regions = vc.aggregation_regions(profile, ann,
                                             threshold=agg_threshold)
            summary = vc.aggregation_summary(profile, regions)
            return summary["min_score"], summary["n_regions"]
        worst, n_apr = _safe(_agg, (None, None))
        row.update({"worst_window": worst, "n_apr": n_apr})

        def _rare():
            table = rp.rare_residues(seq, threshold=rare_threshold,
                                     min_support=min_support)
            flagged = table[table["rare"]]
            if not len(flagged):
                return 0, None
            worst_row = flagged.sort_values("frequency").iloc[0]
            return len(flagged), (f"{worst_row['residue']}{worst_row['imgt']} "
                                  f"({worst_row['frequency']:.1%})")
        n_unusual, rarest = _safe(_rare, (None, None)) if is_domain else (None, None)
        row.update({"n_unusual": n_unusual, "rarest": rarest})

        # The disulfide, hallmark and humanness analyses all assume a variable
        # domain. Run on anything else they produce confident nonsense, the
        # canonical-pair logic reports lysozyme's eight perfectly ordinary
        # cysteines as eight orphan thiols, so they are left empty rather than
        # answered wrongly.
        ds = _safe(lambda: vc.disulfides(seq, ann)) if is_domain else None
        row.update({
            "n_orphan_cys": ds["n_orphan"] if ds else None,
            "extra_disulfide": ds["has_extra_pair"] if ds else None,
        })

        row["hallmark_score"] = _safe(
            lambda: vc.hallmarks(seq, ann).get("camelid_score")) if is_domain else None

        hum = _safe(lambda: vc.humanness(seq)) if is_domain else None
        row.update({
            "humanness": (hum or {}).get("identity"),
            "closest_human": (hum or {}).get("gene"),
        })

        # Polyreactivity, on the IMGT CDRs only. A sequence that is not a
        # variable domain has none, and one whose CDRs could not be placed
        # keeps an empty cell: `polyreactive` then reads False, which says "not
        # flagged", not "clean". The tab is where the reason is given.
        poly = None
        if is_domain:
            cdrs = sp.model_cdrs(seq, ann, annotation_is_imgt)
            if cdrs.ok:
                poly = float(sp.polyreactivity_percentile(
                    sp.polyreactivity([cdrs.cdrs]))[0])
        row["polyreactivity_pct"] = round(poly, 1) if poly is not None else None

        row.update({
            "polyreactive": bool(poly is not None and poly >= sp.FLAG_PERCENTILE),
            "has_high_risk": bool(row["n_high_risk"]),
            "has_orphan_cys": bool(row["n_orphan_cys"]),
            "has_unusual_residue": bool(row["n_unusual"]),
            "has_apr": bool(row["n_apr"]),
            "liab_in_CDR": bool(row["n_liab_in_CDR"]),
        })
        rows.append(row)

    ordered = [c for group in COLUMN_GROUPS.values() for c in group] + FLAG_COLUMNS
    frame = pd.DataFrame(rows)
    return frame[[c for c in ordered if c in frame.columns]]
