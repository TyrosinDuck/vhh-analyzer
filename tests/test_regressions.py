"""
Regression tests, every bug this app has actually had, frozen so it cannot
come back.

These are not here to prove the app is correct. They are here because each one
of them was a real defect that shipped, was noticed by accident, and was fixed.
A test is the only thing that stops a fix from quietly coming undone the next
time the function around it is edited.

Run them from the app folder:

    pip install -r requirements-dev.txt
    pytest

Each test names the bug it guards in its docstring. If one fails, read that
docstring first: it tells you what the wrong behaviour looked like.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd
import pytest

import codons as cdn
import library as lib
import provenance as pv
import repertoire as rp
import sabdab
import specificity as sp
import triage as tg
import vhh_core as vc

ROOT = Path(__file__).resolve().parent.parent


def _analysis_source() -> str:
    """The analysis screen's source, every module of its package in one
    string. It was one file, `sections/analysis.py`, until 2026-12-08; the
    tests that read it look for a line, not for which module holds it."""
    package = ROOT / "sections" / "analysis"
    return "\n".join(path.read_text(encoding="utf-8")
                     for path in sorted(package.glob("*.py")))

# ANARCI needs the HMMER binary, which is not installed everywhere. The regex
# annotator covers canonical scaffolds, so the app works without it, and the
# tests that pin an ANARCI-specific answer skip rather than fail: a contributor
# who cannot install HMMER should still be able to run most of the suite and
# see that their change broke nothing.
needs_anarci = pytest.mark.skipif(
    not vc.anarci_available(),
    reason="ANARCI (and its HMMER binary) is not installed here")


# --------------------------------------------------------------------------- #
# Fixtures, real sequences, from the shipped library, not invented ones
# --------------------------------------------------------------------------- #

@pytest.fixture(scope="session")
def library():
    table, problems = lib.load_library(ROOT / "data" / "library.csv")
    assert not problems, f"the shipped library has problems: {problems}"
    return table


@pytest.fixture(scope="session")
def by_name(library):
    return {row["name"]: row for _, row in library.iterrows()}


def _protein(by_name, substring):
    """The one library entry whose name contains ``substring``."""
    hits = [row for name, row in by_name.items()
            if substring.lower() in name.lower() and row["protein"]]
    assert len(hits) == 1, f"{substring!r} matched {len(hits)} entries, expected 1"
    return hits[0]["protein"]


@pytest.fixture(scope="session")
def cablys3(by_name):
    return _protein(by_name, "cAbLys3")


@pytest.fixture(scope="session")
def lysozyme(by_name):
    return _protein(by_name, "lysozyme")


# --------------------------------------------------------------------------- #
# 1. The module-version banner
# --------------------------------------------------------------------------- #

def test_module_versions_match_app():
    """The staleness banner fires when a module is older than app.py expects.

    It is a real safeguard (the modules are released together) but it is also
    the single most common way to ship a broken deploy: bump a module, forget
    the dict in app.py, and the app refuses to start with a message about a file
    you did update. This test reads both and compares them, so that mismatch is
    caught here instead of in the browser.
    """
    source = (ROOT / "app.py").read_text()
    block = re.search(r"REQUIRED_MODULES\s*=\s*\{(.*?)\}", source, re.S)
    assert block, "REQUIRED_MODULES not found in app.py"
    # Dotted names included. The pattern was \w+ until 2026-12-08, which
    # stops at a dot, so every "sections.x" entry was skipped and a screen's
    # version could disagree with app.py without this test noticing.
    required = dict(re.findall(r'"([\w.]+)":\s*"([^"]+)"', block.group(1)))
    assert required, "REQUIRED_MODULES parsed as empty"

    import importlib
    for name, want in required.items():
        module = importlib.import_module(name)
        assert module.__version__ == want, (
            f"{name}.py is {module.__version__} but app.py wants {want}, "
            f"update REQUIRED_MODULES in app.py, or the module's __version__")


# --------------------------------------------------------------------------- #
# 2. Generic proteins must not be judged as antibodies
# --------------------------------------------------------------------------- #

def test_lysozyme_cysteines_are_not_orphan_thiols(lysozyme):
    """Bug: hen lysozyme's 8 perfectly ordinary cysteines were reported as 8
    free thiols.

    The canonical-pair logic assumes a VHH: one disulfide between IMGT 23 and
    104, anything else unpaired. Run on a non-antibody it produced confident
    nonsense. The rule for a sequence with no annotation is now parity: an even
    number of cysteines is not evidence of a free thiol.
    """
    assert lysozyme.count("C") == 8, \
        "the fixture is no longer hen lysozyme; update this test"
    liabilities = vc.find_liabilities(lysozyme, annotation=None)
    free = liabilities[liabilities["liability"].str.contains("thiol", case=False)]
    assert free.empty, f"free thiols reported on lysozyme: {free.to_dict('records')}"


def test_lysozyme_is_not_classified_as_an_antibody(lysozyme):
    """A non-antibody must not get the antibody analyses at all."""
    kind = vc.classify(lysozyme)
    assert kind["kind"] == vc.KIND_OTHER
    assert not kind["is_vhh"]
    assert not kind["full_analysis"]


def test_triage_leaves_antibody_columns_empty_for_a_non_antibody(lysozyme,
                                                                 cablys3):
    """Bug: the same canonical-pair leak, a second time, in the triage table.

    Fixing ``find_liabilities`` was not enough: the triage table called the
    disulfide, hallmark and humanness analyses directly. They are now gated on
    ``full_analysis``, and the cells are left empty rather than answered wrongly.
    """
    seqs = {"lysozyme": lysozyme, "cAbLys3": cablys3}
    annotations = {}
    for name, seq in seqs.items():
        try:
            annotations[name], _ = vc.annotate(seq)
        except Exception:
            annotations[name] = None
    kinds = {name: vc.classify(seq) for name, seq in seqs.items()}

    table = tg.triage_table(seqs, annotations, kinds).set_index("name")
    for column in ("n_orphan_cys", "hallmark_score", "humanness"):
        assert pd.isna(table.loc["lysozyme", column]), (
            f"{column} answered for a non-antibody: "
            f"{table.loc['lysozyme', column]!r}")
    assert pd.notna(table.loc["cAbLys3", "hallmark_score"]), \
        "the VHH lost its hallmark score, the gate is too strict"


def test_the_generator_reads_the_hallmark_tetrad_from_vhh_core():
    """The library generator must not keep its own copy of the tetrad.

    It did until November 2026: `generator.HALLMARK_POSITIONS` and
    `generator.VH_LIKE` were written out as literals beside the same four
    positions in `vhh_core.HALLMARK_POSITIONS`. They agreed, which is why
    nothing reported it, and that is the whole problem: a generator enforcing
    one reading of the tetrad while the analysis screen applies another
    produces sequences the app then calls VH-like, with no symptom pointing at
    the cause. They are now derived, and this test says so rather than leaving
    it to be undone by the next edit.

    The values are checked against the literals they replaced, not against
    `vhh_core` again, which would pass whatever the derivation did.
    """
    import generator as gn

    assert gn.HALLMARK_POSITIONS == {42: set("FYLH"), 49: set("EQDG"),
                                     50: set("RCLP"), 52: set("FGLSW")}
    assert gn.VH_LIKE == {42: "V", 49: "G", 50: "L", 52: "W"}

    positions = [imgt for imgt, _kabat, _residues, _vh, _note
                 in vc.HALLMARK_POSITIONS]
    assert sorted(gn.HALLMARK_POSITIONS) == sorted(positions)
    assert sorted(gn.VH_LIKE) == sorted(positions)


# --------------------------------------------------------------------------- #
# 3. Repairs must not break the fold
# --------------------------------------------------------------------------- #

@needs_anarci
def test_repairs_never_touch_a_structurally_conserved_position(cablys3):
    """Bug: the repair suggester proposed W36F and W111F.

    Those are the FR2 and FR4 tryptophans (IMGT 41 and 118) which are
    conserved across every immunoglobulin domain. "Repairing" an oxidation
    liability by removing them trades a chemical risk for a protein that does
    not fold. The four conserved positions are now refused outright.
    """
    liabilities = vc.find_liabilities(cablys3)
    annotation, _ = vc.annotate(cablys3)
    repairs = vc.suggest_repairs(cablys3, liabilities, annotation)
    if not len(repairs):
        pytest.skip("no repairs suggested for this sequence")

    numbering = {i: num for num, ins, _aa, i in vc.imgt_numbering(cablys3)
                 if not ins}
    offered = repairs[repairs["substitution"] != "-"]
    for _, row in offered.iterrows():
        position = int(row["position"])
        imgt = numbering.get(position - 1)
        assert imgt not in vc.CONSERVED_IMGT, (
            f"substitution {row['substitution']} offered at IMGT {imgt}, "
            f"which is conserved ({vc.CONSERVED_IMGT.get(imgt)})")


def test_apply_repairs_refuses_two_substitutions_at_one_position(cablys3):
    """Bug: the default selection offered C→S and C→A at the same position.

    Both are reasonable on their own and applying both is meaningless. The
    conflict is a decision for the user, so it is refused rather than resolved.
    """
    first_cys = cablys3.find("C") + 1
    assert first_cys > 0
    sequence, problems = vc.apply_repairs(
        cablys3, [f"C{first_cys}S", f"C{first_cys}A"])
    assert problems, "a conflicting pair of substitutions was applied silently"
    assert sequence == cablys3, (
        "one of two conflicting substitutions was applied anyway, the order "
        "of the list must not decide a question the caller has not answered")


def test_apply_repairs_refuses_a_substitution_whose_residue_does_not_match(cablys3):
    """A substitution is only meaningful if the original residue is there."""
    wrong = "W1Q" if cablys3[0] != "W" else "Q1W"
    sequence, problems = vc.apply_repairs(cablys3, [wrong])
    assert problems and sequence == cablys3


# --------------------------------------------------------------------------- #
# 4. Empty tables must keep their shape
# --------------------------------------------------------------------------- #

def test_liabilities_table_keeps_its_columns_when_empty():
    """Bug: a clean sequence gave a DataFrame with no columns, and the repair
    panel died on ``KeyError: 'score'``.

    An empty result is a normal outcome and must have the same shape as a
    non-empty one, or every consumer needs its own special case.
    """
    clean = "GSGSGSGSGSGSGSGSGSGSGSGSGSGSGS"
    table = vc.find_liabilities(clean)
    assert list(table.columns) == vc.LIABILITY_COLUMNS
    assert table.empty


# --------------------------------------------------------------------------- #
# 5. IMGT numbering semantics
# --------------------------------------------------------------------------- #

@needs_anarci
def test_imgt_position_map_keeps_insertion_coded_positions(cablys3):
    """Regression from a refactor, not from a user report.

    Caching the ANARCI call changed ``imgt_position_map`` so that an insertion
    code (111A, 112B) no longer overwrote its base number. That was arguably an
    improvement, but it silently changed every region boundary downstream, so
    the original behaviour was restored. This test pins it: the map is keyed by
    the bare IMGT number, and an insertion shares its base key.
    """
    mapping = vc.imgt_position_map(cablys3)
    assert mapping, "no numbering produced, is ANARCI installed?"
    assert all(isinstance(key, int) for key in mapping), \
        "the map must be keyed by bare integers, not by '111A'-style strings"
    for position in (23, 104):
        assert mapping.get(position) == "C", \
            f"IMGT {position} should be the canonical cysteine, got " \
            f"{mapping.get(position)!r}"


@needs_anarci
def test_cablys3_cdr3_is_what_the_pdb_entry_says(cablys3):
    """A frozen annotation, checked against PDB 1MEL when the entry was added.

    If this changes, either the annotator changed or the library entry did.
    Both are worth knowing about.
    """
    annotation, method = vc.annotate(cablys3, "anarci")
    assert "ANARCI" in method
    assert annotation["CDR3"]["seq"] == "AADSTIYASYYECGHGLSTGGYGYDS"


# --------------------------------------------------------------------------- #
# 6. Back-translation must be reversible
# --------------------------------------------------------------------------- #

def test_reverse_translation_round_trips_for_every_library_protein(library):
    """The property that must hold for every sequence, not just the tested one.

    The optimiser removes restriction sites, breaks homopolymers and balances
    GC. Any of those steps could in principle change an amino acid. Translating
    the result back and comparing is the only check that actually proves it did
    not.
    """
    for _, row in library.iterrows():
        protein = row["protein"]
        if not protein:
            continue
        dna = vc.reverse_translate(protein)["dna"]
        back = vc.translate_dna(dna).rstrip("*")
        assert back == protein, f"{row['name']}: round trip changed the protein"


def test_library_dna_translates_to_its_protein(library):
    """Where an entry carries both, they must agree.

    ``load_library`` already flags a mismatch, and the ``library`` fixture
    asserts there are no problems, this states the invariant explicitly so the
    reason is obvious when it breaks.
    """
    both = library[(library["has_protein"]) & (library["has_dna"])]
    for _, row in both.iterrows():
        back = vc.translate_dna(row["dna"]).rstrip("*")
        assert back.lstrip("M") == row["protein"].lstrip("M") \
            or back == row["protein"], f"{row['name']}: DNA and protein disagree"


# --------------------------------------------------------------------------- #
# 7. Lowering GC must not create a codon-usage problem
# --------------------------------------------------------------------------- #

def test_gc_fix_preserves_the_protein_and_respects_the_usage_floor(cablys3):
    """The explicit requirement: do not trade a GC problem for a rare codon.

    Every substituted codon must still be one *E. coli* actually uses, at or
    above ``codons.MIN_USAGE`` of its synonym family's relative adaptiveness.
    """
    dna = vc.reverse_translate(cablys3)["dna"]
    gc = cdn.gc_windows(dna)
    regions = cdn.gc_regions(gc)
    result = cdn.suggest_gc_fix(dna, regions)

    assert result["protein_unchanged"], "the GC fix changed the protein"
    assert vc.translate_dna(result["dna"]).rstrip("*") == cablys3

    _usage, relative = cdn.codon_usage()
    suggestions = result["suggestions"]
    if not len(suggestions):
        pytest.skip("this gene needed no GC fix")
    for _, row in suggestions.iterrows():
        new = row["to"] if "to" in row else row.get("new_codon")
        if not new:
            continue
        amino = vc.translate_dna(new)
        weight = relative.get(amino, {}).get(new)
        assert weight is not None, f"{new} is not in the usage table"
        assert weight >= cdn.MIN_USAGE, (
            f"{new} ({amino}) has relative usage {weight:.2f}, below the "
            f"{cdn.MIN_USAGE} floor, a GC fix traded for a rare codon")
        assert new not in cdn.RARE_CODONS, f"{new} is a documented rare codon"


def test_gc_regions_do_not_overlap(cablys3):
    """Bug: 98 "extreme windows" were reported on the app's own optimised gene.

    Overlapping 30-nt windows were each counted as a separate finding. They are
    now merged into regions, and the merge itself had a bug that left
    overlapping spans, which is what this pins.
    """
    dna = vc.reverse_translate(cablys3)["dna"]
    regions = cdn.gc_regions(cdn.gc_windows(dna))
    if len(regions) < 2:
        pytest.skip("fewer than two regions to compare")
    ordered = regions.sort_values("start")
    previous_end = -1
    for _, row in ordered.iterrows():
        assert int(row["start"]) > previous_end, \
            f"region {row['start']}–{row['end']} overlaps the previous one"
        previous_end = int(row["end"])


# --------------------------------------------------------------------------- #
# 8. Single-sequence edge cases
# --------------------------------------------------------------------------- #

def test_cdr_length_comparison_works_with_one_sequence(cablys3):
    """Bug: with one sequence the bar reached 1.0 and flattened the reference.

    The plot now switches to markers below eight sequences, but the underlying
    comparison must produce a usable table either way.
    """
    annotation, _ = vc.annotate(cablys3)
    yours, reference = rp.cdr_length_comparison({"cAbLys3": annotation})
    assert len(yours) == 1, "no comparison produced for a single sequence"
    assert len(reference), "the natural-repertoire reference came back empty"

    # The lengths must be the annotation's own, not recomputed differently
    row = yours.iloc[0]
    for region in ("CDR1", "CDR2", "CDR3"):
        assert int(row[region]) == len(annotation[region]["seq"]), \
            f"{region} length disagrees with the annotation"


def test_clustering_at_100_percent_groups_only_identical_cdr3s(cablys3):
    """At a 100% threshold, two different CDR3s must never share a family."""
    other = cablys3.replace("AADSTIYASYYECGHGLSTGGYGYDS",
                            "AADSTIYASYYECGHGLSTGGYGYDW")
    assert other != cablys3, "the fixture sequence changed; update this test"
    seqs = {"a": cablys3, "b": other}
    annotations = {name: vc.annotate(seq)[0] for name, seq in seqs.items()}
    result = vc.cluster_families(seqs, annotations, cutoff=100.0)
    assignment = result["assignment"]
    families = (assignment.set_index("name")["family"].to_dict()
                if hasattr(assignment, "set_index") else dict(assignment))
    assert families["a"] != families["b"], \
        "two different CDR3s were grouped at a 100% identity threshold"


def test_identical_cdr3s_are_drawn_away_from_the_axis():
    """A family of identical CDR3s merges at 100%, which is where the axis is.

    The dendrogram is drawn with identity increasing to the left, so a link at
    distance 0 lands exactly on the spine and the merge that matters most, two
    reads of the same lineage, was the one merge a user could not see. Three
    things are asserted, because any one of them alone would let it come back:
    the axis no longer ends at 0, the zero-height links are drawn as their own
    thick marks, and every sequence that has an identical twin carries a dot
    at 100%. Nothing is moved off 100% to make it visible.
    """
    loops = {"a": "AADRWGSYYRRGEYDY", "b": "AADRWGSYYRRGEYDY",
             "c": "AADRWGSYYRRGEYDY", "d": "AADRWGSFYRRGEYDY",
             "e": "NAKVTRGYSSDWYDY"}
    seqs = {name: "" for name in loops}
    annotations = {name: {"CDR3": {"seq": loop}} for name, loop in loops.items()}
    result = vc.cluster_families(seqs, annotations, cutoff=80.0)
    figure, _dd = vc.plot_family_dendrogram(result)
    try:
        axes = figure.axes[0]
        left, right = axes.get_xlim()
        assert min(left, right) < 0, (
            "the identity axis still ends at 100%, so a link drawn there is "
            "hidden under the spine")

        thick = [line for line in axes.lines
                 if line.get_label() == "_identical link"]
        assert thick, "no zero-distance link is drawn as a mark of its own"
        for line in thick:
            assert set(line.get_xdata()) == {0.0}, \
                "a zero-distance link was moved off 100% to make it visible"
            assert line.get_linewidth() >= 4

        marked = sum(len(collection.get_offsets())
                     for collection in axes.collections
                     if collection.get_label() == "_identical leaf")
        assert marked == 3, (
            f"{marked} sequences marked as having an identical twin, expected "
            f"the three that do")
    finally:
        import matplotlib.pyplot as plt
        plt.close(figure)


def test_a_dendrogram_without_identical_cdr3s_marks_nothing():
    """The marker says something, so it must not be drawn when it is false."""
    loops = {"a": "AADRWGSYYRRGEYDY", "b": "AADRWGSFYRRGEYDY",
             "c": "NAKVTRGYSSDWYDY"}
    seqs = {name: "" for name in loops}
    annotations = {name: {"CDR3": {"seq": loop}} for name, loop in loops.items()}
    result = vc.cluster_families(seqs, annotations, cutoff=80.0)
    figure, _dd = vc.plot_family_dendrogram(result)
    try:
        axes = figure.axes[0]
        marked = sum(len(collection.get_offsets())
                     for collection in axes.collections
                     if collection.get_label() == "_identical leaf")
        assert marked == 0, "sequences marked as identical when none are"
        assert not [line for line in axes.lines
                    if line.get_label() == "_identical link"]
    finally:
        import matplotlib.pyplot as plt
        plt.close(figure)


# --------------------------------------------------------------------------- #
# 9. Input validation
# --------------------------------------------------------------------------- #

def test_the_manual_splits_without_losing_anything():
    """The manual screen shows one section at a time, so a splitter that drops
    a section hides part of the documentation with nothing to see.

    Rendering 1 700 lines on every interaction is slow and nobody reads a
    reference manual from the top, but the price of cutting it up is that a
    silent loss is invisible: the page still looks complete.
    """
    import compute
    import shell

    text = shell.load_manual()
    headings = [l for l in text.split("\n") if l.startswith("## ")]
    sections = compute.manual_sections(text)

    # One per heading, plus the introduction that precedes the first one.
    assert len(sections) == len(headings) + 1, (
        f"{len(headings)} top-level headings in MANUAL.md plus an intro, but "
        f"{len(sections)} sections parsed")
    for section in sections:
        assert section["title"].strip(), "a section came back with no title"
        assert section["body"].strip(), (
            f"section {section['title']!r} came back empty")

    # Compared on non-blank lines: each section is stripped of the blank lines
    # at its edges, which is harmless, while a lost paragraph is not. Counting
    # every line would make the test fail on whitespace and pass on content.
    def substance(body: str) -> int:
        return sum(1 for line in body.split("\n") if line.strip())

    kept = sum(substance(s["body"]) for s in sections)
    total = substance(text) - len(headings)
    assert kept == total, (
        f"{total - kept} non-blank line(s) went missing between MANUAL.md and "
        f"the parsed sections")


@pytest.mark.parametrize("junk", ["", "   ", "BJOUXZ" * 10])
def test_clean_sequence_rejects_junk(junk):
    """Empty input and non-amino-acid letters are refused."""
    with pytest.raises(ValueError):
        vc.clean_sequence(junk)


def test_clean_sequence_strips_punctuation_without_judging_length():
    """It validates the alphabet, not the length.

    ``ACGT`` is four perfectly good amino acids; whether four residues is a
    useful input is a question for the caller, and the app enforces
    ``MIN_LENGTH`` where it matters. Stating this here stops someone later
    "fixing" clean_sequence to reject short peptides and breaking every caller
    that legitimately handles fragments.
    """
    assert vc.clean_sequence("ACGT123!!") == "ACGT"
    assert vc.MIN_LENGTH > 4, "if this changes, the comment above needs revising"


def test_clean_sequence_strips_whitespace_and_case(cablys3):
    messy = "  " + "\n".join(cablys3[i:i + 10].lower()
                             for i in range(0, len(cablys3), 10)) + "  "
    assert vc.clean_sequence(messy) == cablys3


def test_every_project_import_in_app_py_is_guarded():
    """``KeyError: 'generator'`` reached a visitor as a traceback mid-deploy.

    A deploy swaps the files under the running server, and a run that imports
    a module in the middle of the swap gets a ``KeyError``. The guard that
    turns it into "The app is updating" used to wrap only the version check,
    which runs after the imports at the top of `app.py`, so the import that
    actually raised was unprotected. The guard is now a ``try`` around those
    imports; this fails if a module of this project is imported at the top
    level of `app.py` outside it. Project modules are found from the files on
    disk, not listed here.
    """
    import ast

    local = ({p.stem for p in ROOT.glob("*.py")}
             | {p.name for p in ROOT.iterdir()
                if p.is_dir() and (p / "__init__.py").exists()})
    tree = ast.parse((ROOT / "app.py").read_text(encoding="utf-8"))

    def project_imports(nodes):
        for node in nodes:
            if isinstance(node, ast.Import):
                names = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and not node.level:
                names = [node.module or ""]
            else:
                continue
            if any(name.split(".")[0] in local for name in names):
                yield node

    unguarded = [node.lineno for node in project_imports(tree.body)]
    assert not unguarded, (
        f"app.py imports project modules outside the update guard, at lines "
        f"{unguarded}; move them into the try block at the top")

    guards = [node for node in tree.body if isinstance(node, ast.Try)
              and list(project_imports(node.body))]
    assert len(guards) == 1, "expected one try block holding the imports"
    caught = ast.unparse(guards[0].handlers[0].type)
    assert "KeyError" in caught and "ImportError" in caught, \
        f"the import guard catches {caught}, it must catch KeyError and ImportError"


def test_no_cached_function_is_cached_twice():
    """`families_for` carried two `st.cache_data` decorators.

    One of them was `_FIG_CACHE`, copied down from the figure helper above it,
    which caps at 24 entries. The result was correct, so nothing failed: the
    clonal families and their linkage matrix, which is the largest object this
    module caches, were simply stored in two caches instead of one, in a
    container that can have as little as 690 MB. Stacked caches are never
    intentional here, so this looks for them structurally rather than for that
    one function.
    """
    import ast

    offenders = []
    for path in [ROOT / "compute.py", ROOT / "shell.py",
                 *sorted((ROOT / "sections").glob("*.py"))]:
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            cached = [d for d in node.decorator_list
                      if "cache_data" in ast.unparse(d)
                      or "cache_resource" in ast.unparse(d)]
            if len(cached) > 1:
                offenders.append(f"{path.name}:{node.lineno} {node.name}")
    assert not offenders, (
        "these functions carry more than one Streamlit cache decorator, which "
        "stores every result twice: " + ", ".join(offenders))


def _identity_frame(n):
    names = [f"s{i:02d}" for i in range(n)]
    return pd.DataFrame(60.0, index=names, columns=names).where(
        ~pd.DataFrame(False, index=names, columns=names), 100.0)


def test_identity_heatmap_stays_bounded_at_the_sequence_limit():
    """At 50 sequences the identity heatmap took the deployed app down.

    The figure grew by 1.1 inch a sequence and wrote a number in every cell:
    58 x 47 inches and 2500 labels at the app's limit of 50 sequences, about
    110 million pixels at the 200 dpi the app renders at. Rendering it peaked
    at about 4 GB, measured, on a Community Cloud container that can have
    690 MB, so opening Comparison with 50 sequences restarted the server.
    """
    import matplotlib.pyplot as plt

    n = vc.DEFAULTS["max_sequences"]
    fig = vc.plot_identity(_identity_frame(n))
    try:
        assert max(fig.get_size_inches()) <= vc.IDENTITY_FIG_MAX + 1e-9
        ax = fig.axes[0]
        assert not ax.texts, "cells should carry no number past the label limit"
    finally:
        plt.close(fig)


def test_identity_heatmap_keeps_its_numbers_for_small_sets():
    """The cap must not cost the usual case its values."""
    import matplotlib.pyplot as plt

    for n in (5, vc.IDENTITY_LABEL_MAX):
        fig = vc.plot_identity(_identity_frame(n))
        try:
            assert len(fig.axes[0].texts) == n * n
        finally:
            plt.close(fig)


def test_every_figure_helper_is_cached():
    """`png_identity` was the one figure helper without a cache.

    Every rerun of the Comparison family, a slider moved, a checkbox ticked,
    recomputed the pairwise identities and redrew both heatmaps, which at 50
    sequences was also the most expensive figure in the app. Checked
    structurally so the next `png_` helper cannot be added without one.
    """
    import ast

    tree = ast.parse((ROOT / "compute.py").read_text(encoding="utf-8"))
    missing = [node.name for node in tree.body
               if isinstance(node, ast.FunctionDef)
               and node.name.startswith("png_")
               and not any("cache_data" in ast.unparse(d)
                           for d in node.decorator_list)]
    assert not missing, "figure helpers without a cache: " + ", ".join(missing)


def test_profiles_zip_holds_one_png_per_sequence():
    """Above PROFILES_COMBINED_MAX the profiles download is a ZIP.

    One tall figure of 50 panels took 516 MB to render, measured, on a server
    that can have 690 MB. The ZIP must carry every sequence, once, under a
    file name that survives odd characters in the sequence name.
    """
    import io
    import zipfile

    import compute

    frame = ("QVQLQESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKG"
             "RFTISRDNAKNTVYLQMNSLKPEDTAVYYCAADRGYSSSWYD{}WGQGTQVTVSS")
    seqs = {"Nb 1": frame.format("Y"), "Nb/2": frame.format("F"),
            "Nb:3": frame.format("W")}
    data = compute.profiles_zip(seqs, {}, 7)
    with zipfile.ZipFile(io.BytesIO(data)) as zf:
        names = zf.namelist()
        assert len(names) == len(set(names)) == 3
        assert all(n.startswith("profiles/") and n.endswith(".png") for n in names)
        assert all(zf.read(n)[:8] == b"\x89PNG\r\n\x1a\n" for n in names)
    assert compute.PROFILES_COMBINED_MAX < vc.DEFAULTS["max_sequences"]


def test_the_two_cdr3_identity_definitions_note_is_true():
    """The app says the Alignment and Clonal families tabs define CDR3
    identity differently, and shows one pair where they disagree.

    `pairwise_identity` divides by the alignment length, `pairwise_scores` by
    the longer CDR3, with slightly different gap penalties. The note claims
    they agree when one CDR3 lies within the other and differ when each
    overhangs the other; if a change to either function made the example agree,
    the note would show two equal numbers under a sentence saying they differ.
    """
    import compute

    a, b = compute.CDR3_IDENTITY_EXAMPLE
    assert vc.pairwise_identity(a, b) != vc.pairwise_scores(a, b)[0]

    contained = [("ARDGYSSSWYDY", "ARDGYSSWYDY"),      # internal deletion
                 ("AAGRWYTSGDYDY", "AAGRWYTSGDY")]     # truncated end
    for x, y in contained:
        assert vc.pairwise_identity(x, y) == vc.pairwise_scores(x, y)[0]


def test_both_extinction_coefficients_reach_the_a280_factor():
    """Sequence analysis gave only the reduced extinction coefficient.

    Batch & QC offered both, cystines formed and all reduced, and defaulted to
    the cystine value; the Properties table showed the reduced one and the
    A280 factor derived from it, so the two screens could convert the same
    A280 with different coefficients and nothing said so. ``characterize`` now
    returns the cystine A280 factor beside the reduced one, both from the same
    average mass.
    """
    vhh = ("QVQLQESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKG"
           "RFTISRDNAKNTVYLQMNSLKPEDTAVYYCAADRGYSSSWYDYWGQGTQVTVSS")
    props = vc.characterize("vhh", vhh)
    assert props["n_Cys"] == 2
    assert props["ext_coeff_cystines"] > props["ext_coeff_reduced"]
    assert props["A280_0.1pct_cystines"] == pytest.approx(
        props["ext_coeff_cystines"] / props["mw_da"], abs=1e-3)
    assert props["A280_0.1pct"] == pytest.approx(
        props["ext_coeff_reduced"] / props["mw_da"], abs=1e-3)
    assert props["A280_0.1pct_cystines"] > props["A280_0.1pct"]

    no_cys = vc.characterize("no_cys", vhh.replace("C", "S"))
    assert no_cys["ext_coeff_cystines"] == no_cys["ext_coeff_reduced"]
    assert no_cys["A280_0.1pct_cystines"] == no_cys["A280_0.1pct"]


def test_the_molar_mass_keeps_two_decimals_in_dalton():
    """The Properties table rounded the mass to 10 Da, as kDa with 2 decimals.

    ``mw_da`` carries the average mass to 0.01 Da, which is what the table and
    the PDF report now show.
    """
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    seq = "QVQLQESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKG"
    props = vc.characterize("x", seq)
    assert props["mw_da"] == round(ProteinAnalysis(seq).molecular_weight(), 2)
    assert props["mw_da"] != props["mw_kda"] * 1000


def test_properties_table_shows_two_decimals():
    """pI and the net charge read 8.620000 and 1.480000 in the Properties table.

    A second ``Styler.format`` with a dict reset every other column to pandas'
    six-decimal default. The table now formats in one call: two decimals by
    default, integers for the extinction coefficients, three decimals for the
    A280 factors, and no thousands separator.
    """
    from sections.analysis import properties_styler
    seq = ("QVQLQESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKG"
           "RFTISRDNAKNTVYLQMNSLKPEDTAVYYCAADRGYSSSWYDYWGQGTQVTVSS")
    cols = ["name", "mw_da", "pI", "net_charge", "gravy", "instability_index",
            "ext_coeff_cystines", "ext_coeff_reduced", "A280_0.1pct"]
    frame = pd.DataFrame([vc.characterize("vhh", seq)])[cols]
    body = properties_styler(frame)._translate(True, True)["body"][0]
    shown = {cols[i]: cell["display_value"]
             for i, cell in enumerate(c for c in body if c.get("type") == "td")}
    for col in ("pI", "net_charge", "gravy", "instability_index", "mw_da"):
        assert re.fullmatch(r"-?\d+\.\d{2}", shown[col]), (col, shown[col])
    assert re.fullmatch(r"\d+", shown["ext_coeff_cystines"])
    assert re.fullmatch(r"\d\.\d{3}", shown["A280_0.1pct"])
    assert "," not in "".join(shown.values())


# --------------------------------------------------------------------------- #
# The November 2026 independent audit. Each of these was a claim the app made
# to its user that the code next to it did not support.
# --------------------------------------------------------------------------- #

def test_the_rare_codon_caption_counts_the_tRNAs_it_promises():
    """The Reference screen said all eight rare codons name a limiting tRNA.

    CGA and CGG carry ``"trna": None``, so two rows of the table showed an
    empty tRNA column under a caption asserting every row had one. The caption
    now says six, and this test fails if the table and the sentence drift
    apart again, in either direction.
    """
    named = [c for c, info in cdn.RARE_CODONS.items() if info["trna"]]
    unnamed = [c for c, info in cdn.RARE_CODONS.items() if not info["trna"]]
    assert len(cdn.RARE_CODONS) == 8
    assert len(named) == 6
    assert sorted(unnamed) == ["CGA", "CGG"]

    source = (ROOT / "sections" / "reference.py").read_text(encoding="utf-8")
    assert "Six of them carry the name of the tRNA" in source
    manual = (ROOT / "MANUAL.md").read_text(encoding="utf-8")
    assert "Six of them carry the" in manual


def test_the_cai_never_claims_the_sharp_and_li_reference_set():
    """``cai`` was documented as Sharp & Li, over a whole-organism table.

    Sharp & Li define the index against highly expressed genes. The shipped
    table is Kazusa's whole-organism one, so the arithmetic is theirs and the
    reference set is not. Every place that names the index has to say so, and
    the reverse-translation comment must stop claiming a highly-expressed set
    it never used.
    """
    doc = cdn.cai.__doc__
    assert "whole-genome reference set" in doc
    assert "highly expressed" in doc

    caption = (ROOT / "sections" / "genes.py").read_text(encoding="utf-8")
    assert "not against a reference set of highly expressed" in caption

    core = (ROOT / "vhh_core.py").read_text(encoding="utf-8")
    block = core[core.index("# Relative synonymous codon usage"):
                 core.index("ECOLI_CODONS = {")]
    assert "whole-organism table" in block
    # The claim that started it survives only as the note saying it used to be
    # there and was wrong, in quotation marks.
    assert block.count("highly expressed") == 1
    assert '"highly expressed genes", which contradicted' in block


def test_the_bench_screen_prefills_no_extinction_coefficient_or_mass():
    """28000 /M/cm and 14000 Da were prefilled, with no source.

    Typing an A280 with no sequence loaded produced an mg/mL indistinguishable
    from one computed from a real sequence. The fields are empty now, and the
    three views refuse to compute until both are given.
    """
    source = (ROOT / "sections" / "bench.py").read_text(encoding="utf-8")
    assert "28000" not in source
    assert "14000.0" not in source
    # Each of the views that needs them has to stop, not assume. The counts
    # rose with "Couple two proteins", which asks for two molar masses and
    # neither of them from a default: A comes from the sequence picked above
    # when there is one, B is always typed, and the view refuses until it has
    # both. An invented mass there would have set the volume of B to add,
    # which is the one number that view exists to give. "Convert" raised them
    # again: it reads a molar mass only when the conversion crosses between a
    # mass and a molarity, and refuses rather than assuming one, because
    # without a mass the two are not related at all.
    assert source.count("from a sequence, or type it") == 8
    assert source.lower().count("nothing is assumed for you") == 5


def test_the_concentration_is_labelled_derived_not_measured():
    """mg/mL and uM rested on a predicted extinction coefficient, unlabelled.

    The A280 is the measurement; the concentration is Beer-Lambert run on it
    with a ProtParam prediction, so the metric labels and the caption have to
    say which of the two the user is looking at.
    """
    source = (ROOT / "sections" / "bench.py").read_text(encoding="utf-8")
    assert '"mg/mL (derived)"' in source
    assert '"Molar (derived)"' in source
    assert "**Derived, not measured.**" in source
    assert "predicted from the sequence by " in source


def test_the_cystine_gap_is_125_per_disulfide_not_about_one_percent():
    """The help text said the two extinction coefficients differ by about 1%.

    True for a VHH with the single canonical disulfide, wrong by a factor of
    six for a cysteine-rich protein: the gap is a fixed 125 /M/cm per pair, so
    the relative gap falls as the rest of the coefficient grows. Measured over
    the shipped library it runs from 0.0% to 6.6%.
    """
    for seq, pairs in [("CCWY", 1), ("CCCCWY", 2), ("WY", 0)]:
        props = vc.characterize("x", seq)
        gap = props["ext_coeff_cystines"] - props["ext_coeff_reduced"]
        assert gap == 125 * pairs, (seq, gap)

    table, _warnings = lib.load_library()
    entries = [e for e in table.to_dict("records") if e["protein"]]
    gaps = []
    for entry in entries:
        props = vc.characterize(entry["name"], entry["protein"])
        gaps.append(100.0 * (props["ext_coeff_cystines"]
                             - props["ext_coeff_reduced"])
                    / props["ext_coeff_reduced"])
    assert max(gaps) > 6.0, max(gaps)

    source = (ROOT / "sections" / "bench.py").read_text(encoding="utf-8")
    assert "differ by about 1%" not in source
    assert "adds exactly 125 /M/cm" in source


def test_the_chou_fasman_lysine_matches_its_own_citation():
    """The lysine helix propensity read 114 against a citation giving 1.16.

    Expasy ProtScale, the MATLAB Bioinformatics Toolbox and the Chou-Fasman
    teaching tables all publish 1.16 citing Adv. Enzymol. 47:45-148 (1978);
    only one web table gives 114. Every other value in the pair table agrees
    across all of them.
    """
    assert vc.CHOU_FASMAN["K"] == (116, 74)
    assert len(vc.CHOU_FASMAN) == 20
    assert all(isinstance(v, tuple) and len(v) == 2
               for v in vc.CHOU_FASMAN.values())


def test_the_analysis_tab_count_in_the_manual_matches_the_code():
    """The manual said fifteen views; the code built fourteen.

    The families are the single source of truth for how many there are, so
    the manual is checked against them rather than against a second list.

    The count itself is deliberately not written here either. It was, as
    `assert view_count() == 14`, which made this test a third place holding
    the number: adding a view meant editing the code, the manual and this
    line, and the test that existed to catch a stale number needed updating
    by hand every time the number legitimately changed. Now it reads the
    count, spells it, and checks the manual says that and no other.
    """
    from sections.analysis import view_count
    manual = (ROOT / "MANUAL.md").read_text(encoding="utf-8")
    words = {12: "twelve", 13: "thirteen", 14: "fourteen", 15: "fifteen",
             16: "sixteen", 17: "seventeen", 18: "eighteen",
             19: "nineteen", 20: "twenty"}
    count = view_count()
    assert count in words, \
        f"{count} views, and this test cannot spell that; add the word"
    assert f"{words[count]} different views" in manual, \
        f"the analysis builds {count} views and MANUAL.md says otherwise"
    for number, word in words.items():
        if number != count:
            assert f"{word} different views" not in manual


def test_no_constant_claims_a_source_the_repository_cannot_show():
    """Three constants cited sources that could not be confirmed.

    They are kept, because the values are standard and the arithmetic around
    them is shown both ways, but the citation now says what was and was not
    checked. This test is here so the hedge is not quietly deleted later.
    """
    bench_src = (ROOT / "bench.py").read_text(encoding="utf-8")
    # The name survives once, inside the note saying it was never confirmed.
    assert bench_src.count("Day's relation") == 1
    assert 'carried here as "Day\'s relation"' in bench_src
    assert "has not been confirmed against any primary source" in bench_src

    ref_src = (ROOT / "reference.py").read_text(encoding="utf-8")
    assert "that edition has not been consulted" in ref_src

    manual = (ROOT / "MANUAL.md").read_text(encoding="utf-8")
    assert manual.count("Day's relation") == 1
    assert 'called it "Day\'s relation"' in manual
    assert "the standard filamentous-phage relation" in manual


# --------------------------------------------------------------------------- #
# The second independent audit, November 2026. Every one of these was a claim
# the app or the manual made that the code or the data beside it did not
# support. Three of them were about who to credit, which is the kind of defect
# no amount of testing the arithmetic would have found.
# --------------------------------------------------------------------------- #

def _text(*parts) -> str:
    return (ROOT.joinpath(*parts)).read_text(encoding="utf-8")


def test_the_training_set_size_is_the_papers_and_not_a_row_count():
    """141 474 was presented as the size of Harvey et al.'s training set.

    It is the number of rows in the two pool files they released, 69 702 plus
    71 772. Their paper reports 65 147 unique low-polyreactivity and 69 155
    unique high-polyreactivity sequences, carrying 51 308 and 59 623 distinct
    CDR sets, and the CDR sets are what the model was fitted on. The row count
    is still the right denominator for the anchor measurements, which were run
    over every row, and the two must not be confused again.
    """
    screen = _analysis_source()
    manual = _text("MANUAL.md")
    for source in (screen, manual):
        assert "65 147" in source and "69 155" in source
        assert "51 308" in source and "59 623" in source
    # The row count may only appear where it is the right denominator.
    assert "fitted by its authors on 141 474" not in screen
    assert "trained\non 141 474" not in manual


def test_the_anchor_denominator_is_every_row_with_no_filter():
    """141 204 appeared three times, and named a filter nothing applies.

    `tools/polyreactivity/build.py` iterates every row of both pool files and
    applies no annotation filter, so the acceptance rate it reports is over all
    141 474 of them. A denominator that is neither the file's nor the paper's
    makes both percentages beside it mean nothing.
    """
    build = _text("tools", "polyreactivity", "build.py")
    assert "141 474" in build
    # The wrong figure survives only where the comment says it was wrong, which
    # is this project's way of keeping a correction from being re-made.
    assert _text("specificity.py").count("141 204") == 1
    assert "said 141 204" in _text("specificity.py")
    for source in (_analysis_source(), _text("MANUAL.md")):
        assert "141 204" not in source
    assert "with no filter\n# applied" in _text("specificity.py")


def test_no_threshold_is_credited_to_the_model_authors():
    """The 90th-percentile flag was called the authors' own default, in three
    places.

    Harvey et al. give no score cutoff and no percentile anywhere in the paper,
    and their released code carries none either. The value is this app's and is
    classified a convention; what was wrong was the credit, which is the one
    kind of error this project calls worse than no reference at all.
    """
    assert sp.FLAG_PERCENTILE == 90.0
    # Once each, inside the sentence saying the credit was wrong.
    assert _text("specificity.py").lower().count("their own default") == 1
    assert 'called it "their own default"' in _text("specificity.py")
    for source in (_text("provenance.py"), _text("MANUAL.md")):
        assert "their own default" not in source.lower()
    for source in (_text("specificity.py"), _text("provenance.py"),
                   _text("MANUAL.md")):
        assert "default of the model's authors" not in source
    entry = next(e for e in pv.entries() if e.key == "polyreactivity_flag")
    assert entry.basis == "convention"
    assert "This app's own convention" in entry.source


def test_the_cdr_bounds_are_measured_from_the_snapshot_not_typed():
    """The anchor length limits contradicted the file they claimed to measure.

    They were 4 to 19, 6 to 14 and 3 to 64, said to be the observed range of
    the solved single domains. The snapshot holds a 20-residue CDR1 and CDR2
    lengths of 15 and 19, so the limits refused lengths their own stated source
    contains. They are derived from the file now, so they cannot drift from it
    again, and refreshing the snapshot moves them.
    """
    bounds = sp.observed_cdr_bounds()
    frame = sabdab.load_index()
    frame = frame[frame["type"] == "SD-H"]
    for column in ("cdr1", "cdr2", "cdr3"):
        lengths = [len(v) for v in frame[column].astype(str) if len(v)]
        assert bounds[column.upper()] == (min(lengths), max(lengths))
    # The specific lengths that used to be refused.
    assert bounds["CDR1"][1] >= 20
    assert bounds["CDR2"][1] >= 19
    # A missing annotation is not a zero-length CDR.
    assert bounds["CDR2"][0] > 0
    assert "4, 19" not in _text("specificity.py")


def test_the_manual_does_not_cap_the_snapshot_cdr1_at_seventeen():
    """MANUAL said the longest CDR1 in the snapshot was seventeen residues.

    Eleven heavy-chain single domains carry a CDR1 longer than twelve, at 13,
    14, 15, 17, 19 and 20 residues. The figure is read from the file here so a
    sentence cannot outlive the data again.
    """
    frame = sabdab.load_index()
    frame = frame[frame["type"] == "SD-H"]
    long_cdr1 = sorted(len(v) for v in frame["cdr1"].astype(str) if len(v) > 12)
    assert len(long_cdr1) == 11 and max(long_cdr1) == 20
    manual = _text("MANUAL.md")
    assert "up to seventeen" not in manual
    assert "1 381 solved" in manual


def test_the_two_database_dates_are_not_read_as_one():
    """A download date and a database's newest entry are different facts.

    The PLAbDab-nano export was fetched in November 2026 and carries nothing
    published after April 2024; the build script called it "the April 2024
    download" throughout, which reads as the day it was fetched. The TNP
    threshold label is the same shape of mistake in the other module: "July
    2025" dates the newest clinical-stage entry behind the thresholds, not a
    calibration anybody performed.
    """
    build = _text("tools", "plabdab", "build_matrix.py")
    assert build.count("April 2024 download") == 1      # only the note saying so
    assert "downloaded on 2026-11-16" in build
    meta = json.loads(_text("data", "vhh_position_meta.json"))
    assert meta["provenance"]["downloaded"] == "2026-11-16"
    assert meta["provenance"]["latest_entry"] == "2024-04-10"

    assert "not the day anybody recalculated them" in _text("tnp.py")
    manual = _text("MANUAL.md")
    assert manual.count("sequences available in July 2025") == 1
    assert 'read it as "the 36' in manual


def test_the_worst_rank_is_not_zero():
    """"100 is the best and 0 the worst" promised a floor nothing reaches.

    `rank(pct=True)` divides by the number of sequences, so the bottom cell is
    100/n: 12.5 for eight sequences and 50.0 for two.
    """
    import ranking as rk
    table = pd.DataFrame({
        "name": list("abcdefgh"),
        "liability_score": [1, 2, 3, 4, 5, 6, 7, 8],
    })
    ranks = rk.within_set_ranks(table, ["liability_score"])
    assert ranks["liability_score"].min() == pytest.approx(12.5)
    assert ranks["liability_score"].max() == pytest.approx(100.0)
    assert _text("ranking.py").count("0 the worst") == 1
    assert 'said "0 the worst"' in _text("ranking.py")


def test_no_metric_promises_a_red_band_below_its_own_floor():
    """PPC and PNC were described as red below 0.00, which cannot happen.

    They are patch scores bounded below by zero whose clinical range starts at
    zero. The guideline table now derives the red column from a declared floor
    rather than from the shape of the amber bands, which happened to agree for
    these two and said nothing about why.
    """
    import tnp
    table = tnp.metric_table().set_index("Metric")
    for key in ("ppc", "pnc"):
        spec = tnp.METRICS[key]
        assert spec["floor"] == 0.00
        assert table.loc[spec["label"], "Red"].startswith("above")
        assert tnp.flag(key, -1.0) != "red"
    # A metric with a real lower band keeps it.
    assert table.loc[tnp.METRICS["cdr3_length"]["label"], "Red"].startswith(
        "below")
    assert tnp.flag("cdr3_length", 3) == "red"


def test_the_peptide_reference_credits_the_paper_it_cites():
    """The PS19-6L row credited Dedisch et al. for a paper by other people.

    The article at 10.1039/d5ra06185g is Retnadhas, Hegg and Ducat, RSC Adv
    15:41115-41128 (2025). The volume, first page, year and DOI were right and
    only the authors were wrong, which is the kind of error that survives a
    DOI check.
    """
    csv = _text("data", "specificity", "plastic_binding_peptides.csv")
    assert "Dedisch" not in csv
    assert "Retnadhas, Hegg and Ducat" in csv
    assert "10.1039/d5ra06185g" in csv


def test_the_manuscript_cites_every_method_it_ships():
    """`paper.md` cited neither TNP nor SAbDab, and the app ships both.

    Also the property the previous round checked: every key cited exists, and
    every entry is cited.
    """
    paper = _text("paper", "paper.md")
    bib = _text("paper", "paper.bib")
    cited = set(re.findall(r"@([A-Za-z][A-Za-z0-9_-]*)", paper))
    defined = set(re.findall(r"@article\{([^,]+),", bib))
    assert cited == defined, (cited ^ defined)
    assert {"gordon2026", "schneider2022"} <= cited


def test_the_provenance_scan_sees_past_module_level():
    """A constant inside a function was invisible to the completeness test.

    Which is where the CDR length limits were sitting while they contradicted
    their own stated source. The scan reports numeric default arguments and
    upper-case names assigned in a body as well as module-level assignments,
    and anything it finds has to be registered, declared harmless, or admitted
    as not yet classified.

    The widening did its work twice over: it found seventeen scientific
    defaults, and the fix for them was to promote each to a module constant,
    which is why the scan now finds most of them at module level again. The
    assertions below are therefore about the mechanism, with a default
    argument that is still a default argument to prove it still looks there.
    """
    found = pv.scan_module("vhh_core")
    # A numeric default argument is still reported, by name.
    assert "weakest_windows(n)" in found
    # The promoted constants are seen at module level.
    for constant in ("CHOU_FASMAN", "CHOU_FASMAN_WINDOW", "MAX_HOMOPOLYMER",
                     "FAMILY_IDENTITY_CUTOFF", "OPTIMISER_GC_BAND"):
        assert constant in found, constant
    # A default that now refers to a constant is not a literal any more, so it
    # is not reported twice under two names.
    assert "chou_fasman_profile(window)" not in found
    assert "cluster_families(cutoff)" not in found
    # Private helpers are not public surface.
    assert not [key for key in found if key.startswith("_")]
    assert not pv.unclassified(_required_modules_for_test())


def _required_modules_for_test():
    import app
    return [name for name in app.REQUIRED_MODULES
            if not name.startswith("sections.")]


def test_every_working_convention_is_on_the_register_with_its_standing():
    """Seventeen scientific defaults were literals in a function signature.

    The register names a value by its import path, so a default argument could
    not be registered at all: the fix was to promote each to a module constant
    and point the signature at it. This checks the value the app uses is the
    value the register resolves, for each of them, and that none claims to be
    a measurement.
    """
    promoted = {
        "family_identity_cutoff": 80.0,
        "apr_min_length": 3,
        "weakest_window_width": 7,
        "chou_fasman_window": 5,
        "max_homopolymer": 6,
        "optimiser_gc_band": (0.40, 0.60),
        "close_contact": 5.0,
        "mass_match_tolerance": 2.0,
        "min_anneal": 15,
        "occupancy_threshold": 0.5,
        "mott_cutoff": 0.05,
        "kmer_k": 3,
    }
    by_key = {entry.key: entry for entry in pv.entries()}
    for key, expected in promoted.items():
        entry = by_key[key]
        assert pv.resolve(entry) == expected, key
        assert entry.basis in ("convention", "published"), (key, entry.basis)
        assert entry.source.strip(), key
    # Nothing here was promoted to a measurement on the way.
    assert not [k for k in promoted
                if by_key[k].basis in ("measured", "observed here")]


def test_the_signatures_read_the_constants_rather_than_repeating_them():
    """A promoted constant is only worth it if the function actually uses it.

    Writing the constant and leaving the literal in the signature would give
    the register a number the app does not use, which is the one thing the
    page promises cannot happen.
    """
    import inspect
    import af3
    import bench
    import cloning
    import generator
    import sanger
    import specificity as spec

    assert (inspect.signature(vc.cluster_families).parameters["cutoff"].default
            is vc.FAMILY_IDENTITY_CUTOFF)
    assert (inspect.signature(vc.chou_fasman_profile).parameters["window"]
            .default is vc.CHOU_FASMAN_WINDOW)
    assert (inspect.signature(vc.reverse_translate)
            .parameters["max_homopolymer"].default is vc.MAX_HOMOPOLYMER)
    assert (inspect.signature(af3.interface_pae).parameters["close"].default
            is af3.CLOSE_CONTACT_ANGSTROM)
    assert (inspect.signature(bench.mass_check).parameters["tolerance_da"]
            .default is bench.MASS_MATCH_TOLERANCE_DA)
    assert (inspect.signature(cloning.simulate_pcr).parameters["min_anneal"]
            .default is cloning.MIN_ANNEAL_BASES)
    assert (inspect.signature(generator.generate)
            .parameters["occupancy_threshold"].default
            is generator.OCCUPANCY_THRESHOLD)
    assert (inspect.signature(sanger.mott_trim).parameters["cutoff"].default
            is sanger.MOTT_CUTOFF)
    assert (inspect.signature(spec.cdrs_to_kmer).parameters["k"].default
            is spec.KMER_K)


def test_the_homopolymer_rule_is_written_once():
    """Two modules enforced the same run length with two copies of 6.

    `codons.suggest_gc_fix` scores the risk on an existing gene and
    `vhh_core.reverse_translate` avoids it in a designed one. One rule, so one
    constant, and the designed and the diagnosed gene cannot drift apart.
    """
    import inspect
    assert (inspect.signature(cdn.suggest_gc_fix)
            .parameters["max_homopolymer"].default is vc.MAX_HOMOPOLYMER)
    source = (ROOT / "codons.py").read_text(encoding="utf-8")
    assert "max_homopolymer: int = 6" not in source


def test_the_two_gc_bands_are_not_confused_for_each_other():
    """They look alike and answer different questions.

    `codons.GC_LOW, GC_HIGH` is the band a local stretch is called extreme
    against. `vhh_core.OPTIMISER_GC_BAND` is where the optimiser puts a whole
    gene. An earlier plan to collapse them into one was wrong, and the
    register says why for anybody tempted again.
    """
    assert (cdn.GC_LOW, cdn.GC_HIGH) == (0.30, 0.70)
    assert vc.OPTIMISER_GC_BAND == (0.40, 0.60)
    assert vc.OPTIMISER_GC_BAND != (cdn.GC_LOW, cdn.GC_HIGH)
    entry = next(e for e in pv.entries() if e.key == "optimiser_gc_band")
    assert "whole gene should sit" in entry.source


def test_only_one_definition_of_a_pipettable_volume():
    """`cloning.ligation_plan` briefly carried its own, at 1 uL.

    `bench.PIPETTE_MINIMUM_UL` is 2. Two definitions of what a hand can
    pipette, in two modules, disagreeing by a factor of two, is the quiet
    kind of duplication this project has been bitten by twice before: a
    second list of modules beside REQUIRED_MODULES, and a Dockerfile naming
    the files to copy.
    """
    import bench
    import cloning
    import plates

    sources = {
        "cloning.py": (ROOT / "cloning.py").read_text(encoding="utf-8"),
        "plates.py": (ROOT / "plates.py").read_text(encoding="utf-8"),
    }
    for name, text in sources.items():
        assert "PIPETTE_MINIMUM_UL" in text, \
            f"{name} should take the minimum from bench rather than inventing one"

    # And they agree at run time, which is what the user sees.
    assert plates.PIPETTE_MINIMUM_UL == bench.PIPETTE_MINIMUM_UL
    plan = cloning.ligation_plan(50, 5000, 500, 20.0, 3.0)
    assert any(f"{bench.PIPETTE_MINIMUM_UL:.0f}" in note
               for note in plan["notes"]), \
        "the ligation warning quotes a minimum that is not bench's"


# --------------------------------------------------------------------------- #
# The third independent audit, November 2026, over the Plates section, the new
# bench arithmetic and the multi-domain work. Two of these were about a number
# leaving the laboratory on a physical object, which is the kind of defect a
# screen can hide and a printer cannot.
# --------------------------------------------------------------------------- #

def test_a_measured_concentration_is_not_labelled_as_derived():
    """The tube label marked every concentration as derived from an A280.

    `batch_sheet` already filed a BCA or Bradford figure in the measured
    block, but `label_lines` appended the asterisk unconditionally and the
    screen attached the footnote whenever there was a concentration at all. A
    tube left the laboratory carrying a provenance it did not have, and
    calling a measurement derived is the same failure as the reverse.
    """
    import bench as bn
    seq = ("DVQLQASGGGSVQAGGSLRLSCAASGYTIGPYCMGWFRQAPGKEREGVAAINMGGGITYYADS"
           "VKGRFTISQDNAKNTVYLLMNSLEPEDTAIYYCAADSTIYASYYECGHGLSTGGYGYDSWGQG"
           "TQVTVSS")
    props = vc.characterize("x", seq)

    measured = bn.batch_sheet("x", seq, props, fields={"lot": "L-1"},
                              measured={"mg_per_ml": 2.345,
                                        "method": "BCA (Pierce)"})
    assert measured["concentration_basis"] == "measured"
    assert measured["concentration_method"] == "BCA (Pierce)"
    assert not [line for line in bn.label_lines(measured) if "*" in line]

    derived = bn.batch_sheet("x", seq, props, fields={"lot": "L-2"},
                             measured={"a280": 0.5})
    assert derived["concentration_basis"] == "derived"
    assert [line for line in bn.label_lines(derived) if line.endswith("*")]

    none = bn.batch_sheet("x", seq, props, fields={"lot": "L-3"}, measured={})
    assert none["concentration_basis"] is None

    # The footnote on the printed sheet follows the basis, not the presence
    # of a number.
    screen = (ROOT / "sections" / "bench.py").read_text(encoding="utf-8")
    assert 'if sheet.get("concentration_basis")' in screen


def test_a_round_counted_at_zero_is_a_result_not_a_missing_count():
    """A plus plate counted at zero vanished from the campaign's derived block.

    `panning_enrichment` returns 0.0 for it, and the filter tested the float
    for truth, so the round was indistinguishable from one nobody counted:
    the "last against first" comparison quietly started from the round after
    it. A campaign whose first round yields nothing is exactly the one whose
    first round you want on the sheet.
    """
    import bench as bn
    rounds = [{"round": "R1", "plus_colonies": 0, "minus_colonies": 50},
              {"round": "R2", "plus_colonies": 100, "minus_colonies": 50},
              {"round": "R3", "plus_colonies": 400, "minus_colonies": 50}]
    sheet = bn.campaign_sheet(rounds)

    labels = [label for label, _value in sheet["derived"]]
    assert "R1, enrichment" in labels
    assert dict(sheet["derived"])["R1, enrichment"] == "0"
    # The ratio still cannot divide by zero, and says which rounds it used.
    assert "R3 against R2" in labels
    prose = " ".join(sheet["derivation_notes"])
    assert "R1 returned no colony" in prose
    assert "not a missing count" in prose

    # Every round with a zero: no comparison at all, and a note saying why.
    none = bn.campaign_sheet(rounds[:1] + [
        {"round": "R2", "plus_colonies": 0, "minus_colonies": 50}])
    assert not [l for l, _v in none["derived"] if " against " in l]
    assert "No two rounds enriched" in " ".join(none["derivation_notes"])


def test_every_round_reaches_the_report_counted_or_not():
    """An uncounted round was kept in the data and rendered nowhere.

    Neither block could show it, so it appeared in neither the screen nor the
    PDF, while MANUAL promised that a round that happened is part of the
    record. Its per-round note, including the advice to count a less diluted
    minus plate, was computed and thrown away.
    """
    import bench as bn
    sheet = bn.campaign_sheet([
        {"round": "R1", "plus_colonies": 120, "minus_colonies": 95},
        {"round": "R2"},
    ])
    assert len(sheet["rounds"]) == 2
    assert sheet["rounds"][1]["enrichment"] is None
    # Rendered, not merely retained.
    for source in ((ROOT / "sections" / "phage.py").read_text(encoding="utf-8"),
                   (ROOT / "bench.py").read_text(encoding="utf-8")):
        assert "Every round" in source


def test_the_plate_count_counts_what_the_placement_spends():
    """The warning divided wells by wells while the layout spends columns.

    Under one group per line a group occupies a whole column however few
    wells it fills, so 30 groups on a plate offering 12 columns needs three
    plates and the well arithmetic said two.
    """
    import plates as pl
    out = pl.plate_layout(samples=[f"S{i}" for i in range(1, 16)], controls=[],
                          plate=96, dilution_points=5, replicates=2)
    warning = " ".join(out["warnings"])
    assert "over 3 plates" in warning
    assert "30 groups" in warning


def test_the_per_domain_table_says_what_it_is_computed_on():
    """A single-domain VHH reported a domain mass 913 Da under the chain's.

    The regex scanner places the N-terminal boundary by convention, so the
    first residues of a plain VHH fall outside the domain and every value in
    the per-domain table is then computed on a truncated sequence. The old
    warning said to read the linker length as approximate and said nothing
    about mass or pI, while Batch and QC compares a measured mass inside 2 Da.

    `method="regex"` is pinned, and that is the point of the test rather than
    a detail of it. The first version of this test did not pin it and asserted
    the gap unconditionally, so it passed on a machine without HMMER and
    failed in CI, where ANARCI runs and places the boundary exactly: there the
    domain is the chain and the difference is 0.00 Da. A test of a fallback
    has to name the fallback, and the companion test below pins the other
    path to make the pair say which annotator each claim belongs to.
    """
    import constructs as cs
    seq = ("DVQLQASGGGSVQAGGSLRLSCAASGYTIGPYCMGWFRQAPGKEREGVAAINMGGGITYYADS"
           "VKGRFTISQDNAKNTVYLLMNSLEPEDTAIYYCAADSTIYASYYECGHGLSTGGYGYDSWGQG"
           "TQVTVSS")
    out = cs.dissect_construct(seq, name="cAbLys3", method="regex")

    chain = float(out["properties"]["mw_da"].iloc[0])
    domain = float(out["per_vhh"]["mw_da"].sum())
    assert chain - domain > 500          # the gap is real, about 913 Da here

    prose = " ".join(out["warnings"])
    assert "computed on the delimited domain" in prose
    assert "inside 2 Da" in prose
    assert f"{chain:.1f} Da" in prose and f"{domain:.1f} Da" in prose


@needs_anarci
def test_an_exactly_bounded_domain_raises_no_mass_warning():
    """The other half of the claim above: with ANARCI there is no gap to warn
    about.

    ANARCI places both boundaries from the numbering, so a plain single-domain
    VHH is covered end to end, nothing falls outside, and the warning does not
    fire at all. The warning is gated on residues actually sitting outside a
    domain rather than on the annotator, which is why the same code is right in
    both environments; this pins that it stays right in the one where the
    boundaries are exact.
    """
    import constructs as cs
    seq = ("DVQLQASGGGSVQAGGSLRLSCAASGYTIGPYCMGWFRQAPGKEREGVAAINMGGGITYYADS"
           "VKGRFTISQDNAKNTVYLLMNSLEPEDTAIYYCAADSTIYASYYECGHGLSTGGYGYDSWGQG"
           "TQVTVSS")
    out = cs.dissect_construct(seq, name="cAbLys3", method="anarci")

    assert out["bounds_quality"] == "exact"
    chain = float(out["properties"]["mw_da"].iloc[0])
    domain = float(out["per_vhh"]["mw_da"].sum())
    assert chain == pytest.approx(domain)
    assert not [w for w in out["warnings"]
                if "computed on the delimited domain" in w]


def test_overlapping_domains_are_refused_as_coordinates():
    """Segment positions assumed the domains partition the chain.

    They are built by walking the pieces end to end, so an overlap pushes
    every later segment past the end of the sequence and the protease filter
    then files sites under the wrong segment. The regex scanner cannot
    overlap; ANARCI has not been checked for it, so this is a guard.
    """
    import constructs as cs
    seq = ("DVQLQASGGGSVQAGGSLRLSCAASGYTIGPYCMGWFRQAPGKEREGVAAINMGGGITYYADS"
           "VKGRFTISQDNAKNTVYLLMNSLEPEDTAIYYCAADSTIYASYYECGHGLSTGGYGYDSWGQG"
           "TQVTVSS")
    clean = cs.dissect_construct(seq, name="ok", method="regex")
    assert clean["coordinates_consistent"] is True
    assert not [w for w in clean["warnings"] if "overlap" in w]


def test_the_two_base_pair_mass_conventions_are_both_named():
    """The app computes at 617.9 and NEB's calculators at 650.

    The insert mass is the same either way, because the mass per base pair
    cancels in the ratio; the picomoles differ by about 5%. Saying so is what
    stops somebody finding the 5% and distrusting one of the two tools.
    """
    import cloning as cl
    assert cl.NEB_BASE_PAIR_MASS == 650.0
    assert 617.0 < cl.base_pair_mass() < 618.5

    plan = cl.ligation_plan(50.0, 3300, 400, 20.0, 3.0)
    assert plan["vector_pmol_neb_convention"] != plan["vector_pmol"]
    gap = abs(plan["vector_pmol_neb_convention"] - plan["vector_pmol"])
    assert 0.03 < gap / plan["vector_pmol"] < 0.07          # about 5%

    # The insert mass does not move: that is the point of saying it.
    def insert_ng(bp_mass):
        mass = lambda bp: bp * bp_mass + 36.0306
        return 50.0 * 1000.0 / mass(3300) * 3.0 * mass(400) / 1000.0
    assert insert_ng(cl.base_pair_mass()) == pytest.approx(
        insert_ng(650.0), rel=1e-4)

    prose = " ".join(plan["notes"])
    assert "650" in prose and "same under either convention" in prose


def test_the_dilution_caption_exempts_the_undiluted_position():
    """"Every position takes the same diluent" is false of position 1.

    It is the undiluted stock: no diluent, no transfer, and a stock volume of
    the final volume plus the transfer. The table always showed this
    correctly and the caption above it did not.
    """
    import plates as pl
    out = pl.serial_dilution(100.0, 2.0, 8, 100.0, mode=pl.SERIES)
    assert out["rows"][0]["diluent_ul"] == 0.0
    assert out["rows"][0]["from_previous_ul"] == 0.0
    assert out["diluent_total_ul"] == pytest.approx(
        out["diluent_per_position_ul"] * 7)

    screen = (ROOT / "sections" / "plates.py").read_text(encoding="utf-8")
    assert "Position 1 is the undiluted stock" in screen
    assert "Every position takes the same" not in screen
    manual = (ROOT / "MANUAL.md").read_text(encoding="utf-8")
    assert "same volume of diluent everywhere" not in manual


def test_the_last_position_reports_the_volume_it_holds():
    """Every row reported the final volume, including the one that keeps more."""
    import plates as pl
    out = pl.serial_dilution(100.0, 10.0, 4, 100.0, mode=pl.SERIES)
    assert out["rows"][-1]["final_volume_ul"] == pytest.approx(
        100.0 + out["transfer_ul"])
    assert all(row["final_volume_ul"] == pytest.approx(100.0)
               for row in out["rows"][:-1])


def test_the_corrected_sentences_stay_corrected():
    """Five claims the audit found contradicting the code beside them."""
    cloning_src = (ROOT / "cloning.py").read_text(encoding="utf-8")
    assert "three tenths of the vector's" in cloning_src

    spec = (ROOT / "specificity.py").read_text(encoding="utf-8")
    assert "lengths of 15 and 19" not in spec
    # And the claim that replaced it is true of the shipped file.
    frame = sabdab.load_index()
    lengths = {len(v) for v in frame[frame["type"] == "SD-H"]["cdr2"].astype(str)}
    assert 15 not in lengths and 19 in lengths

    manual = (ROOT / "MANUAL.md").read_text(encoding="utf-8")
    assert "Neither molar mass is prefilled" not in manual
    assert "Both input masses are theoretical" not in manual
    assert "all four of\nthose are yours to change" in manual

    bench_src = (ROOT / "bench.py").read_text(encoding="utf-8")
    assert "All four values are settable from the screen" in bench_src
    screen = (ROOT / "sections" / "bench.py").read_text(encoding="utf-8")
    assert '"b_lab_w"' in screen and '"b_lab_h"' in screen


def test_a_non_antibody_chain_is_not_promised_to_be_one_piece():
    """It is cut into tag and linker matches, which GS can trigger anywhere."""
    import constructs as cs
    hen = ("KVFGRCELAAAMKRHGLDNYRGYSLGNWVCAAKFESNFNTQATNRNTDGSTDYGILQINSRWW"
           "CNDGRTPGSRNLCNIPCSALLSSDITASVNCAKKIVSDGNGMNAWVAWRNRCKGTDVQAWIRG"
           "CRL")
    out = cs.dissect_construct(hen, name="lysozyme", method="regex")
    assert out["n_domains"] == 0
    prose = " ".join(out["warnings"])
    assert "reported as one piece" not in prose
    assert "not as a claim about the architecture" in prose
    # And the unassigned note stops talking about domains that do not exist.
    assert "between or around the domains" not in prose


def test_the_trailer_cannot_report_a_domain_as_a_linker():
    """It was bounded only by the next in-frame stop."""
    import cloning as cl
    assert cl.MAX_TRAILER_AA == 60
    source = (ROOT / "cloning.py").read_text(encoding="utf-8")
    assert "if len(aa) > MAX_TRAILER_AA:" in source


# --------------------------------------------------------------------------- #
# The third independent audit, December 2026, on commit 864f1ac. Five of these
# were numbers or verdicts the app showed a user and could not defend; the
# rest were a claim in the manual or the provenance register that the code
# beside it did not support.
# --------------------------------------------------------------------------- #

def test_the_modal_cdr_length_is_not_called_unusual():
    """The commonest CDR1 length came back "unusually long".

    The verdict was read off the edges of the length bin, `below < 0.05` for
    short and `below + freq > 0.95` for long, while the percentile shown
    beside it was a mid-rank. A bin holding most of the repertoire trips the
    long test on its upper edge: CDR1 = 8 is 90.5% of the reference, has
    5.06% below it and 95.56% at or below it, so the single most ordinary
    length a VHH can have was flagged next to a percentile of 50.
    """
    counts = rp._meta()["cdr_length_counts"]
    rows = []
    for region, ref in counts.items():
        total = sum(ref.values()) or 1
        for length, n in ref.items():
            rows.append({"region": region, "length": int(length),
                         "reference_frequency": n / total,
                         "submitted_frequency": 0.0, "submitted_count": 0})
    distribution = pd.DataFrame(rows)

    modes = {region: int(block.loc[block["reference_frequency"].idxmax(),
                                   "length"])
             for region, block in distribution.groupby("region")}
    per_seq = pd.DataFrame([{"name": "modal", **modes}])
    context = rp.cdr_length_context(per_seq, distribution)

    assert len(context) == 3
    assert set(context["verdict"]) == {"typical"}, \
        f"the modal length of a region is not unusual: {context.to_dict('records')}"


def test_the_cdr_length_verdict_cannot_contradict_its_own_percentile():
    """Two rules for one statement is one rule too many.

    The verdict and the percentile were computed from different quantities,
    so a row could say "unusually long" at the 50th percentile. They are one
    number now, read against `UNUSUAL_LOW_PERCENTILE` and
    `UNUSUAL_HIGH_PERCENTILE`.
    """
    counts = rp._meta()["cdr_length_counts"]
    rows = []
    for region, ref in counts.items():
        total = sum(ref.values()) or 1
        for length, n in ref.items():
            rows.append({"region": region, "length": int(length),
                         "reference_frequency": n / total,
                         "submitted_frequency": 0.0, "submitted_count": 0})
    distribution = pd.DataFrame(rows)

    # Every length the reference knows about, not a sampled few.
    lengths = {region: sorted(block["length"])
               for region, block in distribution.groupby("region")}
    per_seq = pd.DataFrame([
        {"name": f"L{i}",
         **{region: (values[i] if i < len(values) else values[-1])
            for region, values in lengths.items()}}
        for i in range(max(len(v) for v in lengths.values()))])
    context = rp.cdr_length_context(per_seq, distribution)

    for row in context.to_dict("records"):
        if row["verdict"] == "unusually short":
            assert row["percentile"] < rp.UNUSUAL_LOW_PERCENTILE, row
        elif row["verdict"] == "unusually long":
            assert row["percentile"] > rp.UNUSUAL_HIGH_PERCENTILE, row
        else:
            assert (rp.UNUSUAL_LOW_PERCENTILE <= row["percentile"]
                    <= rp.UNUSUAL_HIGH_PERCENTILE), row


def test_a_stop_codon_is_rejected_by_name_and_not_stripped():
    """`clean_sequence` stripped every non-letter before checking the alphabet.

    So a `*` vanished and the residues on either side of it were joined: a
    frameshifted or truncated read came through as a shorter, clean-looking
    protein, silently. The manual said a stop was rejected by name. B, X and
    Z always were, because they survive the strip.
    """
    good = ("QVQLQESGGGLVQAGGSLRLSCAASGSIFSINTMGWYRQAPGKQRELVAAIHSGGSTNYAN"
            "SVKGRFTISRDNAANTVYLQMNSLKPEDTAVYYCNVKDYGAVLYEYDYWGQGTQVTVSS")
    assert vc.clean_sequence(good) == good

    for stop in ("*", "."):
        with pytest.raises(ValueError, match="Stop codon"):
            vc.clean_sequence(good[:40] + stop + good[40:])
        with pytest.raises(ValueError, match="Stop codon"):
            vc.clean_sequence(good + stop)

    # What it must keep stripping, and what it must keep rejecting by name.
    assert vc.clean_sequence(" qv ql\n12QE-SG ") == "QVQLQESG"
    for bad in ("X", "B", "Z"):
        with pytest.raises(ValueError, match="Non-standard residue"):
            vc.clean_sequence(good[:40] + bad + good[40:])


def test_the_weakest_windows_table_reads_the_threshold_it_is_shown_beside():
    """`below_threshold` was filled from the module constant, always.

    The table sits under the slider that moves the aggregation threshold, so
    moving it changed the regions above and left this column, and the CSV
    downloaded from it, answering at -0.3 whatever the screen said.
    """
    seq = ("QVQLQESGGGLVQAGGSLRLSCAASGSIFSINTMGWYRQAPGKQRELVAAIHSGGSTNYAN"
           "SVKGRFTISRDNAANTVYLQMNSLKPEDTAVYYCNVKDYGAVLYEYDYWGQGTQVTVSS")
    profile = vc.aggregation_profile(seq)
    ann = vc.annotate_regex(seq)

    at_default = vc.weakest_windows(profile, ann)
    assert not at_default["below_threshold"].any()
    # A threshold above every window makes all of them "below" it.
    generous = vc.weakest_windows(profile, ann, threshold=5.0)
    assert generous["below_threshold"].all()
    strict = vc.weakest_windows(profile, ann, threshold=-5.0)
    assert not strict["below_threshold"].any()
    # And the windows themselves do not move: only the verdict column does.
    assert list(generous["centre"]) == list(at_default["centre"])


def test_the_triage_table_answers_at_the_settings_the_tabs_show():
    """It recomputed four columns at the module defaults, whatever the sliders said.

    The manual promised the triage table and the detail tab could never
    disagree. `compute.triage_for` passed neither the aggregation settings nor
    the repertoire ones, so moving any of them moved the tab and left the
    table, and the Compare ranks built on it, behind.
    """
    seq = ("QVQLQESGGGLVQAGGSLRLSCAASGSIFSINTMGWYRQAPGKQRELVAAIHSGGSTNYAN"
           "SVKGRFTISRDNAANTVYLQMNSLKPEDTAVYYCNVKDYGAVLYEYDYWGQGTQVTVSS")
    seqs = {"Nb80": seq}
    anns = {"Nb80": vc.annotate_regex(seq)}

    default = tg.triage_table(seqs, anns)
    moved = tg.triage_table(seqs, anns, agg_window=15, agg_threshold=0.2)
    assert default["n_apr"].iloc[0] != moved["n_apr"].iloc[0]

    # What the screen passes has to reach the table: the same settings give
    # the same answer as the detail tab computes for itself.
    profile = vc.aggregation_profile(seq, window=15)
    regions = vc.aggregation_regions(profile, anns["Nb80"], threshold=0.2)
    summary = vc.aggregation_summary(profile, regions)
    assert moved["n_apr"].iloc[0] == summary["n_regions"]
    assert moved["worst_window"].iloc[0] == summary["min_score"]


def test_the_screen_and_the_triage_table_name_one_set_of_setting_keys():
    """A key spelled twice is two lists of the same thing.

    `detail_settings` reads what the widgets wrote, so the key each widget is
    given and the key the reader looks up have to be the same string. They
    are now one constant each, used at both ends; this test fails if a widget
    goes back to a literal.
    """
    source = _analysis_source()
    for key in ("agg_window", "agg_threshold", "rare_threshold",
                "rare_min_support", "dev_added_motifs"):
        assert f'kept("{key}"' not in source, \
            f"{key} is spelled as a literal at its widget again"
    for name in ("K_AGG_WINDOW", "K_AGG_THRESHOLD", "K_RARE_THRESHOLD",
                 "K_RARE_MIN_SUPPORT", "K_ADDED_MOTIFS"):
        assert f"kept({name}" in source


def test_nothing_is_called_a_match_to_the_repertoire_when_nothing_was_compared():
    """A server without HMMER got a clean bill of health it had not earned.

    `rarity_table` turns a failure per sequence into a row with `compared` 0
    and the reason in `note`, which leaves `flagged` empty, which printed
    "every position matches the natural repertoire".
    """
    # The shape the screen reads: a failure is a row, not an exception.
    summary, flagged = rp.rarity_table({"nonsense": "QVQ"})
    assert len(summary) == 1 and not len(flagged)
    assert int(summary["compared"].iloc[0]) == 0
    assert summary["note"].iloc[0]

    source = _analysis_source()
    assert 'compared = (summary["compared"].sum()' in source
    assert "if compared:" in source
    assert "Nothing was compared, so nothing is flagged" in source


def test_the_region_boundaries_are_written_down_once():
    """`generator.REGION_BOUNDS` was a second copy of `vhh_core.IMGT_CDR`.

    The provenance register said a test enforced that the two agreed. No such
    test existed, so they were free to drift apart in silence. The generator
    derives them now, and this test is what the register was promising.
    """
    import generator as gn

    assert gn.REGION_BOUNDS == [("FR1", 1, 26), ("CDR1", 27, 38),
                                ("FR2", 39, 55), ("CDR2", 56, 65),
                                ("FR3", 66, 104), ("CDR3", 105, 117),
                                ("FR4", 118, 128)]
    for name, (start, end) in vc.IMGT_CDR.items():
        assert (name, start, end) in gn.REGION_BOUNDS
    assert gn.REGION_BOUNDS[-1][2] == vc.IMGT_DOMAIN_END

    # Derived, not copied: move the source and the table moves with it.
    original = dict(vc.IMGT_CDR)
    try:
        vc.IMGT_CDR["CDR3"] = (105, 119)
        assert ("CDR3", 105, 119) in gn._region_bounds()
        assert ("FR4", 120, vc.IMGT_DOMAIN_END) in gn._region_bounds()
    finally:
        vc.IMGT_CDR.clear()
        vc.IMGT_CDR.update(original)
    assert gn._region_bounds() == gn.REGION_BOUNDS


def test_the_hydropathy_scale_is_written_down_once():
    """`specificity` carried its own copy of the twenty Kyte-Doolittle values.

    They agreed with `vhh_core.KD`, and nothing but that coincidence kept
    them agreeing: no import tied them and the register knows only one of
    them.
    """
    assert sp._KD is vc.KD
    source = (ROOT / "specificity.py").read_text(encoding="utf-8")
    assert '"A": 1.8' not in source


def test_every_developability_threshold_is_visible_to_the_register():
    """Six cuts sat as literals inside the expressions that fire on them.

    `provenance.scan_module` reads module-level assignments and default
    arguments, so six numbers that raise a warning on the analysis screen
    were absent from the screen that says what the app's numbers rest on.
    """
    registered = {f"{e.where[0]}.{e.where[1]}" for e in pv.entries()}
    for name in ("INSTABILITY_FLAG", "GRAVY_FLAG", "NET_CHARGE_FLAG",
                 "PI_NEAR_PH_FLAG", "CYS_FLAG", "MET_FLAG"):
        assert f"vhh_core.{name}" in registered
        assert hasattr(vc, name)
    assert "repertoire.UNUSUAL_LOW_PERCENTILE" in registered
    assert "repertoire.UNUSUAL_HIGH_PERCENTILE" in registered

    # And they are the numbers the flags actually fire on.
    source = (ROOT / "vhh_core.py").read_text(encoding="utf-8")
    assert "row[\"instability_index\"] >= INSTABILITY_FLAG" in source
    assert "row[\"gravy\"] > GRAVY_FLAG" in source
    assert "abs(row[\"net_charge\"]) < NET_CHARGE_FLAG" in source
    assert "abs(row[\"pI\"] - ph) < PI_NEAR_PH_FLAG" in source
    assert "row[\"n_Cys\"] > CYS_FLAG" in source
    assert "row[\"n_Met\"] >= MET_FLAG" in source


def test_the_screen_does_not_credit_the_optical_titre_to_anyone():
    """The attribution was dropped in `bench.py` and the manual, not on screen.

    `sections/phage.py` still told the user the optical route "is Day's
    relation for filamentous phage", and the metric's own help repeated it,
    which is the only layer a user reads.
    """
    screen = (ROOT / "sections" / "phage.py").read_text(encoding="utf-8")
    assert "is Day's relation" not in screen
    assert "Day's relation, from the genome length" not in screen
    assert "has not\nbeen confirmed against any primary source" in screen
    assert "no confirmed primary source" in screen


def test_the_gene_screen_does_not_deny_the_cai_it_reports():
    """A caption from the version that shipped no codon table outlived it.

    The screen reports a CAI, with its whole-organism caveat where the number
    is, and then closed with "No CAI is reported".
    """
    screen = (ROOT / "sections" / "genes.py").read_text(encoding="utf-8")
    assert "No CAI is reported" not in screen
    assert "CAI" in screen


def test_the_manual_counts_the_sections_that_exist():
    """It said nine; there are ten, and its own table listed all ten."""
    import shell as sh

    words = {8: "eight", 9: "nine", 10: "ten", 11: "eleven", 12: "twelve"}
    count = len(sh.SECTIONS)
    manual = (ROOT / "MANUAL.md").read_text(encoding="utf-8")
    assert count in words, f"{count} sections, and this test cannot spell that"
    assert f"home page with {words[count]} sections" in manual
    assert f"the same {words[count]} entries" in manual
    for number, word in words.items():
        if number != count:
            assert f"home page with {word} sections" not in manual


def test_the_manual_does_not_claim_one_temporary_file():
    """Six builders write to a temporary directory, not just the alignment.

    All of them are torn down in the block that creates them and nothing
    outlives the request, which is what the section is really saying; naming
    the alignment as the only exception was narrower than the code.
    """
    manual = (ROOT / "MANUAL.md").read_text(encoding="utf-8")
    assert "the\none\nexception is the alignment step" not in manual
    assert "Nothing is written to\npersistent storage" in manual
    assert "destroyed in the same block that creates it" in manual


def test_the_cystine_gap_figures_are_the_ones_the_library_gives():
    """The manual's lower bound was 0.5%; no single-pair sequence reaches it.

    And the screen called human serum albumin the most cysteine-rich sequence
    in the library, which is mouse serum albumin, at 36 cysteines to its 35.
    """
    from Bio.SeqUtils.ProtParam import ProteinAnalysis

    table, _problems = lib.load_library(ROOT / "data" / "library.csv")
    one_pair, by_name = [], {}
    for row in table.to_dict("records"):
        protein = (row.get("protein") or "").strip().upper()
        if not protein:
            continue
        reduced, cystine = ProteinAnalysis(protein).molar_extinction_coefficient()
        if not cystine:
            continue
        gap = 100 * (cystine - reduced) / cystine
        by_name[row["name"]] = (gap, protein.count("C"))
        if protein.count("C") == 2:
            one_pair.append(gap)

    assert f"{min(one_pair):.2f}%" == "0.35%"
    assert f"{max(one_pair):.2f}%" == "0.86%"
    assert f"{by_name['serum-albumin-human'][0]:.2f}%" == "6.17%"
    richest = max(by_name.items(), key=lambda kv: kv[1][1])[0]
    assert richest == "serum-albumin-mouse"

    manual = (ROOT / "MANUAL.md").read_text(encoding="utf-8")
    assert "0.35% to 0.86%" in manual and "6.17%" in manual
    assert "0.5% to 0.9%\nfor the single-disulfide VHHs" not in manual
    screen = (ROOT / "sections" / "bench.py").read_text(encoding="utf-8")
    assert "0.35% to" in screen
    assert "most cysteine-rich sequence in this app's own library" not in screen


def test_no_melting_temperature_is_reported_for_a_primer():
    """It was computed at Biopython's defaults and labelled only "Tm (°C)".

    25 nM of each strand in 50 mM Na+ with no magnesium are not PCR
    conditions: the bundled MP57 reads 52.1 C there and about 62.5 C at
    250 nM primer and 1.5 mM Mg2+, so the column sat ten degrees under
    anything a user would set an annealing block to, and went into the
    downloaded CSV that way. It was also the one user-facing number of the
    cloning screen that the provenance register did not cover. The column was
    removed in December 2026 rather than given invented conditions: GC needs
    no buffer and is what comparing two oligos actually used it for.
    """
    import cloning as cl

    assert not hasattr(cl, "TM_CONDITIONS")
    assert not hasattr(cl, "TM_METHOD")

    source = (ROOT / "cloning.py").read_text(encoding="utf-8")
    # The prose explaining why still names them; no code imports or calls them.
    assert "import MeltingTemp" not in source
    assert "Tm_NN(" not in source

    screen = (ROOT / "sections" / "cloning.py").read_text(encoding="utf-8")
    assert "Tm (°C)" not in screen
    assert "No melting temperature here" in screen

    # Neither the table nor the CSV behind it carries one any more, and the
    # column that replaced it is there.
    plasmids = cl.list_bundled_plasmids()
    assert plasmids
    plasmid = cl.load_plasmid(next(iter(plasmids.values())))
    report = cl.primer_report(plasmid, cl.load_primers())
    assert "tm" not in report.columns
    assert "gc_percent" in report.columns
    binding = report[report["binds"]]
    assert len(binding)
    assert binding["gc_percent"].notna().all()


def test_the_bundled_giii_primer_says_which_strand_it_is():
    """It is the reverse complement of the oligo Pardon et al. publish.

    Harmless to the app, which tries every primer both ways, and a trap for
    anyone ordering from the file: the CSV had no source column and the note
    said only "see orientation note".
    """
    import cloning as cl
    from Bio.Seq import Seq

    primers = cl.load_primers()
    assert "source" in primers.columns
    row = primers[primers["name"] == "GIII"].iloc[0]
    assert str(Seq(row["sequence"]).reverse_complement()) == "CCACAGACAGCCCTCATAG"
    assert "reverse complement of the published oligo" in row["note"]
    assert "CCACAGACAGCCCTCATAG" in row["note"]
    assert "Pardon" in row["source"]
    # MP57 is stored as published, and says so.
    mp57 = primers[primers["name"] == "MP57"].iloc[0]
    assert mp57["sequence"] == "TTATGCTTCCGGCTCGTATG"
    assert "as published" in mp57["note"]


def test_the_manual_does_not_promise_every_generated_sequence_annotates():
    """It said all of them annotate cleanly and score 4/4 on the hallmarks.

    The matrix is a per-position distribution with no notion of a motif, so
    sampling it independently per position breaks the anchors the regex
    scanner looks for. Measured over 500 sequences, five seeds: 37% fail, and
    the masses run from 12.3 to 15.7 kDa rather than 13.5 to 14.
    """
    import generator as gn

    rows = gn.generate_many(60, seed=0).to_dict("records")
    failures = 0
    for row in rows:
        try:
            vc.annotate_regex(row["sequence"])
        except Exception:
            failures += 1
    assert failures, \
        "no generated sequence failed the regex annotator; re-measure the " \
        "figures quoted in MANUAL.md section 3.1b before relaxing this"

    manual = (ROOT / "MANUAL.md").read_text(encoding="utf-8")
    assert "every generated sequence annotates cleanly" not in manual
    assert "the **regex** annotator fails on 37% of them" in manual
    assert "has not been measured for this" in manual


def test_a_sequence_the_anchors_cannot_read_does_not_crash_the_clinical_tab(
        monkeypatch):
    """It raised out of the screen and replaced the page with a traceback.

    `tnp.cdr_lengths` re-annotates when the caller passes nothing, and the
    regex scanner raises when a landmark is missing. That is the normal case
    for a synthetic sequence, which is sampled position by position and owes
    no motif anything, and for any non-canonical scaffold on a deployment
    without ANARCI. `tnp.profile_table` wrapped the call, but the screen does
    not use it: it calls `compute.tnp_profile_for` per sequence. Reported from
    the app, December 2026, by generating ten sequences and opening
    Developability.

    Two halves, because the first version of this test only passed where
    ANARCI was missing: it took the regex scanner failing to mean that
    nothing could annotate the sequence, which is false on a machine with
    HMMER installed, where ANARCI numbers it and the row is ordinary. What
    has to hold everywhere is that profiling a generated sequence never
    raises, and that when no annotator can read one, the row says so instead
    of the call blowing up.
    """
    import generator as gn
    import tnp

    rows = gn.generate_many(30, seed=1).to_dict("records")
    unreadable = None
    for row in rows:
        try:
            vc.annotate_regex(row["sequence"])
        except Exception:
            unreadable = row
            break
    assert unreadable is not None, \
        "no generated sequence defeats the regex anchors at this seed"

    # Whatever this machine has installed, the screen's call must come back.
    for row in rows[:10]:
        profile = tnp.profile(row["name"], row["sequence"])
        assert profile["name"] == row["name"]

    # And with nothing able to annotate, which is what a deployment without
    # ANARCI does to the sequence found above, no lengths and a reason.
    def _cannot_annotate(seq):
        raise ValueError("anchor not found: FR4 motif WGxGTxVTVSS")

    monkeypatch.setattr(tnp.vc, "annotate", _cannot_annotate)
    profile = tnp.profile(unreadable["name"], unreadable["sequence"])
    assert profile["error"] == "anchor not found: FR4 motif WGxGTxVTVSS"
    assert profile["method"] == "unavailable"
    assert profile["scheme_ok"] is False
    for key in ("cdr1_length", "cdr2_length", "cdr3_length",
                "total_cdr_length"):
        assert profile[key] is None
    # No flag is invented from the missing lengths.
    assert profile["n_flagged_metrics"] == 0
    assert profile["worst"] is None

    # And the screen names them rather than showing blank rows.
    screen = _analysis_source()
    assert 'unmeasured = [row["name"] for row in rows if row.get("error")]' in screen
    assert "the CDRs could not be" in screen


def test_the_shared_identity_aligner_gives_what_a_fresh_one_gives():
    """`pairwise_identity` builds its aligner once since 2026-12-08, because
    building one per call re-read BLOSUM62 from its file every time and made
    the closest-structure search ten times slower than the alignments in it.
    Reusing it must not change a single identity: compared here against an
    aligner built fresh with the same preset, on pairs of unequal length."""
    from Bio import Align

    import vhh_core as vc

    def fresh(a, b):
        aligner = Align.PairwiseAligner(scoring="blastp")
        aligner.mode = "global"
        aln = aligner.align(vc.clean_sequence(a), vc.clean_sequence(b))[0]
        pairs = [(x, y) for x, y in zip(str(aln[0]), str(aln[1]))
                 if not (x == "-" and y == "-")]
        return round(100 * sum(x == y for x, y in pairs) / len(pairs), 1)

    vhh = ("QVQLQESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGSTYYADSVKG"
           "RFTISRDNAKNTVYLQMNSLKPEDTAVYYCAADRGYSSSWYDYWGQGTQVTVSS")
    other = vhh.replace("SYAMG", "INTMG").replace("AADRGYSSSWYDY", "NVKDYGAV")
    cases = [(vhh, vhh), (vhh, other), (vhh, vhh[:80]), (other, vhh[20:]),
             ("CAAGR", "CARDY"), ("A", "W")]
    for a, b in cases * 2:                    # twice: the second uses the cache
        assert vc.pairwise_identity(a, b) == fresh(a, b), (a[:10], b[:10])
    assert vc._identity_aligner() is vc._identity_aligner()


# --------------------------------------------------------------------------- #
# Readable column headers on screen, raw names in the CSV (2026-12-08)
# --------------------------------------------------------------------------- #

VHH_FOR_LABELS = ("QVQLQESGGGLVQAGGSLRLSCAASGRTFSSYAMGWFRQAPGKEREFVAAISWSGGST"
                  "YYADSVKGRFTISRDNAKNTVYLQMNSLKPEDTAVYYCAADRGYSSSWYDYWGQGTQV"
                  "TVSS")


def test_every_triage_column_has_a_screen_label():
    import triage as tg

    declared = ([c for group in tg.COLUMN_GROUPS.values() for c in group]
                + tg.FLAG_COLUMNS)
    assert set(declared) == set(tg.COLUMN_LABELS)
    for column, (label, help_text) in tg.COLUMN_LABELS.items():
        assert label and help_text, column
        assert "_" not in label, f"{column}: the label still reads as code"


def test_every_rarity_summary_column_has_a_screen_label():
    import repertoire as rp

    summary, _flagged = rp.rarity_table({"Nb": VHH_FOR_LABELS})
    assert set(summary.columns) <= set(rp.RARITY_LABELS)
    for column, (label, help_text) in rp.RARITY_LABELS.items():
        assert label and help_text and "_" not in label, column


def test_no_value_is_shown_as_a_lone_comma():
    """A replacement of em dashes turned the "no value" mark into ", ", and
    the Repertoire summary showed a comma for a sequence with no rare
    residue. An absent rarest residue is now an empty cell."""
    import repertoire as rp

    summary, _flagged = rp.rarity_table({"Nb": VHH_FOR_LABELS}, threshold=0.0)
    assert summary.loc[0, "n_rare"] == 0
    assert summary.loc[0, "rarest"] is None
    root = Path(__file__).resolve().parent.parent
    for path in [*root.glob("*.py"), *(root / "sections").glob("*.py")]:
        text = path.read_text(encoding="utf-8")
        assert 'else ", "' not in text and 'or ", ",' not in text \
            and 'or ", "' + ")" not in text, path.name


def test_the_old_single_file_analysis_screen_is_gone():
    """`sections/analysis.py` became the package `sections/analysis/` on
    2026-12-08. Unzipping a build over a working copy deletes nothing, so the
    old file could survive beside the package. Python would import the
    package and ignore it, which is exactly why it must not stay: an edit to
    it would change nothing, silently."""
    assert not (ROOT / "sections" / "analysis.py").exists(), \
        "delete sections/analysis.py: the screen is now sections/analysis/"
    assert (ROOT / "sections" / "analysis" / "__init__.py").exists()
