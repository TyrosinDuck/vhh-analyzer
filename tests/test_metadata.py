"""
Metadata tests, the three lines nobody ever looks at.

`CITATION.cff` and `LICENSE` carry the author's name, his ORCID, the concept
DOI and the copyright holder. None of it affects a single thing the app does, so
nothing else in this suite or in the app would notice if it went missing: the
page still renders, every analysis still runs, and GitHub's **Cite this
repository** button quietly offers a citation with no DOI in it. You would find
out months later, from a colleague's reference list.

They are also the lines most likely to be lost by accident, because they are
edited on GitHub rather than in the working copy: a DOI does not exist until the
release is published, so it is typically added to the file in the browser, and
the next copy of the repository overwrites it.

Hence this file. It is not testing behaviour; it is testing that four specific
facts survive, and it exists because they are invisible when they do not.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest

yaml = pytest.importorskip("yaml", reason="PyYAML is needed to read CITATION.cff")

ROOT = Path(__file__).resolve().parent.parent

AUTHOR_FAMILY_NAME = "Vaneyck"
ORCID = "https://orcid.org/0000-0003-3095-7420"
# The Zenodo *concept* DOI: it resolves to the latest release. The per-release
# version DOIs are not pinned here, since there is a new one every release.
CONCEPT_DOI = "10.5281/zenodo.23742269"


@pytest.fixture(scope="module")
def citation():
    path = ROOT / "CITATION.cff"
    assert path.exists(), "CITATION.cff is missing, the repository is not citable"
    return yaml.safe_load(path.read_text(encoding="utf-8"))


def test_citation_file_is_valid_cff(citation):
    """Malformed CFF is worse than none: GitHub shows an error instead of a button."""
    assert citation.get("cff-version", "").startswith("1."), \
        "cff-version is missing or not a 1.x version"
    for field in ("title", "message", "type", "authors", "license"):
        assert citation.get(field), f"CITATION.cff has no {field}"
    assert citation["type"] == "software"


def test_the_concept_doi_is_present_and_well_formed(citation):
    """The line most likely to be lost, and the whole point of archiving.

    It must be the bare identifier, not a URL: CFF wants `10.5281/zenodo.N`, and
    a `https://doi.org/...` here produces a citation with a broken DOI field.
    """
    doi = citation.get("doi")
    assert doi, (
        "CITATION.cff has no doi. If a copy of the repository overwrote it, the "
        f"concept DOI is {CONCEPT_DOI}, it resolves to the latest release.")
    assert not doi.startswith("http"), \
        f"doi must be the bare identifier, not a URL: got {doi!r}"
    assert re.fullmatch(r"10\.5281/zenodo\.\d+", doi), \
        f"{doi!r} does not look like a Zenodo DOI"
    assert doi == CONCEPT_DOI, (
        f"the doi is {doi!r} but the concept DOI is {CONCEPT_DOI!r}. If this is a "
        f"deliberate change, update CONCEPT_DOI in this test; if a per-release "
        f"version DOI has been pasted in by mistake, the concept DOI is the one "
        f"Zenodo describes as representing all versions.")


def test_the_author_is_attributed_correctly(citation):
    """One author, spelled the way he spells it, with his ORCID.

    The ORCID is the part that matters beyond this repository: it is what keeps
    the work attached to the person across institutions, which is the entire
    reason for filling in citation metadata rather than relying on a URL.
    """
    authors = citation["authors"]
    assert len(authors) == 1, \
        f"expected one author, found {len(authors)}, has a contributor been added?"
    author = authors[0]
    assert author.get("family-names") == AUTHOR_FAMILY_NAME, \
        f"family name is {author.get('family-names')!r}, expected {AUTHOR_FAMILY_NAME!r}"
    assert author.get("orcid") == ORCID, \
        f"ORCID is {author.get('orcid')!r}, expected {ORCID!r}"


def test_the_licence_exists_and_names_the_right_holder():
    """MIT with the wrong name in the copyright line grants nothing cleanly."""
    path = ROOT / "LICENSE"
    assert path.exists(), "LICENSE is missing, without it the default is all rights reserved"
    text = path.read_text(encoding="utf-8")
    assert "MIT License" in text
    assert AUTHOR_FAMILY_NAME in text, \
        f"the copyright line does not name {AUTHOR_FAMILY_NAME}"
    assert "Permission is hereby granted" in text, \
        "the MIT grant itself is missing from LICENSE"


def test_the_licence_states_the_gpl_dependency():
    """pyfamsa is GPL-3.0-or-later and the only copyleft dependency.

    An MIT licence that says nothing about it implies the whole application can
    be reused under MIT terms, which is not true of a distribution that includes
    FAMSA. Claiming more than you can grant is its own kind of wrong.
    """
    text = (ROOT / "LICENSE").read_text(encoding="utf-8")
    assert "pyfamsa" in text and "GPL-3.0" in text, \
        "LICENSE no longer mentions the GPL-3.0 dependency on pyfamsa"


def test_the_community_guidelines_exist():
    """JOSS requires guidance for contributing, reporting issues and support.

    Checked here rather than left to memory because the file is documentation
    nobody runs: it can be deleted in a reorganisation without anything failing.
    """
    path = ROOT / "CONTRIBUTING.md"
    assert path.exists(), "CONTRIBUTING.md is missing"
    text = path.read_text(encoding="utf-8").lower()
    for topic, needle in (("reporting bugs", "reporting a bug"),
                          ("asking for help", "asking for help"),
                          ("contributing code", "contributing code")):
        assert needle in text, f"CONTRIBUTING.md says nothing about {topic}"
    assert "public" in text, \
        "CONTRIBUTING.md no longer warns that issues and the library are public"


def test_the_app_tells_users_how_to_report_a_problem():
    """CONTRIBUTING.md lives where only developers look.

    The people who hit defects are using the app, not reading the repository, so
    the route to the issue tracker has to exist in the interface - and the
    pre-filled report has to carry the version, which is the one thing nobody
    supplies unprompted and the one thing that makes a report actionable.
    """
    import shell

    assert shell.ISSUES_URL.endswith("/issues")
    url = shell.report_url("Some screen")
    assert "/issues/new?" in url, "report_url no longer opens a new issue"
    from urllib.parse import unquote

    body = unquote(url)
    assert shell.VERSION in body, \
        "the pre-filled report no longer carries the version"
    assert "public" in body.lower(), \
        "the pre-filled report no longer warns that the issue is public"


def test_the_licence_is_declared_in_the_citation_file(citation):
    assert citation["license"] == "MIT", \
        f"CITATION.cff declares {citation['license']!r}, LICENSE is MIT"


def test_the_app_and_the_citation_file_agree(citation):
    """`shell.py` shows the DOI in the footer; it must be the same one.

    Two copies of an identifier in one repository is one copy too many, and the
    failure is silent: the app would advertise a DOI that cites something else,
    on every page, and nothing would look wrong.
    """
    import shell

    assert shell.DOI == citation["doi"], (
        f"shell.DOI is {shell.DOI!r} but CITATION.cff says {citation['doi']!r}")
    assert shell.AUTHOR_URL == citation["authors"][0]["orcid"], \
        "the ORCID in the footer and in CITATION.cff differ"
    assert citation["authors"][0]["family-names"] in shell.AUTHOR, \
        f"the footer credits {shell.AUTHOR!r}, which does not contain the " \
        f"family name in CITATION.cff"
    assert shell.LICENCE == citation["license"]
    assert shell.RELEASE == citation.get("version"), (
        f"the app reports release {shell.RELEASE!r} but CITATION.cff says "
        f"{citation.get('version')!r}, the footer, the git tag and the Zenodo "
        f"record are supposed to name the same thing")


def test_the_release_number_is_semantic_versioning():
    """A build datestamp in the footer names a version nobody else knows.

    The footer used to read `version 20261028.2600`, which matched no git tag and
    no Zenodo record, so a bug report or a citation referred to something
    unfindable. RELEASE is the tag; BUILD distinguishes two builds of it.
    """
    import shell

    assert re.fullmatch(r"\d+\.\d+\.\d+", shell.RELEASE), \
        f"RELEASE is {shell.RELEASE!r}, expected MAJOR.MINOR.PATCH"
    assert re.fullmatch(r"\d{8}", shell.BUILD), \
        f"BUILD is {shell.BUILD!r}, expected YYYYMMDD"
    assert re.fullmatch(r"[0-9a-f]{7}", shell.CODE), \
        f"CODE is {shell.CODE!r}, expected seven hex characters"
    for part in (shell.RELEASE, shell.BUILD, shell.CODE):
        assert part in shell.VERSION, f"{part!r} is missing from the version string"


def test_the_fingerprint_changes_when_the_source_changes(tmp_path):
    """The point of it: telling a finished deploy from a stale container.

    The build date cannot do this. Two pushes on the same day carry the same
    date, so a footer that reads `build 20261028` after a deploy says nothing
    about whether the new code is live.
    """
    import shell

    (tmp_path / "sections").mkdir()
    (tmp_path / "data").mkdir()
    (tmp_path / "a.py").write_text("x = 1\n")
    (tmp_path / "sections" / "b.py").write_text("y = 2\n")
    (tmp_path / "MANUAL.md").write_text("# manual\n")
    (tmp_path / "data" / "library.csv").write_text("name\nx\n")
    first = shell._source_fingerprint(tmp_path)

    assert re.fullmatch(r"[0-9a-f]{7}", first)
    assert shell._source_fingerprint(tmp_path) == first, \
        "the same sources must give the same fingerprint"

    (tmp_path / "sections" / "b.py").write_text("y = 3\n")
    second = shell._source_fingerprint(tmp_path)
    assert second != first, \
        "a changed source file left the fingerprint unchanged"

    # The manual and the library are served by the app, so a change to either is
    # visible to a user and has to move the fingerprint too.
    (tmp_path / "MANUAL.md").write_text("# manual, revised\n")
    third = shell._source_fingerprint(tmp_path)
    assert third != second, "a changed MANUAL.md left the fingerprint unchanged"

    (tmp_path / "data" / "library.csv").write_text("name\ny\n")
    fourth = shell._source_fingerprint(tmp_path)
    assert fourth != third, "a changed library left the fingerprint unchanged"

    # So are the amino acid structures, which are files rather than code and
    # would otherwise be the one thing a user can see change without the
    # version following.
    (tmp_path / "data" / "aminoacids").mkdir()
    (tmp_path / "data" / "aminoacids" / "Ala.svg").write_text("<svg/>")
    fifth = shell._source_fingerprint(tmp_path)
    assert fifth != fourth, "a new structure left the fingerprint unchanged"

    (tmp_path / "data" / "aminoacids" / "Ala.svg").write_text("<svg />")
    assert shell._source_fingerprint(tmp_path) != fifth, \
        "a changed structure left the fingerprint unchanged"

    # The config file sets the upload cap and is hidden, which makes it the
    # easiest file in the project to leave behind when copying a folder: a
    # deployment without it silently runs with Streamlit's 200 MB default.
    # Hashing it is what makes that visible in the footer.
    (tmp_path / ".streamlit").mkdir()
    (tmp_path / ".streamlit" / "config.toml").write_text("[server]\n")
    sixth = shell._source_fingerprint(tmp_path)
    assert sixth != fifth, "a missing config.toml left the fingerprint unchanged"

    # Community Cloud installs both, so an edit to either changes the
    # deployed app. (Only an edit to the file: the versions are not pinned.)
    (tmp_path / "requirements.txt").write_text("streamlit>=1.30\n")
    with_requirements = shell._source_fingerprint(tmp_path)
    assert with_requirements != sixth, \
        "a new requirements.txt left the fingerprint unchanged"
    (tmp_path / "requirements.txt").write_text("streamlit>=1.49\n")
    assert shell._source_fingerprint(tmp_path) != with_requirements, \
        "a changed requirements.txt left the fingerprint unchanged"
    (tmp_path / "requirements.txt").write_text("streamlit>=1.30\n")
    (tmp_path / "packages.txt").write_text("hmmer\n")
    with_packages = shell._source_fingerprint(tmp_path)
    assert with_packages != with_requirements, \
        "a new packages.txt left the fingerprint unchanged"

    # And what Community Cloud never reads must not move it: a fingerprint
    # that changes for a README typo can no longer say whether a deploy took.
    for name in ("README.md", "CHANGELOG.md", "Dockerfile", ".dockerignore",
                 "requirements-dev.txt"):
        (tmp_path / name).write_text("anything\n")
    assert shell._source_fingerprint(tmp_path) == with_packages, \
        "a file Community Cloud does not use moved the fingerprint"
    sixth = with_packages

    # Called with a string rather than a Path, which is what comparing two
    # checkouts does. It used to answer "unknown", indistinguishable from a
    # directory with nothing in it.
    assert shell._source_fingerprint(str(tmp_path)) == sixth

    assert shell._source_fingerprint(tmp_path / "nothing-here") == "unknown"


def test_the_fingerprint_covers_every_file_the_app_ships_in_data(tmp_path):
    """Not three of them, named by hand, which is how five went unhashed.

    `data/` used to be enumerated: `library.csv`, `aminoacids/meta.json` and
    the SVG structures. The app also reads `ecoli_codon_usage.csv` (the CAI
    table), `vhh_position_freq.csv` and its metadata (the germline comparison),
    `primers.csv` and the four plasmid maps under `data/plasmids/` (the cloning
    screen), and none of those moved the fingerprint, so a corrected usage
    table deployed under a footer identical to the one before it.

    This walks the real `data/` directory rather than a handful of invented
    files, so that a file added to the app in a directory nobody thought of is
    covered by the time it ships.
    """
    import shutil

    import shell

    shutil.copytree(ROOT / "data", tmp_path / "data")
    (tmp_path / "app.py").write_text("x = 1\n")
    baseline = shell._source_fingerprint(tmp_path)

    shipped = sorted(p for p in (tmp_path / "data").rglob("*") if p.is_file())
    assert len(shipped) >= 10, \
        f"only {len(shipped)} files copied from data/, the fixture is wrong"

    for path in shipped:
        original = path.read_bytes()
        try:
            path.write_bytes(original + b"\n# changed\n")
            assert shell._source_fingerprint(tmp_path) != baseline, (
                f"changing data/{path.relative_to(tmp_path / 'data')} left the "
                f"fingerprint unchanged, so it can be deployed invisibly")
        finally:
            path.write_bytes(original)

    assert shell._source_fingerprint(tmp_path) == baseline, \
        "restoring every file did not restore the fingerprint"


def test_the_fingerprint_sees_a_screen_that_is_a_package(tmp_path):
    """A screen may be a package, as the analysis is since 2026-12-08. The
    fingerprint globbed sections/ one level deep, so a change inside
    sections/analysis/ left it where it was; caches there still must not
    count."""
    import shell

    package = tmp_path / "sections" / "analysis"
    package.mkdir(parents=True)
    (tmp_path / "a.py").write_text("x = 1\n")
    (package / "__init__.py").write_text("")
    (package / "screen.py").write_text("y = 1\n")
    first = shell._source_fingerprint(tmp_path)

    (package / "screen.py").write_text("y = 2\n")
    second = shell._source_fingerprint(tmp_path)
    assert second != first, "a change inside a screen package went unseen"

    (package / "__pycache__").mkdir()
    (package / "__pycache__" / "screen.cpython-313.pyc").write_bytes(b"\0")
    assert shell._source_fingerprint(tmp_path) == second, \
        "a bytecode cache inside the package moved the fingerprint"


def test_the_fingerprint_sees_a_file_that_only_moved(tmp_path):
    """It hashed `path.name`, so a move between hashed directories was free."""
    import shell

    (tmp_path / "sections").mkdir()
    (tmp_path / "data").mkdir()
    (tmp_path / "app.py").write_text("x = 1\n")
    (tmp_path / "sections" / "home.py").write_text("y = 2\n")
    before = shell._source_fingerprint(tmp_path)

    (tmp_path / "sections" / "home.py").rename(tmp_path / "home.py")
    assert shell._source_fingerprint(tmp_path) != before, \
        "a file moved to another hashed directory left the fingerprint unchanged"


def test_the_fingerprint_ignores_caches_left_inside_data(tmp_path):
    """Two checkouts of one commit have to fingerprint the same.

    `__pycache__` and `.DS_Store` appear in a working copy without being part
    of the app, and walking `data/` would otherwise hash them.
    """
    import shell

    (tmp_path / "data").mkdir()
    (tmp_path / "data" / "library.csv").write_text("name\nx\n")
    (tmp_path / "app.py").write_text("x = 1\n")
    clean = shell._source_fingerprint(tmp_path)

    (tmp_path / "data" / ".DS_Store").write_bytes(b"\x00\x01")
    (tmp_path / "data" / "__pycache__").mkdir()
    (tmp_path / "data" / "__pycache__" / "x.pyc").write_bytes(b"\x00")
    assert shell._source_fingerprint(tmp_path) == clean, \
        "a cache file inside data/ moved the fingerprint"


def test_the_changelog_documents_the_current_release():
    """A changelog that stops before the current version is a stale changelog."""
    import shell

    path = ROOT / "CHANGELOG.md"
    assert path.exists(), "CHANGELOG.md is missing"
    text = path.read_text(encoding="utf-8")
    assert f"[{shell.RELEASE}]" in text, (
        f"CHANGELOG.md has no entry for {shell.RELEASE}, bump the changelog "
        f"when you bump the release")


# --------------------------------------------------------------------------
# Deployment configuration
# --------------------------------------------------------------------------

def test_xsrf_protection_stays_off():
    """It broke every upload on the deployed app, and only there.

    `.streamlit/config.toml` had ``enableXsrfProtection = true``. Locally that
    is harmless: one origin, no proxy, the token validates. On Streamlit
    Community Cloud the app sits behind their proxy, the upload goes to a
    different origin than the one that issued the token, and the upload
    endpoint answers 500 before the request reaches any of this code. So
    nothing appeared in the logs, every test here passed, and the only symptom
    was a user dropping a PDB into the structure section and getting
    "AxiosError: Request failed with status code 500".

    Community Cloud runs every app it hosts with this off. Setting it back on
    turns off file uploads on the deployed app, and nowhere else, which is the
    hardest kind of breakage to find.
    """
    config = (ROOT / ".streamlit" / "config.toml").read_text()
    setting = re.search(r"^\s*enableXsrfProtection\s*=\s*(\w+)", config,
                        re.MULTILINE)
    assert setting, "enableXsrfProtection is not set in .streamlit/config.toml"
    assert setting.group(1) == "false", (
        "enableXsrfProtection is on again; this disables every file upload on "
        "Community Cloud while working perfectly on your machine")


def test_the_upload_cap_is_what_the_manual_says():
    """Two numbers in two files that have to agree, and nothing links them."""
    config = (ROOT / ".streamlit" / "config.toml").read_text()
    size = re.search(r"^\s*maxUploadSize\s*=\s*(\d+)", config, re.MULTILINE)
    assert size, "maxUploadSize is not set in .streamlit/config.toml"
    manual = (ROOT / "MANUAL.md").read_text()
    assert f"{size.group(1)} MB per file" in manual, (
        f"the config caps uploads at {size.group(1)} MB and the manual says "
        f"something else")


def test_nothing_calls_the_deprecated_html_component_directly():
    """One place decides how an iframe is drawn, and it is `shell.embed_html`.

    Streamlit replaced ``st.components.v1.html`` with ``st.iframe`` and says
    it will remove the old one. The deployed app installs whatever Streamlit
    is current, a development machine may be behind, and three screens need a
    real iframe: the home diagram, the amino acid structures and the 3D
    viewer. A second call site that picked the API for itself would be a
    screen that breaks on one of the two versions, silently, because it only
    draws when you open that panel.
    """
    offenders = []
    for path in sorted(ROOT.glob("sections/*.py")) + sorted(ROOT.glob("*.py")):
        if path.name == "shell.py":
            continue
        text = path.read_text(encoding="utf-8")
        for number, line in enumerate(text.splitlines(), start=1):
            code = line.split("#", 1)[0]
            if "components.html(" in code or "components.v1" in code:
                offenders.append(f"{path.name}:{number}")
    assert not offenders, (
        "these call the deprecated component directly instead of "
        "shell.embed_html: " + ", ".join(offenders))


# --------------------------------------------------------------------------
# Dependencies: the lockfile and what the footer reports
# --------------------------------------------------------------------------

def _requirement_names(text: str) -> set[str]:
    """Package names in a requirements file, normalised the way pip does."""
    names = set()
    for line in text.splitlines():
        line = line.split("#", 1)[0].strip()
        if not line or line.startswith("-"):
            continue
        name = re.match(r"[A-Za-z0-9._-]+", line).group(0)
        names.add(re.sub(r"[-_.]+", "-", name).lower())
    return names


def _locked_python() -> str:
    header = (ROOT / "requirements.txt").read_text(encoding="utf-8")
    found = re.search(r"autogenerated by pip-compile with Python (\d+\.\d+)",
                      header)
    assert found, ("requirements.txt has no pip-compile header; it is "
                   "generated from requirements.in, never written by hand")
    return found.group(1)


def test_requirements_txt_is_a_complete_lockfile():
    """With ranges, a rebuild installed whatever was current that day.

    `requirements.txt` used to give minimum versions, so Community Cloud
    picked the newest Streamlit and Biopython on each rebuild while the
    footer fingerprint, which hashes the file, stayed where it was. The app
    could change under an unchanged fingerprint. It is now generated by
    pip-compile from `requirements.in`, and this checks the two things that
    make it a lock: every line is an exact pin, and every direct dependency
    in `requirements.in` is among them. A hand edit that adds a range, or a
    package added to `requirements.in` without recompiling, fails here.
    """
    _locked_python()
    lock = (ROOT / "requirements.txt").read_text(encoding="utf-8")
    loose = [line for line in lock.splitlines()
             if line.strip() and not line.lstrip().startswith("#")
             and not re.fullmatch(r"[A-Za-z0-9._-]+==[^\s;]+", line.strip())]
    assert not loose, f"requirements.txt has lines that are not pins: {loose}"

    wanted = _requirement_names((ROOT / "requirements.in").read_text())
    pinned = _requirement_names(lock)
    missing = wanted - pinned
    assert not missing, (
        f"{sorted(missing)} are in requirements.in but not in requirements.txt: "
        f"recompile with pip-compile, see README.md, 'Updating dependencies'")


def test_the_python_version_is_the_same_everywhere_it_is_named():
    """The lock only installs on the Python it was resolved for.

    pip-compile writes the version it ran under into the header of
    `requirements.txt`, and that is the one source. The deploy instructions,
    the manual and the Dockerfile name it too, because a person or a build has
    to choose an interpreter; this checks they still name the same one. A lock
    resolved for 3.14 does not install on 3.11 (contourpy 1.4.0 needs 3.12 or
    later, measured when the lock was introduced), so a Dockerfile left on the
    old version would fail at its pip step.
    """
    version = _locked_python()
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert f"select Python {version}" in readme, \
        f"README.md's deploy steps do not say to select Python {version}"
    assert f"python={version}" in (ROOT / "Dockerfile").read_text(), \
        f"the Dockerfile does not install python={version}"
    assert f"Python {version}" in (ROOT / "MANUAL.md").read_text(
        encoding="utf-8"), f"MANUAL.md never names Python {version}"


def test_the_footer_versions_are_the_running_ones():
    """The footer is how you learn what Community Cloud actually installed.

    The fingerprint covers the files; it does not cover the interpreter or
    what apt chose for `packages.txt`. `runtime_versions()` reads them from
    the process, and has to agree with what the process has loaded.
    """
    import platform
    from importlib import metadata

    import Bio
    import streamlit
    import shell

    shell.runtime_versions.cache_clear()
    versions = shell.runtime_versions()
    assert list(versions) == ["Python", "Streamlit", "Biopython", "ANARCI"]
    assert versions["Python"] == platform.python_version()
    assert versions["Streamlit"] == streamlit.__version__
    assert versions["Biopython"] == Bio.__version__
    try:
        expected = metadata.version("anarci")
    except metadata.PackageNotFoundError:
        expected = "absent"
    assert versions["ANARCI"] == expected


def test_the_footer_says_absent_when_anarci_is_not_installed(monkeypatch):
    """An install without ANARCI is legitimate, and the footer must not crash."""
    from importlib import metadata

    import shell

    real = metadata.version

    def without_anarci(name):
        if name.lower() == "anarci":
            raise metadata.PackageNotFoundError(name)
        return real(name)

    monkeypatch.setattr(metadata, "version", without_anarci)
    shell.runtime_versions.cache_clear()
    try:
        assert shell.runtime_versions()["ANARCI"] == "absent"
    finally:
        shell.runtime_versions.cache_clear()


def test_the_app_invites_users_to_say_how_they_use_it():
    """The app records nothing about use, so asking is the only signal.

    The GitHub link must open a new issue carrying the version and the public
    warning, like the bug report, and must point to the private route for
    those who have no account or would rather not post publicly.
    """
    from urllib.parse import unquote

    import shell

    url = shell.usage_url()
    assert url.startswith(f"{shell.REPO_URL}/issues/new?"), \
        "usage_url no longer opens a new issue on this repository"
    body = unquote(url)
    assert shell.VERSION in body, "the usage report no longer carries the version"
    assert "public" in body.lower(), \
        "the usage report no longer warns that the issue is public"
    assert shell.CONTACT_EMAIL in body, \
        "the usage report no longer offers the private route"

    mail = shell.usage_mailto()
    assert mail.startswith(f"mailto:{shell.CONTACT_EMAIL}?subject="), mail
    assert shell.VERSION in unquote(mail), "the e-mail no longer carries the version"
    assert " " not in mail, "a mailto link with a raw space breaks in some clients"


def test_the_usage_links_say_where_they_were_clicked():
    """Offered under a result, the links carry the screen in the first answer.

    Screen names contain "&" ("Batch & QC"): unescaped, it would end the
    `body` parameter early and cut the issue short.
    """
    from urllib.parse import parse_qs, unquote, urlsplit

    import shell

    screen = "Batch & QC, batch sheet"
    query = parse_qs(urlsplit(shell.usage_url(screen)).query)
    assert sorted(query) == ["body", "title"], sorted(query)
    assert f"Asked from: {screen}" in query["body"][0]
    assert f"Asked from: {screen}" in unquote(shell.usage_mailto(screen))
    assert "Asked from" not in unquote(shell.usage_url()), \
        "the home page link should not claim to come from a screen"


def test_the_contact_address_agrees_with_the_citation_file(citation):
    """The address is written twice, in shell.py and CITATION.cff; they must agree."""
    import shell

    assert citation["authors"][0].get("email") == shell.CONTACT_EMAIL, (
        f"shell.CONTACT_EMAIL is {shell.CONTACT_EMAIL!r} but CITATION.cff "
        f"says {citation['authors'][0].get('email')!r}")


def test_every_screen_is_reachable_and_version_checked():
    """A screen the router can draw but has not version-checked, or the reverse.

    `app.py` builds its dispatch table from `shell.screen_keys()` by looking
    each key up in the dict it has just version-checked, so a section added to
    `SECTIONS` without a line in `REQUIRED_MODULES` is a `KeyError` on the
    click that opens it, long after the page loaded. This is that click, run
    as a test: it reads the dict out of the source rather than importing
    `app.py`, which would need a Streamlit runtime.
    """
    import ast

    import shell

    tree = ast.parse((ROOT / "app.py").read_text(encoding="utf-8"))
    required = next(
        ast.literal_eval(node.value)
        for node in ast.walk(tree)
        if isinstance(node, ast.Assign)
        and any(getattr(t, "id", "") == "REQUIRED_MODULES" for t in node.targets))

    missing = [key for key in shell.screen_keys()
               if f"sections.{key}" not in required]
    assert not missing, (
        "these screens are reachable from the sidebar but not in "
        f"REQUIRED_MODULES, so opening one raises: {missing}")

    # A screen may be a package, as the analysis is since 2026-12-08: its
    # modules ("sections.analysis.screen") belong to the screen named by the
    # component after "sections.", and are version-checked like the rest.
    orphans = [name[len("sections."):] for name in required
               if name.startswith("sections.")
               and name.split(".")[1] not in shell.screen_keys()]
    assert not orphans, (
        "these screen modules are version-checked but no longer reachable: "
        f"{orphans}")


def test_every_screen_renders_through_the_same_signature():
    """One signature is what lets the router hold no list of the screens.

    `app.py` calls `render(settings)` on whichever module the section resolves
    to. A screen that takes something else fails on the click that opens it
    and nowhere earlier, which is the whole class of break the old `if` per
    section used to hide: it passed each screen its own arguments, so a
    mismatch was invisible until someone navigated there.
    """
    import importlib
    import inspect

    import shell

    wrong = {}
    for key in shell.screen_keys():
        module = importlib.import_module(f"sections.{key}")
        render = getattr(module, "render", None)
        if render is None:
            wrong[key] = "no render()"
            continue
        parameters = list(inspect.signature(render).parameters)
        if parameters != ["settings"]:
            wrong[key] = f"render({', '.join(parameters)})"
    assert not wrong, (
        "every screen must be render(settings), these are not: " +
        ", ".join(f"{key}: {how}" for key, how in sorted(wrong.items())))


def test_the_settings_a_screen_gets_are_not_writable():
    """A screen must not be able to change what the next screen sees.

    The settings belong to the sidebar that collected them. Frozen, so that
    the one screen that reads all three cannot hand a modified set onward by
    accident, which a plain object passed to every screen invites.
    """
    import dataclasses

    import shell

    settings = shell.Settings.defaults()
    assert dataclasses.is_dataclass(settings)
    with pytest.raises(dataclasses.FrozenInstanceError):
        settings.ph = 9.0


def test_the_readme_section_table_is_generated_and_current():
    """The README's section table drifted from `SECTIONS` for several releases.

    It is now written by `tools/readme_sections.py` between two markers, and
    this fails when the file on disk is not what the tool would write, which
    is the only thing that makes "derive it, do not copy it" hold for a file
    nothing imports.
    """
    import importlib.util

    spec = importlib.util.spec_from_file_location(
        "readme_sections", ROOT / "tools" / "readme_sections.py")
    tool = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(tool)

    text = (ROOT / "README.md").read_text(encoding="utf-8")
    assert tool.START in text and tool.END in text, \
        "the README lost the markers around its generated section table"
    assert tool.current(text) == tool.block(), (
        "the README section table is stale, regenerate it with "
        "`python tools/readme_sections.py`")


def test_the_readme_names_every_module_at_the_root():
    """The paragraph under the section table is written out by hand.

    Unlike the table above it, it is prose that groups the modules by what
    they are for, which is worth more than a generated enumeration and is
    exactly why it cannot be generated. So the list stays hand-written and
    this test is what keeps it true: it had already lost four modules,
    `specificity.py`, `tnp.py`, `sabdab.py` and `elsewhere.py`, with nothing
    to say so.

    Only the root is checked. `sections/` is covered by the generated table
    above, and `tools/` is not part of the app.
    """
    text = (ROOT / "README.md").read_text(encoding="utf-8")
    missing = sorted(path.name for path in ROOT.glob("*.py")
                     if f"`{path.name}`" not in text)
    assert not missing, (
        f"README.md names no role for {', '.join(missing)}. Add each to the "
        f"paragraph under the section table, with what it is for, or say "
        f"there why it is not described.")


# --------------------------------------------------------------------------
# The JOSS manuscript's bibliography
# --------------------------------------------------------------------------
# Checked field by field on 2026-11-12. These tests do not re-check the
# references against the literature, which no test can do offline; they guard
# the two failures that do not announce themselves. A citation in `paper.md`
# with no entry behind it renders as a bare key in the compiled PDF, and a
# placeholder left in a field compiles happily and reaches a reviewer as a
# reference with "TODO" in it.
#
# Parsed with a regex rather than with `bibtexparser`, deliberately: ten
# entries do not justify a dependency in `requirements-dev.txt`, and the
# fields this looks at are one per line in this file.

BIB_PATH = ROOT / "paper" / "paper.bib"
PAPER_PATH = ROOT / "paper" / "paper.md"

# Fields without which a reference cannot be followed. `number` is not here:
# some journals have no issue numbers, and demanding one would invite a guess.
REQUIRED_BIB_FIELDS = ("author", "title", "journal", "year", "doi")


def _bib_entries() -> dict[str, dict[str, str]]:
    """Key -> field dict, ignoring comment lines."""
    text = "\n".join(line for line in BIB_PATH.read_text(encoding="utf-8").splitlines()
                     if not line.lstrip().startswith("%"))
    entries = {}
    for block in re.finditer(r"@\w+\{([^,]+),(.*?)\n\}", text, re.S):
        key, body = block.group(1).strip(), block.group(2)
        fields = {}
        for field in re.finditer(r"(\w+)\s*=\s*\{(.*?)\}\s*(?:,|$)", body, re.S):
            fields[field.group(1).lower()] = " ".join(field.group(2).split())
        entries[key] = fields
    return entries


def test_every_citation_in_the_paper_has_an_entry():
    """A missing entry is a bare key in the compiled PDF, not an error."""
    cited = set(re.findall(r"@([A-Za-z][\w-]*)", PAPER_PATH.read_text(encoding="utf-8")))
    defined = set(_bib_entries())

    assert cited, "no citations found in paper.md, the pattern is wrong"
    assert cited <= defined, (
        f"paper.md cites keys that paper.bib does not define: "
        f"{sorted(cited - defined)}")
    assert defined <= cited, (
        f"paper.bib defines entries nothing cites: {sorted(defined - cited)}")


def test_no_bibliography_entry_is_still_a_placeholder():
    """`journal = {TODO}` compiles, and reaches the reviewer as written."""
    offenders = []
    for key, fields in _bib_entries().items():
        for name, value in fields.items():
            if "TODO" in value or "Verify before submission" in value:
                offenders.append(f"{key}.{name}")
    assert not offenders, (
        "these fields are still placeholders rather than verified values: "
        + ", ".join(offenders))


def test_every_bibliography_entry_can_be_followed():
    """Author, title, journal, year and a DOI: enough to find the paper."""
    incomplete = []
    for key, fields in _bib_entries().items():
        missing = [f for f in REQUIRED_BIB_FIELDS if not fields.get(f)]
        if missing:
            incomplete.append(f"{key} (no {', '.join(missing)})")
    assert not incomplete, \
        "these entries cannot be followed to the paper: " + "; ".join(incomplete)
