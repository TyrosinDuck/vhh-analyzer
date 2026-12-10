---
title: 'VHH tool box: a web application for single-domain antibody sequence and
structure analysis'
tags:
  - Python
  - nanobody
  - VHH
  - single-domain antibody
  - antibody engineering
  - developability
  - phage display
  - bioinformatics
authors:
  - name: Jonathan Vaneyck
    orcid: 0000-0003-3095-7420
    affiliation: 1
affiliations:
  - name: Center for Protein Engineering (CIP), InBioS, University of Liège, Belgium
    index: 1
date: 28 October 2026
bibliography: paper.bib
---

# Summary

Single-domain antibodies (VHHs, or nanobodies) are the isolated variable
domains of the heavy-chain-only antibodies found in camelids
[@hamers-casterman1993]. At roughly 120 residues they are an order of magnitude
smaller than a conventional antibody, fold independently, and are produced in
bacteria, which has made them routine reagents in structural biology, imaging
and
diagnostics [@muyldermans2013].

A laboratory that selects VHHs by phage display finishes a campaign holding
sequences, not answers. Which clones are genuinely different rather than the
same
binder resampled? Which carry a deamidation site in a CDR, an unpaired
cysteine,
or a hydrophobic patch that will cost yield? Which are close enough to human
germline to be worth humanising? Which of the genes that express poorly do so
for
a reason visible in their codons? Each of these questions has an established
answer in the literature and a tool somewhere that computes it, and the
practical result is that the work is done by hand, in a spreadsheet, or in a
notebook that only its author can run.

`VHH tool box` answers them in one place, from a sequence. It classifies every
submitted protein and applies antibody-specific analyses only where they mean
something; annotates CDRs and frameworks in IMGT numbering [@lefranc2003] via
ANARCI [@dunbar2016]; scores the camelid hallmark positions and identity to the
closest human germline V gene; flags chemical liabilities and aggregation-prone
regions; measures solvent accessibility, disulfide bonds and antigen-contact
residues when a structural model is supplied; groups panning output into clonal
families by CDR3 identity at a threshold the user sets; back-translates to
*Escherichia coli*-optimised DNA and diagnoses existing genes for rare codons and
GC-rich stretches; extracts VHH sequences from Sanger chromatograms; and plans
a
restriction cloning between two plasmids. It runs in a browser, requires no
installation, and stores nothing.

# Statement of need

The analyses above are individually well established and collectively
inaccessible. ANARCI numbers a domain but says nothing about developability;
developability predictors are built for therapeutic IgGs and assume a VL
interface that a VHH does not have; codon optimisers are generic and do not
know
that the sequence is an antibody; and none of them read a chromatogram. A
researcher who wants all of it either installs five tools with incompatible
inputs or, far more commonly, does part of it and skips the rest.

`VHH tool box` is written for that researcher: someone who has just finished a
panning campaign, has between one and a hundred sequences, and needs to decide
what to order, express and keep. Its design follows from that use:

**Every number states how far to trust it.** The aggregation score is a stated
composite of charge, hydrophobicity, β-propensity and gatekeeper residues, not
an
implementation of a parameterised predictor, and says so. The triage table
carries no composite score, deliberately: weighting a deamidation site against
three divergent framework positions depends on what the VHH is for, and a
single
number would hide that choice behind a decimal point. Where a value is
theoretical, the interface says it is theoretical.

**A published predictor and a resemblance score are not displayed as the same
kind of thing.** Polyreactivity is scored with the logistic regression of
Harvey et al. [@harvey2022], whose fitted weights are shipped and whose
published scores the implementation reproduces, and the interface says which
annotator produced the CDRs it was given, because the model was trained on IMGT
boundaries and a sequence whose CDRs cannot be placed is left unscored rather
than scored approximately. Beside it, resemblance to published
polystyrene-binding peptides [@kumada2006; @vodnik2012; @hu2016], a class of
reagent reviewed by Mao et al. [@mao2024], is reported as a percentile against
a naive library and labelled uncalibrated in every row, because no dataset
labels VHHs for adsorption on plastic; the two are kept in separate views and
never combined into one index. A third view places each sequence against the
developability guidelines of the Therapeutic Nanobody Profiler
[@gordon2026], reporting the two metrics that follow from sequence and naming
the three that need the authors' own patch implementation rather than
approximating them, and a fourth searches a dated snapshot of the single-domain
entries of SAbDab [@schneider2022] for a solved structure of the same
sequence.

**Antibody assumptions are not applied to non-antibodies.** Each sequence is
classified, and a protein that is not a variable domain receives the generic
analyses only. Applied indiscriminately, the canonical-pair logic reports hen
lysozyme's eight ordinary cysteines as eight free thiols; such a result is
worse
than no result, because it is confident.

**What a structure can measure is not inferred from sequence.** When a PDB,
mmCIF or AlphaFold model is supplied, SG–SG distances replace the
canonical-pair
assumption, relative solvent accessibility distinguishes a buried liability
motif
from an exposed one, hydrophobic patches are found by spatial contiguity rather
than by a sliding window over the sequence, and interface and epitope residues
are computed from the change in accessibility on binding, which sequence cannot
provide at all.

The software is in routine use at the Center for Protein Engineering,
University
of Liège, where it replaced a set of private notebooks. It is distributed under
the MIT licence, documented in a user manual that states the limits of every
analysis, and covered by an automated test suite.

# Implementation

`VHH tool box` is written in Python and built on Biopython [@cock2009] for
sequence and structural operations, ANARCI [@dunbar2016] for IMGT numbering,
FAMSA [@deorowicz2016] for multiple alignment, `logomaker` [@tareen2020] for
sequence logos, and Streamlit for the interface. Relative solvent accessibility
is computed with the Shrake–Rupley algorithm and normalised by the residue
maxima
of Tien et al. [@tien2013]; the codon adaptation index follows Sharp and Li
[@sharp1987] against a measured *E. coli* usage table. The synthetic-sequence
generator draws on a position-frequency matrix derived from PLAbDab-nano
[@plabdabnano].

The analysis logic is held in modules that import nothing from the interface.
`vhh_core.py` and the computation modules behind each screen expose the
analyses as ordinary functions, callable from a script or a notebook with no
Streamlit process running; a screen draws and does not compute, and everything
cached sits in one module of its own. Because those functions are a public
interface rather than an implementation detail of the screens, changing the
signature of one of them is treated as a breaking change and a major release
even when the application looks identical.

The browser deployment is a convenience rather than the artifact. The
repository installs and runs locally with `pip install -r requirements.txt`
and `streamlit run app.py`, or from the supplied `Dockerfile`. The lockfile is
generated by `pip-compile` from a file of version ranges and pins every
transitive package, so a local installation resolves to the versions the
deployed instance runs; the file of ranges is provided for other interpreters.
ANARCI needs the HMMER binary and is optional: without it the application
falls back to a regular-expression annotator, says so in the interface, and
names the annotator in every table whose numbers depend on it. The test suite
is run with `pytest` and combines unit tests of each analysis module, several
of them against synthetic data with known answers, with smoke tests that drive
every screen. The provenance page is generated from the code rather than
maintained beside it: it lists every numerical constant in the application
with its value, its basis and its source, and a test fails if a constant
reaches the code and neither that register nor an explicit declaration that it
carries no scientific claim.

# AI usage disclosure

Generative AI was used both in the development of this software and in the
preparation of this manuscript. The assistant used was [Claude, Anthropic,
models CONFIRM WHICH AND WHEN], through [CONFIRM: the claude.ai interface and
Claude Code]. Its use covered three areas: drafting and refactoring
application code and its test suite; drafting documentation, including
`MANUAL.md` and `CHANGELOG.md`; and drafting and editing the text of this
manuscript.

Three things were not delegated. The scientific scope of the software, the
choice of which analyses to implement and which to refuse, and the decision in
each case to report two disagreeing methods rather than one reconciled number
are the author's. Every numerical constant in the application was either
verified against a primary source and recorded on the provenance page with
that source, or left as a manual entry; none was taken from a model's output.
The laboratory data used to validate the gel quantification and the instrument
readers are the author's own measurements.

The author reviewed, edited and validated all AI-assisted outputs, runs the
test suite before each release, and takes responsibility for the content of
the software and of this manuscript.

# Acknowledgements

The author thanks colleagues at the Center for Protein Engineering for testing
the application and reporting defects.

# References
