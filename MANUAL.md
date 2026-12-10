# VHH tool box, user manual

A browser-based workbench for single-domain antibodies. Nothing to install, no
code
to write: you paste sequences or drop files, and it gives you characterization,
sequencing read-back and cloning plans.

This manual describes every screen and, just as importantly, what each number
means
and how far you should trust it.

---

## 1. What it does, and what it does not

**It does** compute descriptors from an amino-acid sequence, annotate CDRs and
frameworks, read VHHs out of Sanger chromatograms, plan a restriction cloning
between two plasmids, and (if you upload a model) measure on a structure what
the rest of the app can only infer from sequence.

**It is built around VHHs, but it accepts any protein.** Each submitted sequence is
classified. Conventional VH domains get the same full analysis as VHHs,
labelled
as VH. For everything else, the analyses that are not antibody-specific (mass,
pI, extinction coefficient, charge, hydrophobicity, secondary-structure
propensity, aggregation, chemical liabilities, codon-optimised DNA, fusion
constructs) run on all of them.
Only the VHH-specific tabs are skipped for the rest. A mixed submission works:
see
§3.1c.

**It does not** predict structure, affinity, expression yield or immunogenicity.
Apart from the structure section (which measures a model **you** supply, and
never produces one) every value it reports is derived from sequence alone.
Treat the
output as triage: it tells you where to look, not what will happen at the
bench.

Three things are worth stating plainly before you rely on any number:

- The physico-chemical values are **theoretical**. Confirm the isoelectric point by
  IEF or cIEF and the extinction coefficient against a measured A280 before
using
  them quantitatively.
- The secondary-structure output in the analysis section is a **composition-based
  propensity**, not a structure prediction. For real secondary structure, run
DSSP
  on a model. Uploading that model to §4 gives you the accessibility, the real
  disulfides and the interface, but not a DSSP assignment.
- The cloning section is a **design check**. It verifies that your construct would
  encode what you intend; it says nothing about ligation efficiency or whether
the
  protein will express.

---

## 2. Getting around

The app opens on a home page with twelve sections, sorted into four groups by
what they work on, drawn two by two. The sidebar carries
the same twelve entries under the same group names, plus a **Home** button at the top and,
below the divider, the **Manual** you are reading, the **Guides** (§2.2), a
**Reference** screen and a **Provenance** register, available from every
screen.

Below the cards, the home page offers the manual, the guides, and
**💻 Install on your computer**, which opens on GitHub a step-by-step guide to
running the app on your own Windows or Mac computer, for when the connection
is too slow for the online version (§14).

In the sidebar each group folds. Arriving on a screen opens its group and
closes the others; the home page and the screens below the divider open none,
since the home page shows every section as a card. A group you open or close
by hand stays that way until you change screen. Opening or closing one reruns
the screen you are on, as any other click does.

The **Manual** screen opens on the whole manual in one page, which your
browser's find (Ctrl/Cmd+F) can search from end to end. The **Show** selector
at its top narrows it to one section, with buttons to the previous and next
one; *Everything, in one page* at the top of the same selector brings the
whole manual back. **Download (Markdown)** saves it as a file.

| Group | Section | Use it for |
|---|---|---|
| **Protein**, the amino-acid sequence and its fold | 🔬 **Sequence analysis** | characterizing VHH sequences you already have |
| | 🧊 **Structure** | a PDB or AlphaFold model: what is measured rather than guessed |
| | 📚 **Sequence library** | the sequences you keep coming back to, public or your own, ready to send to any of the others |
| **DNA**, reads, coding sequences and plasmids | 🧪 **Sanger sequencing** | pulling VHH sequences out of `.ab1` files |
| | 🔧 **Gene diagnosis** | checking coding sequences that already exist, and lowering GC where it runs high |
| | 🧬 **In-silico cloning** | moving a VHH from one vector into another |
| **Bench**, what goes into the tube | 🧂 **Buffers & media** | what to weigh for a buffer or a medium, at any volume and concentration, with the hydrate you have |
| | 🔲 **Plates & dilutions** | what to pipette for a dilution series, and which well holds what, as a sheet for the bench |
| | 🦠 **Phage & panning** | the titre of a phage stock, how much of it a round of panning takes, and the report that leaves with a selection |
| **Analytics**, the purified lot and the readings taken on it | ⚗️ **Batch & QC** | concentration from an A280, mass identity, how much labelling reagent to add, coupling two proteins, unit conversions, what each purification step recovered, how much culture a target takes, the batch sheet, and a year of batch sheets side by side |
| | 📏 **Gel quantification** | the lanes and bands of an SDS-PAGE gel image: molecular weights from the marker, relative areas, faint and saturated bands |
| | 📈 **Curves & spectra** | spectra and ramps exported as text, one or several overlaid: A260, A280 and the A280/A260 ratio of a UV spectrum, the maxima and minima of a CD spectrum beside the bands of reference secondary structures, the Tm of a thermal melt by CD, fitted and normalised, and a fit of any x, y data to a model of a fixed list, with example files for each |
| *no group*, below the divider | 🧭 **Guides** | a question, such as a Sanger screening, turned into the steps that answer it, §2.2 |
| | 📐 **Reference** | the genetic code and the twenty amino acids, looked up rather than worked out |
| | 🔎 **Provenance** | every constant the app computes with, what it is worth, and where it came from |

Each group has its own colour, a blue, a green, an orange and a purple, used
for the group titles on the home page, for the edge of each group in the
sidebar, for the **Open** button of each card on the home page, and for the
boxes of the diagram under **How the sections fit together**. The colour is never the only cue: the group name is
always written next to it. The text on the buttons is white, and the green,
the orange and the purple are dark enough for it to meet the WCAG 2.1 AA
minimum of 4.5:1 for normal text.

**Inside a screen, navigation has up to three levels, and each looks
different.** Taking the Repertoire family of the analysis screen as an example:

| Level | What it picks | How it looks |
|---|---|---|
| 1. The view bar | what the screen shows: the six analysis families, or the views of Batch & QC, Structure, Buffers & media, Plates & dilutions, Phage & panning, Reference and Provenance | a row of pills, the chosen one filled with the screen's group colour and written in white |
| 2. Tabs | a part of that view, *Natural VHHs* or *Closest structure* | larger bold labels on a tinted band, the chosen tab underlined in the group colour |
| 3. Tabs inside a tab | a part of that tab, *Unusual framework residues* or *Your set vs the natural repertoire* | small outlined chips, the chosen one tinted |

The colour is that of the screen's group, so the navigation of a Bench screen
is orange, that of an Analytics screen purple and that of a Protein screen
blue; the manual, the guides, the
reference and the provenance screens, which belong to no group, use the app's
blue. A plain row of radio buttons, as in *From the analysis section / Paste
one here* on Batch & QC, is not navigation: it is an option of the
calculation below it, and keeps the ordinary radio look. Tab labels keep the
text colour of the theme rather than the group colour, because the green, the
orange and the purple as text on the dark theme's background fall below 4.5:1; the
underline and the tint mark the chosen tab instead.

A new screen opens at its top, whichever button took you there. Staying on
the same screen, by moving a control or pressing a button that does not
change screen, keeps the page where it was.

**Settings are kept for the whole session.** A threshold, a choice, a number
typed into a field or the view a screen was left on stays as you set it when
you go to another screen and come back: setting the CDR3 identity threshold of
the clonal families to 90%, looking at the home page and returning finds it at
90%, not back at its default. This lasts until the browser tab's session ends,
which closing or reloading the tab does, and nothing of it is written anywhere
(§13). The three settings in the sidebar of the analysis screen, pH, profile
window and annotation method, were the exception until 2026-12-04: they are
drawn on that screen alone, and leaving it took the widget away and the
setting with it, so a pH set to 6.0 was back at 7.4 on return. They are kept
like everything else now.

Two kinds of setting go back to their default on purpose, when what they were
set for changes:

- **A default taken from your input.** The molar mass and the extinction
  coefficient in Batch & QC start from the protein picked, the vector length in
  the ligation calculator from the vector loaded, the chain of interest in
  Structure from the file uploaded, and a few switches from how many sequences
  are loaded, such as **Plot every sequence**. A value you typed is kept as
  long as that input is the same, and replaced by the new default when it
  changes, so that a molar mass typed for one protein is never shown against
  the next one.
- **A choice among your own items.** Picking one of the loaded sequences, one
  of the reads or one of the chains is kept as long as it is still offered.
  Loading one more sequence does not undo it; removing the one picked falls
  back to the first.

A setting of this kind changed while you were on another screen, for instance
by loading other sequences, is noticed when you come back to its screen.

The app follows your system's light or dark setting. To choose one regardless
of the system, open the **⋮** menu at the top right and pick **Light**,
**Dark** or **System**; the choice is kept by your browser, not by the app.

The groups say where to look, not in which order to work. Data crosses them in
both directions: Sanger sequencing (DNA) feeds the analysis (Protein), the
library (Protein) sends DNA straight to gene diagnosis, and the analysis feeds
the cloning and Batch & QC. The diagram on the home page shows those paths.

They are connected rather than separate. The sequencing section writes into the
analysis input; the analysis input is what the cloning section offers as an
insert;
the analysis section's **DNA** tab hands its back-translated sequences to gene
diagnosis in one click; the library feeds proteins to the analysis and DNA to
gene
diagnosis; and the structure section reads the analysis input, so a model can
be
annotated against the full-length sequence it came from. Each section still
works
entirely on its own.

Inside the analysis section, the views are grouped into six families chosen
with a
selector across the top, see §3.0, which also explains why it is a selector and
not another row of tabs.

### 2.1 Every figure and table comes with its numbers

Throughout the app, a figure or a table carries a CSV of the data it was drawn
from, either as a button beside it or, where a tab draws several views of one
computation, as a single button in that tab holding exactly those rows. A
figure read off the screen is a figure you cannot put in a statistic; the point
of the download is that the curve in a manuscript and the number in a table can
come from the same file you keep.

The rule the code follows, which is what makes the download worth having: the
drawing and the CSV come from **one call**. The plot functions ask for their
numbers and are handed a frame; they do not compute their own. A download that
recomputed the same thing would agree with its figure until one of the two was
edited, and nothing would say which one you were holding.

Three figures have no table behind them and say so rather than offering a
substitute: the alignment and the sequence logo are drawn from the alignment
itself, which is offered as FASTA (the logo also offers its position matrix),
and the 3D viewer is a structure, which is the file you uploaded. A picture of
letters is not data a CSV carries better.

Where a figure's numbers are theoretical or derived rather than measured, the
CSV carries the same caveat as the screen: a titration curve is Biopython's
charge model on the composition, not the charge of your protein in your buffer,
and a per-residue profile is a sliding-window mean, so a value is not a
property of the residue it sits on. The column that says which window was used
travels with the file for that reason.

### 2.2 Guides: from a question to the screens that answer it

The sections are organised by tool, which is the right shape for finding a
tool and the wrong one for somebody who arrives with a question. Somebody who
has just received the `.ab1` files of a screening wants to know which
distinct VHHs came out of it and what they are like; the answer is spread
over the sequencing section and four families of the analysis, and nothing in
the tools themselves says in which order to visit them.

The **🧭 Guides** screen, below the divider and behind the *Follow a guide*
button of the home page, writes that order down. Pick a question, and the
screen shows:

- the route, the screens the path crosses, in one line;
- each step, numbered, with what to do, where it happens written as
  *screen › family › tab*, and in a line or two why it matters;
- a **Go there** button on each step.

**Go there** opens the step's screen and, on the analysis screen, the step's
family and the tab inside it. On Batch & QC and Structure, the two screens
with a view selector of their own, it opens the step's view. The tab is opened once: clicking another tab
afterwards works as usual, and coming back to the family later without a
guide opens it on its first tab, as it always did. Selecting the tab needs a
Streamlit recent enough to accept it, which the pinned one is; with an older
one the family opens on its first tab and the step's *screen › family › tab*
line says where to click. Steps marked *optional* can be skipped without
changing what comes after. A note under the steps says which settings the path leaves at their
defaults.

The question you picked stays picked while you are away on a step's screen,
so coming back after step 2 offers step 3 and not the first guide's steps.

A guide adds nothing that the sections do not already do and moves nothing:
every step happens on the screen it always happened on, and the sections work
exactly as before for somebody who never opens a guide.

**What keeps a guide true.** A guide is not written as prose. Each step names
its screen by its key, and its family, tab or view by key too, and the labels
you read are looked up from the sidebar, the family selector and the view
selector each time the screen is drawn. The test suite checks every
step against the screens, families, tabs and views the app actually has, so
renaming one of them fails the tests rather than leaving a guide that sends
you to something that no longer exists. No step points at the Structure
section's interface view, which is drawn only when a binding partner is
selected; a test keeps it that way. The guides themselves are in `guides.py`;
the screen lists the ones there are, so this manual does not repeat the list.

From a notebook:

```python
import guides as gd
import shell

labels = shell.screen_labels()
for step in gd.GUIDES["sanger_screening"].steps:
    print(gd.location(step, labels, shell.ANALYSIS_FAMILIES), "|", step.action)

# An empty list means every step resolves.
gd.problems(gd.GUIDES, labels, shell.ANALYSIS_FAMILIES)
```

---

## 3. Sequence analysis

### 3.0 How the analysis is laid out

The analysis produces twenty different views of a set of sequences. Showing
them as one tab each made two problems at once: nobody could find anything, and
**Streamlit executes the body of every tab on every interaction**: including the
tabs you never open. Moving one slider redrew every one of those figures.

So the views are grouped into six **families**, chosen with the selector across
the
top. Each family answers one question:

| Family | The question |
|---|---|
| 🎯 **Triage** | Which of these do I keep? (§3.2b, §3.2c) |
| 🔍 **Identity** | What is each sequence? (§3.3–3.6) |
| ⚠️ **Developability** | Will it behave? (§3.7–3.8, 3.8b, 3.8c, 3.8d) |
| 🔗 **Comparison** | How do they compare with each other? (§3.9, 3.10, 3.12) |
| 🌍 **Repertoire** | How do they compare with what is known? (§3.11, 3.11b, 3.11c) |
| 🧪 **Outputs** | What do I make from them? (§3.13–3.16) |

Only the selected family executes. That is the whole point of a selector rather
than nested tabs, Streamlit would run the bodies of nested tabs too. The
effect,
on seven sequences:

| | Time |
|---|---|
| First display after **Analyze** | 1.7 s |
| 🎯 Triage | 0.3 s |
| 🔍 Identity | 5.8 s |
| ⚠️ Developability | 2.1 s |
| 🔗 Comparison | 9.1 s |
| 🌍 Repertoire | 3.3 s |
| 🧪 Outputs | 0.9 s |

Before this, every analysis paid all of it at once: roughly twelve seconds
before
anything appeared, on every single interaction. Comparison is still the
expensive
one, because it carries the alignment, the logo and the identity matrices, but
you
only pay for it when you ask for it, and the cost has stopped being silent.

Repertoire sits in its own family rather than inside Comparison for the same
reason: it is a different question (your sequences against a reference set of
natural VHHs rather
than against each other), and keeping it separate takes Comparison from 14 s to
9 s.

Inside a family, the views are still tabs, there are at most five, and they are
cheap relative to the family itself.

### 3.1 Giving it sequences

Three ways in:

- **Paste** into the text box: FASTA, or a bare sequence, or several bare sequences
  separated by blank lines. Whitespace, digits and gap characters are stripped.
- **Upload a FASTA file** with the uploader on the right.
- **Load example** fills the box with three published VHHs (caplacizumab, cAbLys3 and Nb80) so you can see what every tab looks like before committing your own
  data. They come from the library (§10), where their PDB entries are given.

**Nothing runs until you click Analyze.** Load example, an upload and the
generator's *Send to the analysis above* fill the box and wait. If you change
the text after a run, the results are withdrawn, with a line asking you to
click Analyze again, rather than left under a text they no longer describe.
Sequences sent on purpose from another screen (Sanger sequencing, the
library, Structure, or a reloaded session file) run at once, since sending
them was already the decision, and the screen looks as it does after
Analyze. Until 2026-12-08 the analysis ran on whatever
the box held and Analyze only committed what had been typed, which is also
all ⌘ + Enter does; that shortcut is no longer offered as an alternative.

A progress bar runs directly under the button while the analysis is working,
and is
replaced by a line that stays, which matters more than it sounds, because on a
handful of sequences the analysis itself takes a fraction of a second and a bar
that cleared itself would leave no evidence anything had happened.

That line reports **two** numbers, and the gap between them is the honest
picture:

- *characterised in …* (the physico-chemical analysis and the CDR annotation. Typically well under a second. - *page built in …*) everything, including every figure. Streamlit re-executes
  the whole script on each interaction, so all the tab bodies render whether
you
  open them or not: the alignment, the logo, the identity matrices, the
  aggregation profiles, the plasmid maps. On a fresh set of six sequences this
is
  routinely a hundred times the analysis time.

So when the bar fills and Streamlit's own spinner (top right, fixed position,
not
movable) keeps turning, that second number is what it is still working on. A
second run over the same sequences is far quicker: the figures are cached.

**Limits.** Up to 50 sequences per run, each between 25 and 1500 amino acids, and
12 000 residues in total across the submission. Anything outside that is
rejected
with a message naming the offending sequence.

The total-residue ceiling is the one that may surprise you: one long protein is
cheap to analyse, fifty of them are not, and on Community Cloud the instance is
shared with whoever else is using the app at that moment. Split a large
submission
rather than working around it.

A sequence containing a non-standard residue (B, X, Z) is rejected by
name, and so is a stop, written `*` or `.`, with the suggestion of sending the
read through the Sanger screen instead. Fix or remove it rather than letting
it through. Until 2026-12-04 the stop was the one case where this was not
true: whitespace, digits and gap characters are stripped before the alphabet
is checked, and the stop was stripped with them, so a read that stopped
halfway came through as a shorter protein with the two halves joined, and
nothing said so.

**Clearing the box.** The 🗑️ **Clear** button empties the sequence field in one
click instead of selecting everything by hand. It is greyed out when the box is
already empty, and it also resets the file uploader, so re-selecting the same
FASTA after clearing works, which it would not if the uploader still thought it
had already handled that file.

### 3.1b Generating synthetic VHHs

The panel **Generate synthetic VHH sequences** builds sequences that look like
real
VHHs without being any of them. Useful for negative controls, for benchmarking
a
pipeline, or for testing this app itself.

**How it works.** Frameworks are sampled position by position from an IMGT
position-frequency matrix built from real VHHs. CDRs are drawn at random, with
lengths taken from the same reference set.

**The reference set.** The bundled matrix comes from **PLAbDab-nano** (OPIG,
University of Oxford), numbered with ANARCI against the
alpaca germlines by `tools/plabdab/build_matrix.py` (§3.11c). As shipped in
November 2026 it holds 1958 unique VHH sequences over 212 IMGT positions with a
median support of 1890 sequences per position, from an export downloaded on
16 November 2026 whose newest sequence is dated April 2024. Those two dates are
both true and neither follows from the other: PLAbDab-nano is self-updating,
and the file fetched in November 2026 carried nothing published after April
2024. The panel states all of it, read from the file
so that it stays true across a rebuild, because a
frequency is
only as good as the number of sequences behind it.

> *PLAbDab-nano: a database of camelid and shark nanobodies from patents and
> literature*, [doi:10.1093/nar/gkae881](https://doi.org/10.1093/nar/gkae881).
> PLAbDab-nano is freely available to download and query at
> <https://opig.stats.ox.ac.uk/webapps/plabdab-nano/>. **Please cite it** if you
> publish work based on sequences generated here. What this app bundles is an
> aggregate position-frequency matrix; the sequences themselves are not
> redistributed.

**Controls.**

| Control | Effect |
|---|---|
| Frameworks | `sample` draws each position from its frequency column, giving a different framework each time; `consensus` takes the most frequent residue, giving one canonical framework |
| CDR residues | `natural` uses the reference set's own CDR composition; `no_cys` is uniform over 19 residues; `uniform` is all 20 |
| Enforce camelid hallmarks | resamples IMGT 42/49/50/52 until the tetrad is camelid |
| Allow cysteines in frameworks | off by default, see below |
| Fix the CDR lengths | otherwise lengths come from the reference distribution: CDR1 and CDR2 around 8, CDR3 a mean of 17 over a range of 2 to 30 |
| Random seed | the same seed always gives the same set, so a benchmark is reproducible |

Generated sequences download as FASTA, or go straight into the analysis above.

**Three things to know before using the output.**

*Positions are sampled independently.* Real frameworks have correlated positions (a residue at one site constrains another) so a combination that never co-occurs in
nature can come out. The hallmark tetrad is the usual casualty, which is why it
is
enforced by default.

*Cysteines in frameworks are off by default.* About 2% of the reference sequences
carry a cysteine at IMGT 50, where it pairs with a cysteine in a CDR. With
randomly
generated CDRs that partner does not exist, so such a residue would be left as
an
orphan thiol.

*These are synthetic sequences.* Nothing here predicts that they fold, express or bind
anything. They are statistically plausible strings, and that is all.

A check worth running: generate a set and send it through the analysis. What
it should show is a set that looks like the matrix it came from, not a set
that is uniformly canonical, and an earlier version of this section claimed
the second. Measured on the bundled matrix, 500 sequences over five seeds:
molecular weights run from 12.3 to 15.7 kDa, with 40% of them between 13.5
and 14, and the **regex** annotator fails on 37% of them, naming the anchor
it could not find, most often the FR4 `WGxGTxVTVSS`, the FR3 `RFTIS`-like
motif or the FR2 `WxRQ`. That is the generator doing its job: the matrix has
a position-by-position distribution and no notion of a motif, so sampling it
independently per position breaks the anchors the regex scanner looks for,
roughly as often as the matrix says those positions vary. ANARCI, which
numbers rather than matching motifs, is the annotator to use on a generated
set; its acceptance rate on this matrix has not been measured for this
manual, so no figure is quoted for it here. The sanity check is that the
lengths and the hallmark tetrad follow the matrix, which the generator can be
asked to enforce, not that every sequence passes a scanner built for real
scaffolds.

### 3.1c What kind of sequence is this?

Every submitted sequence is classified before anything else runs, because the
app
has to know which analyses legitimately apply to it. There is no structure
here, so
the decision is made from the sequence alone:

1. **ANARCI numbering succeeds** → the sequence is an immunoglobulin variable
   domain, and ANARCI also reports whether the chain is heavy (H) or light
(K/L).
2. For a **heavy-chain** domain, the FR2 hallmark tetrad separates a VHH from a
   conventional VH.
3. **ANARCI fails** → not a variable domain. Everything generic still applies.

That gives six verdicts, shown in the `type` column of the Properties table:

| Verdict | What happens |
|---|---|
| **VHH** | everything runs |
| **V domain, VHH/VH ambiguous** | everything runs, with a caution (1/4 hallmarks usually means a humanised VHH or a VH-like construct | | **Conventional VH** | everything runs, labelled VH throughout) see below |
| **Light-chain V domain** | antibody-specific tabs skipped |
| **Contains a V domain** | the chain is cut into its domains, each domain is analysed on its own, and the chain itself keeps the whole-protein readings. Either more than one V domain, or one covering less than 80% of the sequence. See §3.1d |
| **Other protein** | antibody-specific tabs skipped |

**A conventional VH gets the full analysis.** Most of what this app calls "the
VHH analysis" is not camelid-specific at all: IMGT numbering, the CDR windows,
germline assignment, humanness and CDR3 grouping are exactly the same operation
on a VH. Withholding them would have been an arbitrary restriction, so a VH
goes
through all of it, with a `type` column in every per-sequence table saying
which
is which, and a notice at the top naming the VH sequences.

Exactly two readings are genuinely camelid, and both are flagged where they
appear rather than used to gate everything else:

- **The FR2 hallmark tetrad.** On a VH a score of 0/4 is simply what a VH looks
  like, not a defect. The row is still shown, because seeing `VGLW` next to a
  camelid `FERF` is the clearest possible illustration of the difference.
- **The additional CDR1–CDR3 disulfide.** The pattern matched against is a
  camelid one. On a VH, an extra cysteine pair is reported as unverified rather
  than as the known VHH motif. The canonical IMGT 23/104 disulfide is the same
in
  both and applies to either.

Humanness on a VH behaves as you would expect and the app says so: a high
framework identity to a human germline is expected rather than informative, and
the hallmark rows are not a humanisation decision there, since a VH already
carries the VH residues.

When something that is **not** a heavy-chain domain is submitted, a notice
names
each sequence and says why. The tabs that skip them (**CDR / Framework**,
**Hallmarks & germline** including humanness, **Clonal families**, and the
disulfide section of **Liabilities**) say so rather than quietly showing a
shorter list.

**Two behaviours worth knowing.**

*Cysteines are judged differently.* For a VHH the app expects exactly one
intradomain disulfide between FR1 and FR3, and flags anything else as a
possible
free thiol. That rule is wrong for any other protein, lysozyme's eight
cysteines
form four ordinary disulfides and are not eight liabilities. So for a non-VHH
the
app falls back to the only thing that holds generally: an odd number of
cysteines
guarantees at least one unpaired thiol; an even number tells you nothing
without a
structure.

*The alignment defaults to the antibody domains.* Aligning a 1200-residue protein
against 120-residue VHHs produces a figure that is mostly gaps, and a logo to
match. So the **Alignment** tab aligns the heavy-chain subset by default (VHH
and VH together, which align perfectly well) with a checkbox to include the
rest. If
nothing in the submission is an antibody domain, it aligns what you gave it.

### 3.1d Multi-domain constructs: bivalent, biparatopic, and fusions

A bivalent or biparatopic VHH is one chain carrying two variable domains joined
by a linker, usually with a tag on one end. Every VHH-specific reading in this
screen is written for a single domain, so a construct submitted whole used to be
classified **Contains a V domain** and dropped out of all of them. Correct for
the chain, useless at the bench.

**What happens now.** The chain is cut into its pieces and each variable domain
is added to the run as a sequence of its own, named `<submitted>_D1`, `_D2` and
so on, in order from the N-terminus. From there a domain is an ordinary
sequence: it is annotated, its CDRs and hallmarks are read, it gets a germline
and a humanness score, it goes into the alignment, the identity matrix and the
clonal families. The submitted chain stays in the run as itself and keeps the
readings that are valid for a whole protein: mass, pI, extinction coefficient,
charge, aggregation, liabilities, codon-optimised DNA.

Nothing has to be switched on. Any submitted sequence that classification calls
a fusion is dissected, so this covers a VHH fused to something that is not an
antibody domain at all, not only VHH-linker-VHH: the VHH part is analysed, and
the whole thing is characterised as a protein.

**How the cut is made, and why it is not a guess.** ANARCI numbers every
variable domain in a sequence, not just the first, and reports where each one
starts and ends. The linker is then what is left between two domains, by
subtraction. Measured, on caplacizumab fused to cAbLys3 through five linkers
from a direct fusion to (EAAAK)3: both domains found every time, and the
recovered stretch between them equal, residue for residue, to the linker that
went in. The test that checks this is
`tests/test_constructs_dissect.py::test_both_domains_found_and_linker_recovered`.

Without ANARCI the regex scanner finds the same domains on a canonical
scaffold, but it places the N-terminal end of a domain at the conserved
cysteine minus 22 residues, which is where IMGT numbering puts the start of a
framework and not a measurement of your sequence. A few residues of framework
then land in the linker, or, at the start of the chain, in a stretch marked
unassigned. The panel says which of the two produced the segments, `exact` or
`approximate`, and the app on vhh-tools-app.org has ANARCI.

**What that costs the per-domain table, with the number attached.** Every
value in it is computed on the delimited domain and not on the chain, which
is the point of the table and also its trap. Run the regex scanner on
cAbLys3, a plain single-domain VHH with no linker and no tag, and the first
ten residues fall outside the domain: the chain is 13992.2 Da and pI 4.68,
the domain 13079.3 Da and pI 4.87. The panel computes that difference and
prints it rather than saying "approximate", because the mass check in §5.2
compares a measured mass inside 2 Da, which is 450 times smaller than the
gap. Use the whole-chain figures for anything you weigh.

With ANARCI there is no gap: it places both boundaries from the numbering, so
the domain is the chain and the panel says nothing, because the message is
gated on residues actually falling outside a domain rather than on which
annotator ran. This is therefore something to know about a local installation
without HMMER, and not about vhh-tools-app.org, which has ANARCI.

**Overlapping domains are refused rather than renumbered.** The segment
coordinates are built by walking the pieces end to end, which is the chain's
own numbering only while the domains partition it. If two ever overlap, every
segment after the overlap would sit at a position the chain does not have and
the protease sites would be filed under the wrong segment. The panel says so
and tells you to read the per-domain table and ignore the positions. The
regex scanner cannot produce an overlap; whether ANARCI ever does on a tandem
construct has not been established, which is why this is a guard and not a
repair.

**What the panel shows.** A schematic of the construct drawn to scale, the
segment table with every piece and its coordinates, how the length splits
between domains, linker and tags, and the whole chain's mass, pI and extinction
coefficient.

Linkers and tags are named by matching against the same lists the **Constructs**
tab builds from, so a tag added there is recognised here. **A stretch that
matches nothing is labelled `unassigned`, not guessed at.** It is not called a
linker because it sits where a linker would.

**Protease sites outside the domains.** The panel lists the predicted cleavage
sites that fall in a linker or a tag rather than in a domain. This is the one
place a per-domain analysis cannot look, and it is where a construct is cut in
practice. Most of what it finds are the generic trypsin and chymotrypsin motifs
any sequence carries; the ones worth reading are the high-scoring recognition
sites. Note that a rigid (EAAAK) linker carries a lysine per repeat, so it is
not inert here, where a (GGGGS) linker is.

Every protease figure in this panel comes from **one pass over the whole
chain**, not from a pass per segment. A motif's rule reads the residues around
it, the trypsin rule for instance declining to cleave before a proline, so
cutting the sequence into segments first would answer differently on each side
of every junction. The segments decide what is displayed, not what is computed.

**Where the chain and the isolated domain disagree.** Each domain is read
twice: once inside the submitted chain, and once as the separate `_D1` sequence
the tabs above analyse. At a domain's ends the two readings can differ, because
the rule looks at residues that exist in the chain and not in the domain on its
own. The panel runs both and lists the sites they disagree about. It lists
differences, not sites that happen to sit near a boundary: there is no distance
threshold here, and nothing to tune.

`only in the construct` means the chain has a site the isolated domain cannot
show. At a domain's first or last residue this is usually the junction bond
itself. A domain beginning with aspartate, which is common, gives an AspN-like
cleavage on the bond joining it to the linker: that bond exists only in the
construct, and it is reported in no other view, since its position falls inside
the domain and the isolated domain has nothing in front of it.

`only alone` is the opposite and the one to watch: the isolated domain shows a
site that the construct does not have. A domain ending in lysine followed by a
linker that starts with proline is the clear case, the trypsin site being
blocked by the proline. **The chain is the one to believe**; it is the
molecule. The per-domain tabs cannot know what follows the domain, which is
exactly why this comparison is drawn here.

When the two readings agree everywhere, which is the common outcome, the panel
says so in one line rather than showing an empty table.

**What is deliberately not computed on the whole chain.** Nothing camelid. The
hallmark tetrad, CDR lengths, germline assignment and humanness are reported per
domain only. Read across a junction they would describe an artefact of the
concatenation rather than the protein. Mass, pI and extinction coefficient go
the other way: they are additive over the segments and stay valid across a
fusion, which is why the whole chain keeps them.

**CDR bands on the whole construct's figures.** The figures drawn for the
submitted chain, the liability map, the per-sequence profiles and the
aggregation profile, shade the CDRs of **every** domain it carries, so an
aggregation-prone stretch or a deamidation site can be read against the loops
of the second VHH as well as the first. A liability in the second domain is
reported with its region and counted as being in a CDR, which it was not
before: until this was fixed the chain was annotated as though only its first
domain existed, and everything past the linker came back as region "?".

**The clinical-context tab leaves the construct out**, and names it. Its
thresholds come from single-domain nanobodies, and a chain with two domains has
two sets of CDRs and no total of its own. The domains are in the run under
their own names and are compared individually on their own lines, which is the
comparison that means something. The same applies in a notebook: `tnp.profile`
returns `None` for the lengths of a multi-domain chain, not zero, because zero
is a measurement and this is an absence.

**Batch & QC treats the same chain as one molecule**, on purpose. A
biparatopic is one species in one tube, so its mass and extinction coefficient
are the whole chain's, and that is what turns an A280 into a concentration. The
Batch & QC screen says so when the chain carries more than one domain. The two
screens are answering different questions about the same sequence, which is why
each of them states which one it is answering.

**Limits worth knowing.** The run-wide ceiling of sequences applies after the
split, so a submission whose domains would push it over the limit is described
but not split, and the screen says so. A domain that is truncated, or a
scaffold engineered far enough from a canonical framework, can be missed by the
numbering, in which case it will not appear as a segment: the segment table
covers the chain end to end, so a missed domain shows up as an oversized
`unassigned` stretch rather than as silence.

### 3.2 Sidebar settings

| Setting | Default | What it changes |
|---|---|---|
| pH for net charge | 7.4 | the pH at which net charge and the developability flags are evaluated |
| Profile window | 9 residues | the sliding window for the per-residue charge and hydropathy profiles |
| CDR annotation method | auto | `auto` uses ANARCI when it is installed and falls back to the regex anchors; `regex` forces the dependency-free path; `anarci` appears only when ANARCI is actually available |

The caption under the selector tells you which annotator is live. If it says
*not
installed*, every CDR boundary you see comes from the regex anchors.

### 3.2b Triage, the table

The first tab of the Triage family, and the one for the moment you have to
**decide** rather than
study: sixteen clones out of a screening, ten slots in a synthesis order. Every
flag the app can raise, one row per sequence, sortable by whichever column
matters today.

The columns come in groups you can show or hide (identity, physico-chemical,
liabilities, aggregation, repertoire, cysteines, antibody-specific,
specificity, with physico-chemical off until you ask for it) and a
*flags* view reduces everything to booleans, so "show me only the sequences with
something wrong" is one checkbox.

On screen the columns carry readable headers, *Motifs in a CDR* rather than
`n_liab_in_CDR`, each with a tooltip saying what it counts. The CSV keeps the
short names, so a script that reads it is not broken by the change.

Every number here is produced by the same function that fills its own tab,
at the settings that tab is showing, so the triage table and the detailed tab
cannot disagree. That now includes the settings you can move: the smoothing
window and the aggregation threshold, the rarity threshold and the minimum
support, and whether the added liability motifs count. Until 2026-12-04 the
table recomputed those four columns at the module defaults whatever the
sliders said, and the ranks of the Compare view were built on them, so moving
a slider moved the tab and left the table behind. A tab you have not opened in
this session has no setting of its own yet, and both sides use the default,
which is what that tab would show the first time you draw it.

**There is no overall score, deliberately.** Weighting a deamidation site against
a hydrophobic patch against three divergent framework positions means choosing
what matters, and that depends entirely on what the VHH is for, a reagent for
your own ELISA and a candidate you mean to humanise have nothing in common. A
single number would hide that choice behind a decimal point. The columns sit
next
to each other; you sort.

Empty cells are analyses that do not apply rather than failures. A sequence
that
is not an antibody domain has no hallmark score, and its cysteines are not read
against the VHH canonical pair, lysozyme's eight cysteines form four ordinary
disulfides and are not eight orphan thiols.


When the sequences came from the Sanger screen with their counts (§8.5), an
`identical_reads` column follows the name: how many reads gave that protein.
It is in the table and its CSV, and not in the Compare tab, because a read
count is not an axis on which one clone is better than another.

### 3.2c Compare

The same numbers as the table, read as a comparison **between the sequences you
submitted**. The table is the right shape for sorting on the column that
matters today; it is a poor shape for the question "which of these eight is
different from the others, and where", which is what this tab answers.

Three layers, and the fact that they are three rather than one is the whole
design. Nothing here is added to anything else.

**Ranks.** A heatmap, one row per sequence and one column per axis, coloured by
that sequence's rank among the sequences you submitted, on that axis alone. The
number written in each cell is the raw value. Those two facts together are the
point: the colour tells you who is ahead, the number tells you whether being
ahead is worth anything, and a set where the best liability score is still 48
looks exactly as bad as it is.

What the colour does **not** mean, stated because a heatmap invites both
mistakes:

* **Nothing across columns.** Two cells of the same shade on two axes are both
  "best of these", of two different things. There is no common scale.
* **Nothing across submissions.** The ranks are relative to what you submitted.
  Add a ninth sequence and all eight others move. A rank is not a property of a
  sequence, it is a property of a comparison.

Grey is a value that does not exist for that sequence, not a zero and not a
worst case. A sequence that is not a variable domain has no humanness; one
whose CDRs could not be placed has no polyreactivity percentile. Ranking those
against the sequences that have them would invent an order.

Below three sequences the tab says so and asks you to read the numbers rather
than the colours. With two of them every axis has a winner and a loser by
construction, whatever the actual difference between the two.

**Only axes with a defensible direction are offered.** There is no good pI, no
good molecular weight and no good CDR3 length, so those stay in the table where
they read as descriptions. The hallmark score says how camelid-like a framework
is, which is an identity and not a quality. Each axis offered carries, in the
panel at the bottom of the tab, the direction that is better and the reason it
is defensible; GRAVY is the weakest of them and says so, because a VHH needs
hydrophobic residues in its core and a paratope is often hydrophobic.

**Gates.** The flags of the triage table, read as go or no-go rather than as
points off. A gated sequence is marked in the margin of the heatmap and keeps
its ranks: it may well be the sequence you take, with the flag on your list of
things to watch. Two gates are on when the tab opens, an orphan cysteine and a
high-risk liability, which are the two closest to a decision when a protein is
meant to be produced and kept. Both can be switched off, and the other flags
can be switched on, because whether a flag disqualifies a candidate depends on
what the protein is for.

A gate reading False can mean "not flagged" or "not assessed", which is the
same caveat as an empty cell in the table: a sequence whose CDRs could not be
placed is not flagged polyreactive because it has no percentile, and that is
not the same as being clean.

**The Pareto front.** The only answer to "which is best" that does not need
weights. A sequence is *dominated* when some other sequence in the set is at
least as good as it on every axis you chose and strictly better on at least
one; the front is what is left. That names the few candidates worth arguing
about without ever saying how much an axis is worth against another.

A front holding every sequence is a real answer, not a failure: it says the
axes disagree with each other and nothing dominates. Narrowing the axes to the
ones that matter for this particular protein is what makes a front small, and
choosing those axes is the judgement the app will not make for you.

A sequence missing a value on any chosen axis is **not comparable** and is
reported as such rather than dropped or treated as worst: it could dominate or
be dominated and there is no way to tell. Drop the axis or the sequence.

The scatter below the front draws two axes at a time, which is the number a
scatter can show honestly. **Both axes run in their natural direction**, values
increasing to the right and upwards, and the end that is better is marked by a
green arrow along each axis, with the corner named in the line above the
figure. The corner therefore moves with the axes you pick: two liability axes
put it at the bottom left, humanness against polyreactivity at the bottom
right, and the figure says which it is rather than leaving you to work it out.

An earlier version inverted any axis whose good end is low, so that the front
always sat in the top right. That is a real convention in multi-objective
plots, and it was the wrong trade here: it spent the strongest expectation a
reader brings to a chart, that numbers grow rightwards and upwards, to save
them reading two axis labels. With a mix of directions the labels have to be
read anyway, so the inversion did not remove the confusion, it moved it from
the corners to the tick marks, where it is met once per point instead of once
per figure.

The filled points are the front computed over **every** axis chosen, not over
the two drawn, so a point can be filled while looking unremarkable in that
view; that is the figure telling you the other axes are carrying it.

**What this tab will not do.** There is no composite score, no weighting, no
grade and no star rating, and that is not an omission waiting to be filled.
Weighting a deamidation site against a hydrophobic patch means choosing what
matters, which depends on what the VHH is for; a single number would hide that
choice behind a decimal point, and it would let three comfortable axes outvote
one unpaired cysteine. A number also travels: the screenshot of a score reaches
a meeting, the sentence of caveats under it does not.

Nor does anything here say a sequence is suitable for use in people. Humanness
is identity to the closest human germline V gene, which is relevant when the
plan is to humanise and is not a prediction of immunogenicity; polyreactivity
is a pre-screen ranking from one synthetic library in one framework (§3.8c).
Both are useful for putting eight clones in an order. Neither is a claim about
a patient.

### 3.3 Properties

The main table, one row per sequence.

| Column | Meaning |
|---|---|
| Length | a VHH is typically 110–135 aa |
| MW (Da) | average mass from the sequence, in Da with two decimals (a VHH is typically 12000–15000 Da), every cysteine counted as a free thiol. Two decimals is the arithmetic, not the accuracy of the average atomic masses behind it. Each disulfide formed removes two hydrogens; the mass check in Batch & QC lists that as a candidate |
| Theoretical pI | pH of zero net charge, Bjellqvist pKa set. A pI close to your buffer pH predicts poor colloidal stability |
| ε280 cystines, ε280 reduced | molar extinction coefficient at 280 nm, with the cysteines paired into cystines and with all of them reduced. They differ only by the cystine contribution, so a sequence without a cysteine pair gives the same value twice. A VHH from the periplasm has its canonical disulfide formed, so the cystine value is usually the right one; the reduced one applies after DTT or TCEP. Both are the same pair Batch & QC offers |
| A280 (1 mg/mL) cystines, reduced | ε / MW for each of the two: **this is the number you divide your measured A280 by to get mg/mL**. Both are predicted from the sequence, so a concentration obtained with them is derived, not measured |
| Instability index | Guruprasad dipeptide score; below 40 predicts a stable protein |
| Aliphatic index | relative volume of A, V, I, L; higher correlates with thermostability |
| GRAVY | mean Kyte–Doolittle hydropathy; negative means hydrophilic. Above about −0.2 flags an aggregation-prone candidate |
| Aromaticity | fraction of F, W, Y; this is what drives the A280 signal |
| Charge | net charge at the working pH |
| n_Cys | cysteine count; two is the canonical intradomain disulfide |

GRAVY and the instability index are shaded green-to-red so the outliers in a
set jump
out.

**Developability flags** below the table turn those numbers into sentences. A flag is
a threshold crossing, not a verdict: instability index ≥ 40, GRAVY above −0.2,
net
charge magnitude below 2, pI within one unit of the working pH, more than two
cysteines, three or more methionines. Tune the thresholds to your own data in
`vhh_core.stability_flags` if they do not match your experience.

**Custom features** is a second table carrying descriptors that are easy to extend:
charge at pH 5 (relevant for cation-exchange capture), the Lys+Arg fraction,
CDR3
length, CDR3-only GRAVY, and counts of NG and DP/DG motifs. Each definition is
listed
in the expander underneath.

**Lysines and primary amines.** `n_Lys` counts lysine side chains and
`n_primary_amines` adds the free N-terminal α-amine, which an NHS ester labels
just as readily. Together they are the sites a random amine-coupling chemistry
(NHS-biotin, NHS-fluorophore, amine coupling onto a chip) will react with.

An expander lists every one of them with its region, and warns when any sits
inside a CDR. That warning is the point of the feature: random amine coupling
hits a CDR lysine along with the rest, and it is the usual explanation for a
VHH
that binds on the bench and stops binding once labelled. Site-specific
chemistry (a C-terminal cysteine, sortase, or an Avi tag) avoids the problem
entirely, and
the Constructs tab (§3.14) builds those.

Counted from sequence, so this is how many amines **exist**, not how many are
solvent-accessible. That needs a structure. Treat it as the upper bound on
labelling sites.

### 3.4 Plots

Four figures:

1. **Secondary-structure propensity** (stacked bars of helix/turn/sheet fractions. 2. **Titration curves and net charge**) each curve crosses zero at that sequence's
   theoretical pI, and the dotted line marks your working pH.
3. **Per-residue profiles**, sliding-window charge and Kyte–Doolittle hydropathy
   along the sequence, with the CDRs shaded. This is where charged patches and
   hydrophobic stretches become visible. With more than one sequence, only the
   selected one is drawn; tick **Show all** to see every one, each as its own
   image.
4. **Predicted secondary structure (Chou–Fasman)**, helix and sheet propensity
   curves with a predicted-state track underneath.

The Chou–Fasman heuristic is roughly 50–60% accurate. It shows where the
sequence
*tends* towards each conformation; it does not predict the fold. A VHH is an
immunoglobulin β-sandwich, so a sheet-dominated profile is the expected result,
and
getting one is not evidence that anything was predicted correctly.

With more than one sequence, only the selected Chou–Fasman panel is drawn. Tick
**Show all** to see every one, with many sequences this is the slowest thing the app
does.

The profiles and Chou–Fasman panels are drawn one sequence at a time because
drawn together their cost grows with the set: the profile figure for 50
sequences took about 516 MB to render, most of what the hosted app has. For
the same reason the **Profiles** download (§3.15) is one figure up to 10
sequences and a ZIP of one PNG per sequence above that.

### 3.5 CDR / Framework

A table of CDR1, CDR2 and CDR3 with their lengths, the coloured sequences, and
the
framework regions in an expander.

**Two annotation methods, and they do not agree by design.**

*ANARCI (IMGT numbering)* aligns the sequence to germline HMMs, gives every residue an
IMGT position, and takes the CDRs as the fixed windows 27–38, 56–65 and
105–117.
Because it is numbering-based it tolerates unusual CDR lengths. It needs HMMER.

*Regex anchors* needs nothing. It locates the conserved landmarks of a VHH and cuts
between them:

| Anchor | Pattern | Role |
|---|---|---|
| conserved Cys23 | `C` in residues 16–30 | ends FR1 |
| FR2 | `W[A-Z]RQ` (the `WFRQ`/`WYRQ` hallmark | starts FR2 | | FR3 | `[KR][FYW][TASV][IVLFM]S`) the `RFTIS` motif | ends CDR2 |
| second Cys | `[YFHV][YFHVAC]C`, the `YYC` motif | ends FR3 |
| FR4 | `WG[A-Z]G[TAS][A-Z]{1,2}VTVSS` | ends CDR3 |

**The two give different CDR1 and CDR2 lengths.** IMGT windows are tighter than the
anchor-based cuts, which follow a more Kabat-like logic. CDR3 usually agrees.
This
matters when you compare CDR lengths across datasets: say which method produced
them.

Where both run, a disagreement beyond that usually means a non-canonical
framework,
which is itself worth knowing. The regex method assumes a canonical VHH
scaffold; if
an anchor is missing the app names the one it could not find rather than
guessing.

### 3.6 Hallmarks & germline

**The hallmark tetrad** is the four FR2 positions that distinguish a camelid VHH from
a conventional VH. The table gives IMGT and Kabat numbering, the residue found,
the
VH3 consensus, and a verdict.

| IMGT | Kabat | VH3 | Camelid |
|---|---|---|---|
| 42 | 37 | V | F, H, L, Y |
| 49 | 44 | G | D, E, G, Q |
| 50 | 45 | L | C, L, P, R |
| 52 | 47 | W | F, G, L, S, W |

A score of 4/4 is the canonical camelid profile. **IMGT 49 is shared with VH3,
so 3/4
with a G at 49 is common and still a genuine VHH.** Engineered or humanised
constructs
sit between the two profiles. Read the score as an indication, never as a
classification.

**Closest germline** runs the assignment twice, once against alpaca and once against
human, and reports the closest V and J gene with percent identity. The identity
to the
closest human germline is a first-pass humanness indicator, a sequence can be
germline-like and still contain a T-cell epitope, so this is not an
immunogenicity
prediction.

Both need ANARCI. Without it, the hallmarks fall back to reading the positions
off the
regex FR2 block, and the germline table is absent.

**Humanness, position by position.** Underneath the germline table, percent
identity to the closest human germline V gene, computed **over framework
positions only**, because CDR divergence from a human germline is expected and
is
not something you would ever try to fix.

The identity is computed position by position in IMGT numbering against the
IMGT-gapped germline sequences that ship with ANARCI, not by a fresh alignment.
On a typical VHH it agrees with ANARCI's own independent germline assignment to
within 0.1%, which is a useful cross-check that the numbering is right.

What makes it actionable is the divergence table: one row per framework
position
where the VHH differs from the closest human germline, with the IMGT number,
the
region, both residues, whether the substitution is conservative, and whether
the
position is one of the four hallmarks.

That last flag is the whole point. FR2 typically comes out around 65% human
while
FR1 and FR3 sit near 90%, not because FR2 is unusual, but because FR2 is where
the hallmarks live. Reverting them raises the humanness number and
simultaneously
removes the hydrophilic camelid surface that lets a VHH stay soluble without a
light chain. The other divergent positions are the cheap ones; the hallmarks
are
a real trade-off, and the table separates them so you can see which is which.

**A limit worth repeating.** This is a first-pass humanness indicator and nothing
more. It is not an immunogenicity prediction: immunogenicity depends on T-cell
epitopes, dose, route and formulation, none of which is in the sequence. A
germline-like sequence can carry an epitope; a divergent one can be silent.

### 3.7 Liabilities

Chemical and manufacturability liabilities, **scored** and placed along the
sequence.

**The scoring scale.** Each motif carries a base score, and the total per sequence is
the sum:

| Liability | Motif | Score |
|---|---|---|
| N-glycosylation | `N-x-S/T`, x ≠ P | 15 |
| Deamidation (high) | `NG` | 10 |
| Isomerisation (high) | `DG` | 10 |
| Free cysteine | a Cys outside the canonical FR1/FR3 pair | 8 |
| Deamidation (moderate) | `NS`, `NT`, `NN` | 5 |
| Isomerisation (moderate) | `DS`, `DT`, `DD` | 5 |
| Oxidation (Met) | `M` | 4 |
| Oxidation (Trp) | `W` | 3 |

Risk categories follow the same scale: **Low** below 2, **Medium** below 6,
**High**
at 6 or above.

Three further motifs (fragmentation (`DP`), integrin binding (`RGD`) and
hydrophobic patches of four or more consecutive F/I/L/V/W/Y) are **additions**,
marked as such in
the `source` column. Untick *Include the motifs added on top of the in-house
scale* to
reproduce the original totals exactly.

**An important limitation.** In its original form each motif is also weighted by its
**solvent exposure** (SASA) and by the **model confidence** (pLDDT), both taken from a
3D structure. This section is sequence-only, so neither factor is applied: an
`NG`
scores 10 whether it is buried in the core or fully exposed on a loop. Two
consequences
follow, and they matter:

- the categories **compress towards the top**, almost everything lands in Medium or
  High, where the structure-weighted version would push buried motifs down to
Low;
- **comparing sequences with each other tells you more than the category of any single
  motif**. Use the totals to rank a panel, not to declare one motif dangerous.

If you have a model, upload it: §4.6 applies both factors and shows the
weighted score next to the unweighted one.

**The liability map** places every motif at its residue position, one row per sequence,
with bubble size proportional to the score and the CDRs shaded behind. This is
the view
that answers the question you actually ask of a panel: *where* do the problems
sit, and
do they fall in a binding loop. The **liability profile** underneath stacks
each
sequence's score by motif type, with the total on top.

**The detail per sequence**, under the figures, lists each motif with its
position and region. With up to three sequences every one is shown; with more,
a selector shows one at a time, so the page does not grow with the set. The
table above it still covers every sequence. The predicted protease sites
follow the same rule.

**The region column is what makes the table actionable.** The same `NG` means different
things in FR3 and in CDR3: in a framework it is mainly a stability and
heterogeneity
concern, in a CDR it may alter binding.

**Free cysteines.** With only the sequence, the app assumes the canonical intradomain
disulfide joins the FR1 and FR3 cysteines, and flags any Cys outside those
regions as a
candidate free thiol. cAbLys3, which carries a genuine second disulfide between
CDR1
and CDR3, is therefore flagged twice, correctly in the sense that those
cysteines are
extra, and misleadingly in the sense that they are paired. With a structure you
would
measure the SG–SG distances instead.

**Protease sites** sit in an expander: trypsin-like (after K/R, not before P),
chymotrypsin-like (after F/W/Y, not before P), GluC-like, AspN-like, and the
high-scoring Factor Xa and enterokinase recognition sites. Every protein has
tryptic
sites, so the count on its own means little. What is worth looking at is a
high-scoring
recognition site, or a cluster of sites inside a CDR.

Everything downloads as a single CSV.

**Cysteines and disulfides.** The liability table flags every cysteine outside
the canonical FR1/FR3 pair as a possible free thiol. That is the right default
and
it is wrong in one common case: camelid VHHs with long CDR3s frequently carry a
**second, stabilising** disulfide, most often between CDR1 or FR2 and CDR3. Read
as a liability, a stabiliser becomes a problem to fix, which would be exactly
backwards.

This section tells the two apart. It numbers every cysteine in IMGT, identifies
the canonical IMGT 23/104 pair, and then looks at what is left: two extra
cysteines in regions that pair in real VHHs are reported as a plausible
additional
disulfide, one extra cysteine as an orphan thiol, three or more as something
that
cannot be resolved from sequence.

Pairing here is inferred from **position alone**. There is no structure in this
app, so "plausible pair" means two cysteines sitting where real VHHs pair them,
not a verified bond. A non-reducing gel or a structure is what confirms it.

**Suggested repairs.** One conservative substitution per liability, so the table
stops being merely descriptive: NG fixed at the glycine rather than the
asparagine, DG likewise, sequons broken at the +2 residue, M→L, free Cys→Ser,
and
so on. Each row carries its rationale.

Three behaviours are worth knowing about.

*Conserved positions are refused.* The oxidation rules match every Met and Trp in
the sequence, which includes the conserved FR2 tryptophan (IMGT 41) and the FR4
tryptophan of the WGxG motif (IMGT 118). Substituting either would "repair" a
liability by breaking the fold, so those rows appear in a separate table with
the
reason, and no substitution is offered. The canonical disulfide cysteines are
treated the same way.

*CDR positions are flagged, not hidden.* A liability in a CDR is often one you
keep, fixing it may cost the affinity you selected for. The rows say so, and
the
default selection is the framework-only subset.

*Substitutions that do not match are refused rather than applied.* Each one is
written `N55Q`, and if residue 55 is not an asparagine the substitution is
rejected with a message instead of silently doing something else. Two
conflicting
substitutions at the same position are refused as a pair, because that conflict
is
your decision.

Applying a selection shows the repaired sequence, the new liability score with
the
delta, and a FASTA download. The recomputed score reuses the original region
boundaries, which is correct for substitutions; re-run the full analysis on the
repaired sequence before trusting anything else about it.

### 3.8 Aggregation-prone regions

Where along the sequence the aggregation-prone stretches are. A stretch becomes
aggregation-prone when it is hydrophobic, β-prone and carries no charged
residue
to interrupt it, and the profile combines exactly those quantities: the
absolute
charge per residue, Kyte–Doolittle hydropathy, Chou–Fasman β-sheet propensity,
and
a gatekeeper term for P/D/E/K/R. Positive leans soluble, negative leans
aggregation-prone.

**This is not CamSol, AGGRESCAN or TANGO.** Those fit their coefficients to
experimental data. The weights here are a transparent judgement call and sit in
`SOLUBILITY_WEIGHTS` in `vhh_core.py` for you to change. The consequence is
specific: read **where** the weak spots are, and compare candidates against
each
other, but do not read the absolute value as a predicted solubility. For a
validated number, run the sequence through one of those servers.

With that said, the profile behaves the way it should on controls. A
poly-isoleucine
stretch scores about −1.0, a poly-lysine stretch about +2.0, and a well-behaved
VHH
comes out around +0.3 with its weakest spots on the known hydrophobic framework
segments. Give it a deliberately hydrophobic CDR3 and CDR3 goes straight to the
top of the list.

**Two controls.** The *smoothing window* (default 9) sets how long a stretch has
to be to register; the *threshold* (default −0.3) sets what counts as
aggregation-prone.

**Two tables.** *Regions below the threshold* is the headline, but a good VHH
often has none at all, which would leave the tab empty and tell you nothing. So
*weakest windows* always lists the three lowest-scoring windows whether or not
they cross the threshold, with their region and whether they fall in a CDR.
That
is the table to compare candidates on. Its `below_threshold` column answers
against the threshold you set above it; until 2026-12-04 it answered against
the default whatever the slider said, in the table and in the CSV downloaded
from it.

In the summary, `Mean` is higher-is-better and `Worst` is the single lowest
window. `Worst` is usually what decides whether a candidate behaves: one bad
patch
is enough.

### 3.8b Clinical context

Where each sequence falls relative to the **36 nanobodies that have reached
clinical trials**, on the metrics the Therapeutic Nanobody Profiler defines.

This answers a different question from the rest of the Developability family.
The liability score and the aggregation profile ask whether a sequence carries
a known chemical or biophysical problem. This asks something blunter: has
anything like this ever been taken into a clinic. A value outside the clinical
range is not a defect, it is a molecule doing something no trialled nanobody
does, which is worth knowing before you commit to it. cAbLys3 lands outside it
on both length metrics, and cAbLys3 is a perfectly good VHH.

**The six metrics, and which ones you get here.**

| Metric | Clinical range | Amber band | Computed |
|---|---|---|---|
| Total CDR length | 20 to 39 | 20–24, 37–39 | here, from the sequence |
| CDR3 length | 5 to 23 | 5–8, 21–23 | here, from the sequence |
| CDR3 compactness | 0.56 to 1.61 | 0.56–0.81, 1.57–1.61 | Structure screen, §4.5b |
| Patches of surface hydrophobicity | 73.40 to 155.47 | 73.40–79.59, 126.83–155.47 | not computed |
| Patches of positive charge | 0.00 to 1.18 | 0.39–1.18 | not computed |
| Patches of negative charge | 0.00 to 1.88 | 1.47–1.88 | not computed |

🟢 is inside the clinical range and clear of its edges, 🟠 is inside it but in
the top or bottom 5% of the distribution, 🔴 is outside it. Band edges are
inclusive, so a value sitting exactly on 24 is amber rather than green: of the
two readings of an ambiguous boundary that is the one that cannot turn a
borderline candidate green.

**The three patch scores are not computed here, deliberately.** They follow the
Therapeutic Antibody Profiler patch methodology on a structure, which fixes a
hydrophobicity scale, a patch definition and a neighbourhood around the CDRs.
Reimplementing that from a description, without the reference code, would give
numbers on a scale nobody has calibrated, and flagging those against the
published thresholds would be worse than reporting nothing. Use the authors'
own web application for them: <https://opig.stats.ox.ac.uk/webapps/tnp>.

**IMGT or no flag.** TNP counts CDR residues in IMGT numbering. When ANARCI is
unavailable the app annotates with regex anchors instead, and those boundaries
are not the same, on cAbLys3 the two differ by several residues. A profile
built on a regex annotation shows its lengths and carries **no flags at all**,
with a warning saying why. A flag against the wrong boundary definition looks
exactly like a correct one.

**The thresholds are dated, and it is worth knowing what the date is.** They
were calibrated on 36 clinical-stage nanobodies, and the authors state plainly
that they will be revised as more candidates progress through trials. The app
shows "July 2025" next to the flags. That label comes from the authors' own web
application, where it is the date of the most recent entry in the set behind
the thresholds, not the day anybody recalculated them: table 2 of the paper
carries no date at all. An earlier version of this section read it as "the 36
clinical-stage sequences available in July 2025", which claims a calibration
date nothing here has evidence for. Either way an amber flag today is not an
amber flag for ever.

Source: Gordon GL, Gervasio J, Souders C, Deane CM. *Characterising nanobody
developability to improve therapeutic design using the Therapeutic Nanobody
Profiler*. Commun Biol 9:344 (2026),
doi:[10.1038/s42003-026-09594-y](https://doi.org/10.1038/s42003-026-09594-y).

### 3.8c Polyreactivity

How likely the CDRs are to bind things the clone was never selected against.
This is a **published predictor**, reimplemented here from its authors' own
fitted model: a logistic regression on the frequencies of CDR 3-mers, trained
on nanobody sequences that were sorted by flow cytometry into a polyreactive
and a clean pool. Their paper reports 65 147 unique low-polyreactivity and
69 155 unique high-polyreactivity sequences, carrying 51 308 and 59 623
distinct CDR sets, and it is those CDR sets the model was fitted on. AUC 0.83
on held-out data.

An earlier version of this section said the model was trained on 141 474
sequences. That figure is the number of rows in the two pool files the authors
released (69 702 plus 71 772), which is not the same thing as their training
set and overstates it. The row count is still the right denominator for the
anchor measurements in §4.7c, because those were run over every row of those
files; it was never the right one for the paper.

**Higher means more polyreactive, which is the opposite of the authors' own
sign.** Their decision function is positive for *low* polyreactivity. It is
negated here so the column reads like every other flag in the app, and any
comparison with their web server or their published tables has to allow for the
flip.

**The percentile is a position in a naive library, not among good antibodies.**
It is read against the 69 702 sequences of their low-polyreactivity pool: a
sequence at 95 is more polyreactive than 95% of the clones that survived their
selection for cleanliness. The app flags at 90, which is **this app's own
convention** and not a measured threshold; the provenance screen lists it as
one. An earlier version of this section called it the authors' own default. It
is not: the paper gives no score cutoff and no percentile, and their released
code carries none either, so nothing about that number should be read as
carrying their authority.

**A length is evidence about an anchor and nothing about a numbering.** The
anchors refuse a CDR whose length falls outside the range of solved single
domains, because a regex that matched in the wrong place usually produces one.
That range is **measured from the shipped SAbDab snapshot every time the app
runs**, not written down: over its heavy-chain single domains it currently
gives 2 to 20 for CDR1, 4 to 19 for CDR2 and 5 to 64 for CDR3, and refreshing
the snapshot moves the limits with it. What is measured is SAbDab's own CDR
annotation as the file records it, which is not a statement about what ANARCI
would return for the same sequences.

Two rows of the snapshot carry no CDR2 at all and are left out of that range,
because a missing annotation is not a zero-length CDR. One row carries a
two-residue CDR1, almost certainly a truncated construct; it is kept, because
dropping a real row for looking wrong is how the previous limits came to
disagree with the file they claimed to come from. The cost is that the floor no
longer catches much: in practice it is the ceiling that catches a bad anchor
match.

An earlier version of this section gave the limits as 4 to 19, 6 to 14 and 3 to
64, and said the snapshot's longest CDR1 was seventeen residues. Both were
wrong against the file: eleven of its heavy-chain single domains carry a CDR1
longer than twelve, at 13, 14, 15, 17, 19 and 20 residues, and the old CDR1 and
CDR2 ceilings would have refused the longest of them.

Those limits are **not** applied to an ANARCI annotation, where the only thing
that makes a sequence unscorable is an empty CDR. A sequence with an unusually
long CDR1 is scored, not refused.

**Only IMGT CDRs are scored, and the screen says which annotator produced
them.** The model was trained on IMGT boundaries, with one wrinkle: its CDR2 is
IMGT 55 to 65, one residue wider at the N-terminus than the CDR2 shown
everywhere else in this app, which is the IMGT loop 56 to 65. The app rebuilds
the model's CDR2 from the same annotation and scores that. Two consequences
worth knowing:

- The regex annotation used elsewhere in the app **cannot** feed this model.
  Its boundaries are drawn for display and include framework residues; measured
  against the authors' own annotation of 14 192 of their sequences, it
  reproduces none of their CDR sets, moves the percentile by a median of 9
  points, and would place the flag differently on 8.45% of sequences. So this
  tab does not use it.
- Where ANARCI is unavailable, the app annotates with **anchors of its own**,
  calibrated against the authors' IMGT columns over all 141 474 rows of their
  two pool files, with no filter applied. They accept 66.6% of those rows and
  reproduce the IMGT CDRs exactly for 99.2% of what they accept;
  on the accepted sequences the percentile differs from the IMGT one by less
  than 0.2 point in 99 cases out of 100. **A sequence they refuse gets no
  score**, with the reason in its row, rather than an approximate one. One of
  those reasons is an ambiguity nothing in the sequence can settle: where the
  residue that opens the FR3 anchor is a threonine, the authors' numbering puts
  it in CDR2 about half the time and in the framework the other half.

  Their library is one synthetic framework, so that acceptance rate is the
  optimistic one. The SAbDab snapshot in `data/sabdab/` holds 1 381 solved
  entries, 1 354 of them heavy-chain single domains and 27 of them shark
  VNARs, from every source including engineered and humanised frameworks. The
  anchors accept 441 of them, which is 32.6% of the heavy-chain single domains
  and 31.9% of the file: two thirds carry no recognisable FR2-end or FR3-start
  motif and are refused, and not one VNAR is accepted, which is the expected
  answer for a different scaffold. **On a server without HMMER, expect a third
  of a diverse set to be scored and the rest to carry a reason.**

  With ANARCI, 1 351 of the 1 352 entries it numbers are scored. That figure
  was measured on a machine with HMMER installed and is not reproduced by the
  test suite, which skips every ANARCI test where HMMER is absent; the
  acceptance rates above are, because the anchors are regexes and need
  nothing.

  An earlier version of this paragraph gave 1 354 as the size of the whole
  snapshot and said it included the VNARs. It does not: 1 354 is the
  heavy-chain subset, and the VNARs are the other 27.

Where ANARCI does run, the two paths agree on every sequence both accept, and
the ANARCI path reproduces the authors' CDRs for 96% of the sequences of the
test fixture. The residual is ANARCI itself: their run and this one place the
gaps inside CDR2 differently on a few percent of sequences, which no boundary
definition here can fix.

**What it cannot tell you.** The model was trained on one synthetic library
with a fixed framework, on CDRs only, so a framework contribution to
non-specific binding is invisible to it. Polyreactivity as measured depends
strongly on the reagents and the assay, so the score is a ranking for a
pre-screen rather than a property of the molecule. It does not replace a
counter-screen: the honest use is to rank a panning output, put the
top-flagged clones into an ELISA against the blocking agent, the capture
reagent and a naked plate, and spend the expression slots on the rest.

The percentile also appears in the triage table, under the Specificity column
group, with a `polyreactive` flag.

Source: Harvey EP, Shin JE, Skiba MA, et al. *An in silico method to assess
antibody fragment polyreactivity*. Nat Commun 13:7554 (2022),
doi:[10.1038/s41467-022-35276-4](https://doi.org/10.1038/s41467-022-35276-4).
Their code and data are MIT-licensed; the weights shipped here were extracted
from their released model by `tools/polyreactivity/build.py`, which checks on
every run that this implementation reproduces the scores they published for all
69 702 sequences of their clean pool, to a maximum difference of 2e-15. The
notice is in this project's LICENSE. Cite them, not this app, for the method.

### 3.8d Plastic resemblance

How much the CDRs look like published peptides that bind polystyrene, by class,
as a percentile against the same naive library.

**This is not a prediction of binding to plastic, and it is not calibrated.**
No dataset labels VHHs for adsorption on polystyrene, so nothing in this tab
has been fitted to, or tested against, the quantity it is named after: the
weights behind the two scores were set by hand in this project so that each
reproduces the composition of one published class, and the provenance screen
lists them as `unfitted`, a basis that exists for exactly this. Every row of
the table carries `calibrated = False`, and a test fails if one does not. A
percentile of 99 means the CDRs look more like those peptides than 99% of a
naive library does. It does not mean a 99% chance of sticking to a plate, and
it is not comparable with the polyreactivity percentile next door.

**Two scores, never added together.** The published binders fall into two
physicochemically opposite groups, and one number would average away the only
part of this that adds anything:

| Mode | What it is built from | Relation to polyreactivity |
|---|---|---|
| Cationic | Net charge, arginine and basic fraction, an arginine motif, 3-mers shared with the arginine-rich immobilisation tags | Close to what drives polyreactivity in VHHs, so §3.8c already covers much of this class |
| Aromatic | Aromatic and tryptophan fraction, a W..W-type motif, 3-mers shared with the tryptophan-rich target-unrelated peptides | The blind spot of a polyreactivity screen, and the reason this tab exists |

Neither is combined with the other, and neither is combined with the
polyreactivity score. Adding a calibrated number to an uncalibrated one
produces an uncalibrated number that looks calibrated. The plastic columns are
also **absent from the triage table**, which is read as a table of flags.

**The reference set is twelve peptides, each with its own citation**, shown in
the tab and kept in `data/specificity/plastic_binding_peptides.csv`: four
arginine-rich PS-tags and eight tryptophan or histidine-rich target-unrelated
peptides. Eleven were read off the paper that isolated them; one is marked
`review`, meaning the sequence comes from a review that reports it and the
original selection paper was not checked. Nine peptides present in the draft
implementation this module came from were dropped, because their only
attribution was a review table that does not contain them, and the file names
them and says so. A sequence whose source cannot be named is an invented
constant.

**What it would take to make this real.** Screen clones on an uncoated plate
and on the blocking agent, label them, and fit. Roughly 200 clones at 20%
prevalence settles an effect of AUC 0.75; a weaker one needs several hundred.
The fitting harness is deliberately not in this app, which has no labels to fit
and no business pretending otherwise. Until that experiment exists for VHHs,
this tab ranks candidates for it and claims nothing else.

Context for the field: Mao M, Ahrens L, Luka J, et al. *Material-specific
binding peptides empower sustainable innovations in plant health, biocatalysis,
medicine and microplastic quantification*. Chem Soc Rev 53:6445-6510 (2024),
doi:[10.1039/d2cs00991a](https://doi.org/10.1039/d2cs00991a).

### 3.9 Alignment

With two or more sequences: a FAMSA alignment rendered with `pymsaviz`, with
the CDR
bands of the first sequence marked, downloadable as aligned FASTA.

These two figures are the most expensive in the app, and they used to sit
behind a
**Draw the alignment and logo** button because Streamlit re-executes every tab body
on every interaction, so left to themselves they were redrawn constantly,
whether
or not anyone was looking. The family selector (§3.0) solves that properly: the
Comparison family only executes when you select it, so the button became pure
friction and was removed. The cost of these figures is now paid when you ask
for
the family that contains them, and at no other time.

A *Positions per row* slider sets the wrap, 20 to 140 columns, exactly as the
logo
below has its own. Fewer positions per row gives more rows and wider letters,
which
is what you want for a figure; more keeps the whole domain on one or two lines
for a
quick look. The two sliders are independent, the alignment and the logo can be
wrapped differently.

Underneath, **two identity matrices**, full-length and CDR3-only, shown one at
a time: **Identity over** switches between them. Two clones can share 90%+
full-length identity while having unrelated CDR3s: they are the same scaffold,
not the same binder, and the CDR3 matrix is the one that matters when triaging
panning output. The reverse holds for variants of one clone that differ only in
their frameworks, humanization variants for instance: they share a CDR3, so
the CDR3 matrix is uniformly 100% and the full-length one is where they differ.
To turn the CDR3 observation into actual groups, use **Clonal families**
(§3.12).

Both matrices can be downloaded as CSV whichever is displayed. Above 20
sequences the cells are too small to carry a readable number, so the heatmap
shows the colour only and the CSV is where the values are; the figure itself
stops growing at 14 inches on its longest side, which keeps 50 sequences within
the memory of the hosted app.

**The CDR3 identity here is not the one in Clonal families.** This tab aligns
with BLOSUM62 and gaps −12/−1 (Biopython's `blastp` preset) and divides the
identical residues by the alignment length, leaving out columns that are a gap
in both. Clonal families aligns with BLOSUM62 and gaps −11/−1 and divides by
the length of the longer CDR3, to stay identical to the Sanger screening
notebook. The two usually agree when one CDR3 lies within the other, by an
internal deletion or a truncated end, and differ when each overhangs the
other: the same CDR3 shifted by two residues scores lower here than there. Both
tabs say so and show the two values for that example, computed by the two
functions rather than written down. Neither is more correct; compare values
from one tab only.

**Sequence logo.** Underneath, the same alignment as a logo: letter height shows
what is conserved and what varies, which reads faster than the alignment itself
when all you want to know is where the diversity sits. It reproduces the logo
from
the clinical-VHH alignment notebook (`logomaker`, gaps and X ignored, no
pseudocount, amino acids that never occur dropped so the colouring only shows
residues actually present) with the CDR bands of the first sequence mapped onto
alignment columns.

Three controls:

*Height* is **Frequency** or **Information (bits)**. Frequency makes every column
sum to 1, so the logo reads directly as composition, the notebook's choice.
Information is the classic Schneider logo in bits, where a mixed column stays
short even when one residue is commonest; it is the better one for spotting
which
positions genuinely carry signal.

*Positions per row* sets the wrap, 20 to 140 columns. Fewer positions per row means
more rows and wider letters, which is what you want for a figure; more
positions
per row keeps the whole domain on one or two lines for a quick look.

*Colours* offers the usual logomaker schemes, chemistry by default.

The underlying matrix downloads as CSV, one row per alignment position and one
column per amino acid, if you want to plot it yourself.

### 3.10 vs Reference

Which positions differ from a sequence you pick as the reference. Humanisation
variants against the parent, a Sanger clone against the construct it was
supposed
to be, a panel against its ancestor, the same question each time.

Choose the reference from the submitted sequences, or paste one that is not in
the
set. Everything else is compared against it.

**Positions are matched by IMGT number, not by raw alignment.** That is the whole
point of doing it this way: delete one residue from a CDR3 and an
alignment-based
diff reports every downstream position as changed, whereas this reports one
deletion. Insertions and deletions are reported as such rather than dropped, in
a
CDR3 they are usually the most interesting difference there is.

**This is the one view in the app with no fallback.** Only ANARCI produces an
IMGT number for every residue, and ANARCI shells out to HMMER, a binary that
no `pip install` brings in: on Community Cloud it comes from `packages.txt`,
and on your own machine from `apt-get install hmmer`, `brew install hmmer` or
`conda install -c bioconda hmmer`. Everywhere else in the app the regex
anchors take over when ANARCI is unavailable, because boundaries are all those
screens need; a position-by-position comparison needs the numbering itself. So
when either half is missing, this view says which one and what to install
rather than comparing. It used to let the failure through instead, and what
reached the screen was the operating system's own message about a file called
`hmmscan`, which is accurate and tells nobody what to do. The sidebar of the
analysis screen reports ANARCI's availability on every run.

One honest caveat, visible in the app: IMGT places insertions at the *centre*
of a
loop, so adding a residue to CDR3 can shift a couple of its neighbours. Those
show
up as substitutions alongside the insertion. It is a property of the numbering,
not
a mistake, but it means an insertion rarely reports as exactly one change.

The summary gives, per sequence, the number of differences split into
substitutions
and indels, how many fall in a CDR, and how many substitutions are conservative
by
BLOSUM62. The map underneath places every difference along the IMGT axis with
the
CDR bands marked (red for non-conservative, blue for conservative, grey for an
indel) so a humanisation variant reads at a glance as "four changes, all in
FR2".
A *CDR positions only* toggle narrows everything to the loops, which is the
view
you want when checking whether a clone kept its binding site.

### 3.11 Natural VHHs

The first tab of the Repertoire family, called Repertoire itself until
2026-12-08. Your sequences against the natural VHH repertoire. This is the same IMGT
position-frequency matrix the synthetic generator samples from (§3.1b,
PLAbDab-nano), used the other way round. The screen states the size of the
reference set, how many IMGT positions it covers and the date of the newest
sequence behind it, read from the file rather than written into the caption, so
rebuilding the matrix changes what the screen says about it (§3.11c).

**Unusual framework residues.** For each sequence, the framework positions whose
residue is rare in the reference. This is what catches a Sanger miscall, a PCR
error, or a construct that has quietly drifted. On a normal VHH it flags
nothing
across ninety-odd compared positions; plant a proline in the middle of FR3 and
it
comes out at 0.7% against a consensus alanine at 83%, with 1952 reference
sequences
behind the call.

CDRs are excluded on purpose. A CDR is *supposed* to be unusual, and flagging
it
would bury the framework signal that actually matters.

Two guards are built in rather than left to you. The *minimum support* slider
sets
aside positions backed by too few reference sequences instead of calling them
rare, a frequency from 30 sequences is not a frequency from the full reference
set, and every row carries
its support. The slider ends at the best-supported position in the matrix,
which is a property of the file and not a number set here. And the wording stays "unusual", never "error": **rare is not
wrong**.
A residue absent from the reference may be a genuine novelty, a germline this
set
under-samples, or the very mutation you selected for.

**This view needs IMGT numbering**, so it needs ANARCI and HMMER, which the
rare-residue table does not fall back from: a position has to be an IMGT
position before its frequency means anything. Where the numbering fails, each
sequence comes back with nothing compared and the reason in its `note` column,
and the screen says that nothing was compared rather than that nothing was
flagged. Until 2026-12-04 it said "every position matches the natural
repertoire" in that case, which is a clean bill of health for a comparison
that never ran, and which is what a deployment without HMMER would have shown
every time.

**Your set vs the natural repertoire.** CDR length distributions and per-region
amino-acid composition, your set shown against the reference.

How your sequences are drawn depends on how many there are, and the reason is a
real one. Plotted as a frequency, a single sequence is 100% of itself: its bar
reaches 1.0, the reference distribution it is meant to be compared against is
squashed into the bottom tenth of the axis, and the figure tells you nothing.
So
below eight sequences they are drawn as **markers placed on the reference
curve**
instead, each labelled with how common that length actually is among real VHHs.
At eight or more, both are drawn as bars and the comparison of shapes becomes
the
point.

Either way, a **"where each CDR length sits"** table gives the number that
matters: the frequency of that exact length in the reference, and the
percentile. A CDR3 of 13
comes out at
the 15th percentile against a distribution peaking at 17, which is a far more
useful statement than any bar. Lengths below the 5th or above the 95th
percentile
are called unusual, and unusual is not wrong: a long CDR3 is often exactly what
you selected for.

**What the percentile is, exactly,** because the verdict beside it is read
off this number and nothing else: the reference shorter than that length,
plus half of the reference at it. A length is a bin, not a point, and the
half is what lets one number stand for where the bin sits. Until 2026-12-04
the verdict was read off the bin edges instead, which is why a CDR1 of 8, the
single most ordinary length a VHH can have and 90.5% of the whole reference,
came back as "unusually long" next to a percentile of 50: 5.06% of the
reference is shorter than 8, and 95.56% is 8 or shorter, so a bin that wide
trips the long test on its upper edge. CDR2 of 8 did the same, and CDR2 of 7
came back "unusually short" on the 1.6% below it while itself holding 30% of
the repertoire. One number and one rule now. After a panning this is
what says whether the selection was biased: a shift towards long CDR3s, an
enrichment in charged residues, a depletion of the tyrosine and glycine that
are the
staples of natural CDR3s. Drop a deliberately charged set in and lysine comes
out
enriched by thirty points over the reference, with tyrosine and glycine
depleted, which is exactly the kind of signature a charged target leaves
behind.

With only a handful of sequences the comparison is coarse by construction: one
sequence in ten is a 10% bar. Read it for the direction, not the number.

**A note if you submitted a conventional VH.** The reference is a *VHH* repertoire.
A VH compared against it may legitimately show FR2 positions as unusual, that
is
the difference between a VH and a VHH, not a defect in your sequence. The app
warns
when VH sequences are present.

### 3.11b Closest structure

Has anything like this already been solved? Each sequence is compared against
a snapshot of **SAbDab2**, Oxford's structural antibody database, restricted
to its single-domain entries. A close hit gives you a modelling template and,
where the entry is a complex, an epitope somebody has already looked at. A
distant one tells you the scaffold is unusual, which is worth knowing for a
different reason.

**Read the CDR3 column first.** Two VHHs can sit at 90% identity over the
framework and have CDR3 loops with nothing in common, which is exactly the
case where the overall number misleads. The two are reported separately and
never combined into one score. The CDR3 column is empty, not guessed at, when
the query could not be annotated.

Each hit carries every structure containing that sequence, best resolution
first, with the method, the species, and what it was bound to. The gap between
the best hit and the next is stated: a top hit several points clear of the
field is a single close relative, a flat list is a family, and the two mean
different things for what you do next.

**Shark VNAR entries are excluded by default.** They are single domains but
not VHHs, so a VNAR hit answers a question about a different molecule. They
are kept in the index and labelled rather than dropped at build time: if your
closest relative really is a VNAR, you should be told that rather than handed
a more distant VHH with nothing saying otherwise.

**This is a snapshot, and the screen always says when it was taken.** SAbDab2
is updated weekly from the PDB; the file shipped here is not. The extraction
date is read from `data/sabdab/meta.json`, written by the build script from
the export's own update dates rather than from the clock, and the screen turns
it into a sentence every time it draws results. Past
`sabdab.STALE_DAYS` the sentence becomes a warning that names how many weekly
updates have been missed and points at the live database. So a structure
solved last month cannot appear here, and the app says so rather than letting
an empty result read as "nothing like this exists".

**The data is CC-BY 4.0, not MIT.** The rest of this repository is MIT; the
contents of `data/sabdab/` are not, and `data/sabdab/LICENSE` says so. If a
result from this screen reaches a paper, cite SAbDab2: Schneider C, Raybould
MIJ, Deane CM, *SAbDab in the age of biotherapeutics*, Nucleic Acids Res
50(D1):D1368-D1372 (2022),
doi:[10.1093/nar/gkab1050](https://doi.org/10.1093/nar/gkab1050).

**Rebuilding it.** Download the single-domain summary from SAbDab2 and run
`python tools/sabdab/build_index.py <export.csv>`. The script derives the
shipped index: one row per distinct VH sequence, every structure that
contains it, and only the columns the app reads. It refuses an export whose
columns it does not recognise rather than producing an index with a silently
empty field, and it drops rows with no VH (single-domain light chains) and
sequences carrying `X`, counting both in the metadata. Nothing in
`data/sabdab/` is edited by hand.

One thing was checked rather than assumed: SAbDab2's CDR columns are the same
IMGT windows this app annotates with. Twenty-five entries were compared
residue for residue and all three CDRs agreed on every one, and a test keeps
checking a sample, because the CDR3 identity column would otherwise be
comparing two different substrings.

### 3.11c Where the reference matrix comes from, and rebuilding it

Two screens read the same two files: `data/vhh_position_freq.csv`, the IMGT
position-frequency matrix, and `data/vhh_position_meta.json`, its metadata and
the CDR length distributions. The Repertoire screen calls a residue unusual
against them, and the synthetic generator (§3.1b) samples frameworks from them.

**They are built by a script, which they were not before November 2026.** Until
then the matrix was simply in the repository: the source was named and the paper
was cited, but nothing recorded which download it came from, on what date, or
what had been filtered out to get it. It could not be rebuilt and it could not
be checked, which for the file that decides what counts as an unusual residue is
the wrong state for it to be in.

`tools/plabdab/build_matrix.py` is that derivation. Download the **VHH
sequences** file from
<https://opig.stats.ox.ac.uk/webapps/plabdab-nano/> and run

    python tools/plabdab/build_matrix.py <vhh_sequences.csv.gz> --downloaded 2026-11-16

It keeps distinct sequences only, drops any carrying a residue outside the
twenty standard ones, drops fragments shorter than `MIN_LENGTH`, numbers the
rest with ANARCI in the IMGT scheme against the alpaca germlines, and writes
both files with every count of what it dropped recorded in the metadata. The
position order, the region boundaries and the amino-acid alphabet are imported
from `generator.py` rather than restated, since that module reads the file this
script writes.

**It reproduces the matrix that was already committed, byte for byte**, from the
April 2024 download, and that is the only evidence that the filters above are
the ones originally applied: they were recovered by reproducing the output, not
read off a note. One thing remains unknown and is marked as such in the script.
Any length cut-off from 99 to 101 residues separates the seven fragments in that
download from the 1958 sequences that were kept, so the original value is
somewhere in that range and cannot be pinned down further. `MIN_LENGTH` is set
to 99, the low end.

Run the script with `--check` to compare a rebuild against the committed files
without writing anything; it exits non-zero on any difference. That check is
not in the test suite, because the download is a 2 MB file that is not in the
repository and numbering two thousand sequences takes about half a minute. What
the suite checks instead is in `tests/test_position_matrix.py`: that the
committed matrix and metadata are internally consistent, that the two screens
read their captions out of the file rather than restating them, and that the
script's filtering and aggregation do what this section says.

**Updating it is not urgent, and that is a real difference from SAbDab.** The
closest-structure index (§3.11b) goes out of date in a way that matters, because
one new entry can be exactly your best hit, which is why the app warns when that
snapshot is old. This matrix answers a question about a population instead: what
residues natural VHHs carry at each position, and in what proportion. Those
frequencies are stable at this sample size, so there is no staleness warning on
this screen and none is wanted. What would change on a rebuild from a larger
download is the handful of residues sitting near `repertoire.RARE_THRESHOLD`,
which is why that constant's entry in the provenance register says it has to be
re-examined against the new matrix rather than carried over.

**What this reference is, and is not.** These are nanobodies collected from
patents and the academic literature. They are not a naive immune repertoire:
they are biased towards sequences somebody thought worth publishing or
protecting, and a newer download would carry the same bias. "Natural
repertoire" on the Repertoire screen means this reference set, which the screen
names, and the caption says so.

### 3.12 Clonal families

This is the tab for triaging panning output. The first question after a
screening is
not how good each clone is, but **how many different clones you actually
have**, a
plate of picked colonies is routinely the same few lineages over and over, and
properties computed on 16 reads that represent 3 lineages will mislead you
three
times over.

Grouping is done on **CDR3**, because CDR3 is what differs between independent
lineages while the frameworks stay nearly constant.

**How it works.** Every pair of CDR3s is aligned (global, BLOSUM62, gaps −11/−1) and
scored for identity, strictly identical residues over the length of the longer
CDR3. Those identities become a distance matrix (`1 − identity`), which is
clustered
hierarchically and cut at your threshold. This is the same procedure as the
Sanger
screening notebook, so the app and the notebook give the same families for the
same
reads.

**The three controls.**

*CDR3 identity threshold*, 50–100%, default 80%. Two sequences at or above it belong
to the same family. At 100% only strictly identical CDR3s group together.

*Linkage.* `complete` guarantees that **every pair** inside a family meets the
threshold, the conservative reading of "same family". `average` merges on the
mean
distance and is more permissive, so a family can then contain pairs that fall
below
your threshold. The family table's `min_identity` column is there to catch
exactly
that: it reports each family's worst internal pair, and a value under your
threshold
tells you `average` merged across it.

*Same CDR3 length only* forces CDR3s of different lengths into different families
whatever their alignment. Off by default, because a one-residue indel in a CDR3
is a
plausible sibling rather than a new lineage. Turn it on if you want strictly
length-matched families.

**What you get.** Four numbers at the top, sequences grouped, families, singletons,
and redundancy (sequences per family). Redundancy above roughly 2 means you are
re-picking the same lineages and could screen more colonies for the same
effort.

Then a family table, with for each family its size, how many distinct CDR3s it
contains, its worst internal identity and similarity, its CDR3 length range,
and a
**representative**: the family's most frequent CDR3, a reasonable default for the
clone to carry forward.

A dendrogram draws your threshold as a dashed line; branches joining to its
right
are separate families. Move the slider and watch which groups merge: that is
the
honest way to judge how robust a family is. A grouping that holds from 70% to
95% is
real; one that appears only at 78% is an artefact of where you put the line.

**Identical CDR3s are drawn on the 100% line.** They join at a distance of
zero, which is exactly where the identity axis ends, so the link used to be
hidden under the axis itself and the most clear-cut result in the plot, two
reads of the same lineage, was the one you could not see. Those links are now
drawn as a thick bar at 100%, with a dot on each sequence that has an identical
twin, and the axis is extended slightly past 100% to leave room for them.
Nothing is moved off 100%: the bar sits where the merge really is, and the
extra room is in the axis rather than in the data. Two sequences joined by one
of those bars have exactly the same CDR3, whatever the threshold is set to.

Finally a per-sequence assignment table, and CSV downloads of the families, the
assignment and the CDR3 identity matrix, plus a FASTA of one representative per
family, which is usually what you actually want to order or subclone.

**Reads behind a family.** When the sequences came from the Sanger screen
with their counts (§8.5), the family table gains an `identical_reads` column
after `n_sequences`, and the assignment table one after `name`. A family's
total adds the counts of its distinct proteins, each protein once: if you
ticked a duplicate back on, it carries the same count as its original, and
adding both would count those reads twice. A family with a member that has
no count, a sequence pasted by hand next to the ones sent from the Sanger
screen, has no total rather than a total that leaves that member out. A
sequence with no count shows an empty cell, not a zero.

This is the number the default selection would otherwise hide: one entry per
unique protein makes a lineage picked seven times look like one picked once.
It counts reads, not clones (§8.5). The four numbers at the top of the tab
still count sequences, not reads.

A multi-domain construct cut into its domains (§3.1d) gives domains named
`<name>_D1`, `_D2`: they carry no count, because the count was written for
the whole chain.

**Every read, by protein and family.** The analysis holds one entry per
distinct protein, but a screening is read as a run: forty chromatograms, some
of them the same clone, some of them siblings. When the sequences came from
the Sanger screen with the names of their reads (§8.5), the tab adds, under
the assignment, a table with **one row per read**:

| Column | What it is |
|---|---|
| `read` | the read's name, as given in the Sanger screen |
| `protein` | the sequence of the analysis that stands for it: reads with the same `protein` gave exactly the same VHH |
| `family` | that protein's clonal family at the current threshold; empty when it has no CDR3 to group on |
| `cdr3` | the protein's CDR3 |
| `reads_of_protein` | how many reads gave that protein |

Rows come family by family, F01 first, then protein by protein, the one with
most reads first, and the reads of a protein in run order. It moves with the
threshold, like the rest of the tab. If you ticked a duplicate back on before
sending, the read is still listed once, under its original.

Above it, a figure drawn from that table and nothing else: one row per
distinct protein, named on the axis, with a horizontal bar as long as its
number of reads and the number at its end. The proteins of one family sit
together on a band, alternately shaded, with the family and its reads in
total written to the left. A family of one long bar is one protein picked
again and again; a family of many short bars is a lineage seen as many
siblings. Every protein is named, the one read once as legibly as the one
read nine times: a first version stacked the proteins of a family into one
bar, where a segment one read wide had no room for its name. The table is
downloaded as `reads_by_family_<threshold>pct.csv`.

What it does not hold: reads that gave no VHH in the Sanger screen
(frameshift, no FR4, no PelB) never reached the analysis and are in that
screen's results table, not here; and a sequence whose header names no reads,
pasted by hand or written with the bare count, is listed under the table as
not covered. The reads come only from the headers, so a FASTA edited by hand
gives the reads its headers say.

**Two honest limits.** Families are a *hypothesis* about shared lineage drawn from
CDR3 similarity alone; two unrelated lineages can converge on a similar CDR3,
and
true siblings with a heavily mutated CDR3 can be split. And sequences whose
CDR3
could not be annotated are left out rather than guessed at, they are listed
explicitly when that happens.

The CDR3 identities in this tab are divided by the length of the longer CDR3,
not by the alignment length as in the Alignment tab (§3.9), so the two CSV
files can give different values for the same pair. The tab says so under its
downloads.

### 3.13 DNA

Back-translation into *E. coli* codon-optimised DNA.

Each residue first takes the most frequent *E. coli* codon. The sequence is
then
repaired wherever it contains a restriction site you asked to avoid or a
homopolymer
run longer than six, by swapping the offending codon for the next synonymous
one.
Finally the GC content is balanced, because optimising codon frequency alone
pushes GC
to about 63% and synthesis vendors flag anything above 60%.

Controls: which restriction sites to avoid (17 available, all selected by
default),
whether to append a TAA stop, and the maximum GC fraction.

**Every output is verified by translating it back and comparing to the input.** If the
round trip fails the app says so in red and tells you not to order that
sequence. For
DNA you are going to pay to have synthesised, that check is worth its cost.

The optimiser maximises codon frequency, balances GC and removes
cloning-unfriendly
motifs. It does **not** model mRNA secondary structure near the ribosome
binding site,
codon-pair bias or tRNA availability. Run the output through your synthesis
vendor's
own checker before ordering.

A **Send to gene diagnosis** button passes the sequences straight to §9, where
the
frame, rare-codon and GC checks run on them, including the GC balancing this
optimiser does globally but not window by window.

### 3.14 Constructs

Assemble a VHH into the construct you will actually order, and get the mass, pI
and DNA of the finished protein rather than of the bare domain. The practical
reason: a VHH is 13 kDa with a pI near 8.6, and the same VHH with a FLAG tag is
a
different protein on a gel and on an ion-exchange column. Four aspartates will
move the pI by two units, and you would rather know that before ordering than
after the purification misbehaves.

**Formats.** *Monovalent* is one VHH with whatever tags you add. *Bivalent* is the
same VHH twice, which raises apparent affinity through avidity, not affinity.
*Biparatopic* is two different VHHs against the same target, which needs
non-overlapping epitopes, picking the same VHH twice there makes a bivalent
construct and the app says so.

**Linkers.** A list from a direct fusion up to (GGGGS)4, plus rigid (EAAAK)
helices for when you want fixed spacing rather than a floppy tether. (GGGGS)3
is
the default for a bivalent construct, long enough for both domains to bind
independently. Fusing two VHHs with no linker raises a warning, because the
domains will interfere and that is almost never what you want.

**Tags.** His6, His8, HA, c-Myc, FLAG, Strep-II, Avi, the original SpyTag, and TEV,
thrombin and sortase sites. Each carries a short note. The sortase motif has to
be
last (LPETG is cleaved between T and G, so anything after it is lost) and the
app
warns if you put something after it.

**What is deliberately missing, and why.** SpyTag2 and SpyTag3 are not in the
list, and neither are the camelid hinges. Only the original SpyTag is included.
Writing the others from memory would risk handing you a sequence that is one
residue wrong, which you would discover only after the synthesised gene
arrived.
The *Custom pieces* expander takes any peptide you paste, with a label, at
either
end, that is the honest way to handle a sequence this app cannot vouch for, and
it is where those belong.

**Verify everything anyway.** Tag sequences differ between vectors and between
papers. The app says so on every run, and it means it: a one-residue difference
will not show up until the protein does not work.

**What you get.** A schematic drawn to scale with VHHs, linkers and tags
distinguished; length, mass, pI and A280 each with the delta against the bare
VHH;
a segment table giving every piece's exact coordinates; the full property set;
the
protein sequence; and codon-optimised DNA for the whole construct, with the
same
restriction-site avoidance as the DNA tab and the same round-trip verification,
the DNA is translated back and compared to the construct before it is shown.

### 3.15 Download

This tab is the whole run in one place; each individual figure and table also
carries its own data beside it, throughout the app (§2.1).

The results table as CSV, the figures as 200 dpi PNG, and a full PDF report.
Above 10 sequences the charge and hydropathy profiles come as a ZIP with one
PNG per sequence rather than as one figure, which would be too large for the
server to draw (§3.4).

The report is built on demand because it takes a few seconds. It contains the
physico-chemical summary, then one section per sequence (properties,
developability
flags, regions, the sequence, hallmarks, germline, liabilities), all the
figures, and
a page of caveats.

The **Include the per-sequence secondary-structure plots** checkbox adds one
page per
sequence. It is ticked automatically up to six sequences; beyond that those
plots are
most of the file size and most of the build time.

---

### 3.16 Session and methods

The app keeps nothing. That is deliberate, it is why no sequence you submit can
be read by anyone else, and it has a cost: an analysis you ran in March cannot
be looked up in September, and a figure in a manuscript rests on a page nobody
can rebuild. "I used the VHH tool box" names a tool and not a run. The pH, the
profile window and the annotator are all choices, and the annotator in
particular can differ between two servers running the same code, because ANARCI
is installed beside the app rather than by it.

This tab is the answer that needs no database: a small file you keep.

**Save this run** writes a JSON file holding the sequences and the three
settings, and nothing else. What followed a name on its FASTA header line,
such as the `same_protein_reads=` the Sanger screen writes (§8.5), is part of
the input and is kept too, under `descriptions`, and put back after the name
when the session is reopened. A file written before that key existed reads
as having none. No computed value is in it. Reopening it recomputes
everything with whatever version is running then, which is the point: the
version that wrote the file is recorded in it, so a number that comes out
differently is visible instead of being carried forward. The file contains your
sequences, so it is exactly as confidential as they are.

**Reopen a session** takes such a file, puts the sequences back in the analysis
input and the three settings back in the sidebar, and leaves you to press
**Analyze**. Four things make it refuse rather than half restore a run, because
a screen that looks like the saved one and is not is worse than an error:

- a file whose format number this version does not read;
- a setting outside what the sidebar can show;
- a profile window that is not a whole number;
- a sequence that is not text.

One case restores partly and says so: a session saved with the annotation
method set explicitly to **anarci**, reopened where ANARCI is not installed.
The sequences and the other settings come back, the method is left alone, and
the screen says that the CDR boundaries will not match the original run.

**Material and methods** is a paragraph assembled from the same record. Every
sentence names a setting that was actually used, which is why it is generated
rather than offered as a template with blanks to fill: a template is how a
methods section comes to describe IMGT numbering on a server that fell back to
the regex anchors. It names the annotator that ran, not the one that was asked
for; it says that the mass, the pI and the extinction coefficients are
ProtParam values computed from the sequence and were not measured; and it
carries the version and the source fingerprint, because a release number alone
does not identify a build. The sequence names are left out, since they are
usually internal clone identifiers and this text is meant to be pasted into a
manuscript.

It describes the characterisation and the annotation, and nothing else. It says
nothing about the bench calculators, a cloning design or a structure, because a
session file records none of those.

To cite the exact code that produced a result rather than the latest release,
use the version DOI of the release you ran, from its Zenodo record. The
concept DOI in the footer always resolves to the newest one.

---

## 4. Structure

Every other section reasons from sequence alone, because a sequence is what you
always have. But several of the questions this app answers are structural
questions being approximated from sequence, and once a model exists the
approximation can be replaced by a measurement:

| Asked from sequence | Measured here |
|---|---|
| which cysteines pair: from IMGT positions and a canonical-pair assumption | the SG–SG distances |
| a liability motif, wherever it occurs | whether that motif is buried or on the surface |
| hydrophobicity in a sliding window | hydrophobic area that is contiguous **in space** |
|, | which residues contact the antigen |

The last row is the point: contact residues are not inferable from sequence at
all.

### 4.1 What it accepts

`.pdb`, `.cif`/`.mmcif`, and gzipped versions of either. Crystal structures
from
the PDB, AlphaFold2, AlphaFold3 and ColabFold models are all read directly,
pLDDT included.

For **AlphaFold3**, upload the **.zip** it gives you, as downloaded from
AlphaFold Server or zipped from your own run. The app picks the models out of
it, lets you choose which one to look at (sorted by AlphaFold3's ranking score,
best first), and reads the confidence files that sit beside each `.cif`:
ipTM, pTM, the clash flag and the PAE matrix. None of these are in the `.cif`
itself, so a `.cif` uploaded on its own gives pLDDT only. The `msas/` and
`templates/` folders are never opened; if the zip is over the 20 MB upload
limit, delete them and zip again.

The app does **not** fetch structures for you, deliberately: downloading on
your
behalf would mean this server making requests that look like they came from
you.
Download from `rcsb.org` or `alphafold.ebi.ac.uk` yourself and upload the file.

For a VHH–antigen complex, download the **whole entry** rather than one chain,
otherwise there is no interface left to compute.

If the file holds several models (an NMR ensemble, or several predictions) only
the first is used, and the app says so.

**If you have no structure to hand**, *Load an example structure* brings in PDB
entry 1MEL, the camel VHH cAbLys3 bound to hen egg-white lysozyme (Desmyter et
al. 1996, doi:10.1038/nsb0996-803). It ships with the app, in
`data/examples/`, because the app does not download structures for you. It is a
crystal structure, so the B-factor column really is a B-factor; it is a
complex, so the interface view has something to measure; and both of its
molecules are in the bundled sequence library, as `cAbLys3` and
`hen-lysozyme`, so *Annotate against* can be pointed at either without
uploading anything. PDB archive files are public domain (CC0 1.0), and the
entry is cited on the screen that offers it.

### 4.1b The amino-acid sequence of each chain

Under the chain table, *Amino-acid sequence of each chain* opens two sequences
per chain, which are not the same thing and are worth telling apart.

**Modelled** is what the coordinates hold, residue by residue. It is the
sequence every measurement on this screen is made on.

**Declared** is the sequence the file says the chain has: the SEQRES records of
a PDB file, `_entity_poly` of an mmCIF. That is the construct that went into
the crystal or the prediction, tags and all. It is routinely longer than the
modelled sequence, because disordered termini and loops have no coordinates,
and residues that are declared and not modelled are shown in **lower case**,
counted at the N-terminus, inside the chain and at the C-terminus.

On the bundled 1MEL, chain A is 132 residues modelled out of 148 declared: the
first residue and the C-terminal `GRYPYDVPDYGSGRA` are in the file and not in
the coordinates. That is the ordinary case, not a defect in the entry.

Three things this panel is careful about. A residue that is modelled but
differs from the declared one is reported rather than aligned over, which is
how a modified residue, or a SEQRES somebody forgot to update, shows up at all.
A file that declares nothing, which is the usual case for a predicted model
written as PDB, says so instead of showing the modelled sequence twice. And
breaks in the residue numbering are **not** marked inside the sequence: an
IMGT-numbered or Kabat-numbered file skips numbers by design, so a jump in the
numbers is not evidence of a missing residue. The *Gaps* column of the chain
table counts those jumps, and the lower-case residues here are the ones that
are really absent.

Both sequences download as FASTA, and any chain can be sent straight to the
analysis section. Sending the **declared** sequence sends the tag with it, and
the analysis will read that tag as part of the protein, which changes the mass,
the pI and the extinction coefficient; send the modelled one unless you mean to
analyse the construct.

### 4.2 Choosing the chain, and what to annotate against

**Chain of interest** is the VHH, usually; everything per-residue describes it.
**Binding partner(s)** are the chains treated as the antigen.

**Annotate against** is the one that is easy to skip and worth understanding. A
model is routinely missing termini and disordered loops, and its residue
numbering may be sequential, IMGT, Kabat or whatever the depositor chose. Left
at *(the structure's own sequence)* the section works on exactly what is in the
file. Point it at one of the sequences loaded in the analysis section instead
and
the model is aligned onto that full-length construct, so CDR bands, regions and
liability positions line up with the rest of the app. The app reports how many
residues aligned and at what identity, and warns below 90%, if you see that,
check you have picked the same molecule.

Internally the mapping is keyed by **residue number**, not by position in the
chain. Those differ the moment a chain does not start at 1 or has a gap, which
is
most of the time.

### 4.3 Chains & confidence

A predicted model stores **pLDDT** in the column a crystal structure uses for
the
**B-factor**. The two mean opposite things (high pLDDT is good, high B is bad) and no field in either format states which it is. The app guesses from the value
range and the header, says why, and lets you override it.

For pLDDT the usual confidence bands are drawn, because the number is close to
meaningless without them: 90 and 60 are both "high-ish" until you know that
**70
is the line below which the backbone should not be trusted**. The residues
below
it are listed.

pLDDT is the model's confidence in itself. It is neither accuracy nor a
measurement of flexibility, although low pLDDT and genuine disorder do tend to
coincide. Side-chain placement is less reliable than the backbone even at high
pLDDT, which matters when you read the accessibility of a long side chain.

**AlphaFold3: ipTM and PAE.** When an AlphaFold3 `.zip` was uploaded, this view
opens with what pLDDT cannot say: whether the chains are placed correctly
**relative to each other**. A VHH and its antigen can both be folded with high
confidence and still be docked on the wrong face, and pLDDT will not show it.

- **ipTM, whole complex**, as AlphaFold3 reports it. With more than two chains
  it mixes every pair, so read the next line instead.
- **ipTM of the pair** you picked above (chain of interest against each binding
  partner), from AlphaFold3's `chain_pair_iptm`, with the lowest PAE between
  the two chains. Above **0.8** the arrangement is predicted with confidence,
  below **0.6** it has likely failed, and between the two correct and wrong
  arrangements both occur. These are the thresholds published with AlphaFold3.
- **The table of all models** in the archive. Agreement on a high ipTM is
  reassuring; disagreement, or agreement on a low value, means the interface is
  not settled.
- **The PAE matrix**, chain boundaries marked. The off-diagonal blocks are the
  inter-chain confidence: pale throughout means the placement is a guess, a dark
  stripe means some region, an epitope perhaps, is placed with confidence.

The **Interface** view repeats the verdict above its numbers, because a buried
surface measured on a model with ipTM 0.3 describes that model, not the
complex.

ipTM is a confidence, not an accuracy and not an affinity. It is pulled down by
disordered segments, a His-tag, a linker, a floppy terminus, even when the
interface is right, so predict the construct without its tags when you can.

Which matrix row is which chain is not written in the matrix. The app takes the
order from the summary's `chain_ids` (AlphaFold Server), then from the PAE
file's `token_chain_ids`, then from the order of chains in the `.cif`, and says
which it used.

### 4.4 Disulfides

Measured, not inferred. A pair of SG atoms closer than **2.5 Å** is a bond;
anything else is a free thiol. The counts are compared with the sequence-based
prediction from §3.7 and with the `SSBOND` records in the file, and
disagreements are reported rather than resolved silently.

When the counts disagree, the measurement is the one to believe, but check
first
that the model covers every cysteine: a cysteine in an unmodelled loop cannot
be
seen to pair.

### 4.5 Exposure

Absolute accessibility in Å², divided by the maximum that residue type can
have,
so a Trp and a Gly are comparable. At or below **20%** is called buried, at or
above **50%** exposed, and the band between is left as *intermediate* rather
than
forced into one of the two.

Computed with Biopython's Shrake–Rupley implementation (1.4 Å probe) and
normalised by the residue maxima of Tien et al. 2013 (PLoS ONE 8:e80635). One
caveat worth stating because it is easy to miss: those maxima were derived with
DSSP, i.e. the Lee–Richards definition, and Shrake–Rupley is a different
numerical approximation of the same quantity. The buried/exposed call is robust
to that; a relative accessibility quoted to the percent is not.

Waters are removed first. Ligands are kept, because a bound ligand really does
cover the surface underneath it. When a binding partner is selected, these are
the accessibilities the residues have **in the complex**.

### 4.5b CDR3 shape

A VHH paratope is mostly CDR3, and the same number of residues can be arranged
two very different ways: a long loop extending away from the domain, or one of
the same length folded back over the framework-2 face. **Compactness** is the
Therapeutic Nanobody Profiler's single number for that difference, the loop's
length in residues divided by how far it reaches. Low means extended, high
means folded over FR2.

It is the one TNP metric this app can compute, and it needs the model. The
screen reports the value, the number of CDR3 residues measured, the reach in
angstroms, and a flag against the clinical-stage range (0.56 to 1.61, see
§3.8b).

**This is a reimplementation from the paper's prose, not from the authors'
code, and it has not been checked against their values.** Two choices were
forced and neither is stated in the paper: the anchor point is the midpoint
between the CA atoms of the two residues flanking the loop, and the reach is
the greatest CA distance from that point. A different reading puts the numbers
on a slightly different scale, and the published thresholds are calibrated on
theirs. Use it to rank your own panel. For a value you intend to compare
against the clinical range, run the sequence through the authors' web
application.

If part of the loop is missing from the model the reach is a lower bound and
the compactness an upper bound, and the screen says so with the number of
missing residues. If the loop or either anchor is absent entirely, no value is
reported.

Both conformations are represented among clinical-stage nanobodies, so a value
inside the range is not an argument for either shape.

### 4.6 Liabilities in 3D

The join worth uploading a structure for. The analysis section flags a
deamidation, oxidation or glycosylation motif wherever it occurs; it cannot
know
whether the motif is on the surface or packed into the core. A buried motif is
largely inert. An exposed one in a CDR is a real problem.

Each liability from §3.7 gets its measured relative accessibility, its
buried/intermediate/exposed call, and the residue number it has in the model,
so
you can find it in the 3D view. Motifs in unmodelled regions are reported as
*not modelled* rather than as buried, the two are very different claims.

The sequence-based `risk` column is left untouched on purpose. Downgrading it
automatically because a residue looks buried in one static conformer would be
overclaiming. Read the two columns together.

**The weighted score** is the correction §3.7 says the sequence-only section
cannot make, and it is a tick box rather than the default:

    weighted = score x relative accessibility x pLDDT/100

A buried motif goes to nearly zero, an exposed one keeps most of its score,
and a residue in a low-confidence loop is discounted. Switch it on and the
table gains a `weighted_score` and a `pLDDT` column.

Three things about it are worth knowing before you quote a number from it.

*The weights are this app's choice, not a published formula.* Multiplying by
the accessibility and by pLDDT/100 is the obvious arithmetic and nothing fixes
it: a square root, a floor below which a motif is simply dropped, or a sigmoid
on pLDDT would each be defensible and give different numbers. Use the weighted
column to rank motifs within one model, never as an absolute risk.

*The risk category is not recomputed.* It stays the sequence-based one, for the
reason in the paragraph above.

*An unmodelled residue gets no weighted score rather than a zero.* "Not in the
model" and "buried" are different claims, and a zero would quietly promote an
unresolved loop into a solved problem.

When the B-factor column is being read as a B-factor rather than as pLDDT, no
confidence factor is applied and the weighting is by exposure alone: an
experimental B-factor is not a confidence on the 0 to 100 scale, and dividing
it by 100 would both scale by an arbitrary number and invert the meaning.

### 4.7 Surface patches

What drives aggregation is hydrophobic area that is **contiguous on the
surface**, which a sliding window over the sequence cannot see: two residues
far
apart in sequence can sit side by side on the fold. This groups solvent-exposed
V, I, L, M, F, W, Y residues whose side chains come within a contact distance
of
each other, measured between closest heavy atoms, not between centroids, since
Trp and Arg carry their bulk far from the backbone.

Three thresholds, all sliders:

*Minimum relative accessibility* (default **0.15**) is deliberately well below
the 0.50 that counts as "exposed" elsewhere, for a structural reason: a residue
in the middle of a patch is half-covered by the patch's own other residues, so
requiring each one to be exposed in its own right is a good way of never
finding
a patch. On the one complex this was checked against, the known dimerisation
patch is found at 0.15 and missed at 0.20, a cliff one residue wide. Treat the
default as a starting point, not a validated parameter.

*Contact distance* (default 5.0 Å) barely changed the answer over 5.0–7.0 Å in
that same check.

*Minimum patch size* (default 3), fewer than three residues is not a patch.

**A transparent composite, not SAP or CamSol.** Those methods are parameterised
against experimental aggregation data this app does not have. This asks a
simpler
and fully stated question, and the thresholds are yours to move. Read it as
*here
is a hydrophobic area worth looking at*, never as a predicted aggregation rate.

### 4.8 Interface

Only shown when you select a binding partner.

A residue is at the interface if it loses solvent accessibility when the
partner
is present. **ΔSASA** (accessible alone minus accessible in the complex) is the
standard operational definition, and unlike a distance cutoff it weights each
residue by how much surface it actually commits to the contact.

With one partner you also get the buried surface area per side. For reference,
an
antibody–antigen interface typically buries 600–900 Å² per side; a VHH, with
one
domain instead of two, often sits at the lower end or below it. A much smaller
number is worth suspicion, in a crystal structure it may be a packing contact
rather than the biological interface.

When the model is annotated against a sequence, the buried surface is also
broken
down **by region**, which answers the question people actually have: how much
of
the binding is done by the CDRs. A framework contribution is normal for a VHH,
the FR2 face that would be the VL interface in a conventional antibody is
solvent-exposed and often takes part in binding.

The same calculation run the other way round gives the **epitope**: the
residues
of the antigen that the VHH covers. That is a structural epitope from one
model,
not a functional one, it says which residues are covered, not which ones the
binding energy depends on. Those are different sets, and telling them apart
needs
mutagenesis.

### 4.9 3D view

3Dmol.js, loaded from a CDN. Colour by chain, N→C rainbow, pLDDT/B-factor or
buried→exposed; optionally show the surface; and highlight the disulfides, the
free thiols, the largest hydrophobic patch or the exposed liabilities as
sticks.

If the panel stays blank your browser could not reach the CDN. Every table and
figure in this section is computed server-side with Biopython and is
unaffected.

### 4.10 What this section is not

It measures **one static conformer of one model**. It does not predict
structure,
does not dock, does not estimate affinity, and does not model flexibility. For
a
predicted model, side-chain accessibility is indicative rather than measured,
because side chains are the part a predictor places least reliably.

---

## 5. Batch & QC

The first section of the **Bench** group, and named differently from it so
the home page does not show the same word twice.

Every other section reasons about a sequence. This one is about the tube: how
much protein is in it, whether it is the protein you think it is, and how much
labelling reagent to add.

It is the arithmetic that gets done on the back of a glove box on a Friday
afternoon, which is exactly why it is worth writing down once. The views start
from the molar mass, extinction coefficient and lysine count that the analysis
section already derives from the sequence, so none of those has to be typed
again or looked up wrong. The phage titre, which needs no sequence, has its
own section (§7).

Load your sequences in the analysis section first and pick one at the top. The
calculators still work without that, with the molar mass and extinction
coefficient typed by hand, but typing them is the most common way of getting
this wrong.

**No empirical model lives in this section.** Every number is a measurement you
supply, a constant that cites its source, or arithmetic on those two. Nothing
predicts a labelling efficiency, a yield, or how a conjugate will behave: those
depend on your protein and your hands.

### 5.1 Quantify

Concentration from a measured A280, by Beer-Lambert, with the extinction
coefficient computed from the sequence rather than assumed. The generic
"1 mg/mL = 1 AU" is wrong by about a third for a typical VHH.

Inputs: the A280, the dilution factor (1 for a neat sample, 10 if you measured
10 uL in 90 uL of buffer), and the path length (1 cm for a cuvette; a NanoDrop
pedestal already reports a 1 cm equivalent). Outputs: mg/mL and uM, plus the
total in ug and nmol if you give a volume.

**The A280 is measured; the concentration is not.** The two concentration
figures are labelled *derived* on screen, and the caption underneath says what
they rest on: Beer-Lambert run on your reading with an extinction coefficient
that ProtParam predicts from the sequence, unless you typed your own. A
predicted coefficient carries its own error into every mg/mL downstream of it,
including the batch sheet, so the label stays with the number. What makes a
concentration a measurement is an amino-acid analysis, or an A280 read against
a standard of known concentration.

**Nothing is prefilled.** The extinction coefficient and the molar mass start
empty unless a sequence fills them. When one does, they follow it: picking
another protein replaces both with the new protein's values, including values
you typed for the previous one. Until December 2026 they did not, and the
previous protein's numbers stayed in the fields under the new name (§2,
**Settings are kept for the whole session**). The same holds for the molar
mass of the Convert and Couple views and for both fields of the purification
balance. An earlier version seeded them with
28000 /M/cm and 14000 Da, which are plausible for a VHH and have no source:
typing an A280 with no sequence loaded then produced an mg/mL that looked
exactly like one computed from a real sequence. The same applies to the
conjugation and purification views, where an arbitrary molar mass would have
set a reagent excess or scaled a whole table of yields.

**Cystines formed or all reduced.** Pairing two cysteines adds exactly
125 /M/cm, so the gap between the two values is 125 times the number of
disulfides, and the *relative* gap depends entirely on how many cysteines the
sequence has. Recomputed across this app's own sequence library, as a fraction
of the cystine value: 0.35% to 0.86% for the sequences carrying exactly one
pair, 1.32% for hen lysozyme, and 6.17% for human serum albumin, whose 35
cysteines are seventeen pairs and the free thiol at Cys34. That is the largest
gap in the library, though not its most cysteine-rich sequence, which is mouse
serum albumin at 36 cysteines and 5.55%. An earlier version of this manual
said "about 1%", which held for a typical VHH and was wrong by a factor of six
for a cysteine-rich construct; the version after it said 0.5% to 0.9%, a lower
bound none of the single-pair sequences in the library actually reaches. This is the choice nobody makes explicitly. A VHH from
the periplasm has its canonical disulfide formed, so the cystine value is
usually the right one.

**A260, optional,** buys you the 260/280 ratio. A pure protein sits near 0.57.
Above about 0.8 there is enough nucleic acid for the A280 to overstate the
protein, and the concentration becomes an upper bound rather than a
measurement. The app says so rather than reporting a number that looks the same
as a good one.

Underneath, a dilution: give a target concentration and a final volume and it
tells you how much sample and how much buffer. It refuses to dilute upwards,
which is the arithmetic a spreadsheet happily does.

### 5.2 Mass check

Is the thing in the tube the thing you think it is? Give a measured mass and
the app compares it against the sequence.

A deconvoluted mass from an intact LC-MS run is an **average** mass, so that is
what is compared. The monoisotopic value is reported alongside for when you are
looking at an isotope envelope instead.

When the mass does not match, the app lists the modifications that would
account for the difference **and that this sequence allows**. The second half
matters: gluconoylation needs an N-terminal His-tag, methionine excision needs
an N-terminal methionine, pyroglutamate needs an N-terminal Gln or Glu. An
explanation that cannot apply to your protein is not an explanation, so it is
not offered.

Each delta is computed from a chemical formula rather than copied from a table,
so any of them can be checked by hand:

| Difference | What it usually is |
|---|---|
| about -131 | the N-terminal methionine was excised |
| -2 per bond | a disulfide formed |
| -17 | pyroglutamate from an N-terminal Gln |
| -18 | pyroglutamate from an N-terminal Glu |
| +16 | an oxidation, usually on a methionine |
| +178 | gluconoylation of an N-terminal His-tag, a documented *E. coli* artefact |
| +258 | the phosphorylated form of the same artefact |
| +22, +38 | a sodium or potassium adduct, not a modification of the protein |

**Candidates are offered, not chosen.** More than one combination can land on
the same number, and picking one for you would be presenting arithmetic as an
identification. A peptide map settles it.

One thing to check before believing a mismatch: the comparison is against the
sequence you loaded. If the real protein carries a tag, or has had one cleaved,
compare against that sequence instead.

### 5.3 Conjugate

How much labelling reagent to add. NHS esters react with the lysine side-chain
amines and the N-terminal alpha-amine, and the arithmetic is the one on every
vendor cheat sheet, written out so the units are visible:

```
nmol protein = volume (mL) x concentration (mg/mL) / molar mass (kDa)
nmol reagent = nmol protein x molar excess
volume (uL)  = nmol reagent / stock (mM)
```

The last line is the one worth remembering: **a millimolar stock is one
nanomole per microlitre.**

**Reconstitution and the working stock are two steps,** as they are in the
vendor protocol. NHS esters hydrolyse in water, so the vial is reconstituted
concentrated and used at once, and the working stock is a dilution of that. The
app gives the solvent volume for the first and the dilution for the second.

**Only reagents whose molar mass was checked against a primary source are
listed,** and each one shows where its number came from. Anything else is
entered by hand. That is the honest option: a catalogue number is not a molar
mass, vendors renumber products, and a dye's extinction coefficient and 280 nm
correction factor are printed on the vial because they vary between lots. A
wrong molar mass does not fail loudly, it quietly changes the molar excess and
the result gets blamed on the chemistry.

Three things the app checks that a spreadsheet does not:

- **A volume too small to pipette.** Asking for 0.2 uL and delivering 2 uL is a
  tenfold error in the molar excess, invisible, in the direction that looks like
  it worked. The app offers a dilution instead, with the excess unchanged.
- **Co-solvent above about 10%** of the reaction, which is a protein problem
  rather than a labelling one if the reagent is in DMSO or DMF.
- **An excess beyond the number of primary amines,** past which the extra
  reagent can only react with amines already labelled or hydrolyse.

Then it names the spin desalting column that suits the final volume.

**Lysines in a CDR.** The app lists every primary amine with its region and
warns when any sit in a CDR, because an NHS ester cannot tell them from the
others and random labelling then risks the paratope. If that matters, a
site-specific route (sortase, an engineered cysteine, a C-terminal tag) is the
alternative. Which lysines are actually *accessible* is a structural question
this cannot answer: upload a model to §4.


### 5.3b Couple two proteins

The other half of **Conjugate**. That view adds a small reagent that arrives
as a weighed vial at a known molarity; this one adds a second protein, which
arrives as a solution in mg/mL, so the arithmetic runs through two molar
masses instead of one. A SpyTag/SpyCatcher pair, a sortase ligation, an
enzymatic conjugation.

    nmol A = volume (uL) x concentration (mg/mL) x 1000 / molar mass (Da)
    nmol B = nmol A x molar ratio
    mass B (ug) = nmol B x molar mass B (Da) / 1000
    volume B (uL) = mass B (ug) / concentration B (mg/mL)

the last line because a mg/mL is a ug/uL, which is the identity worth keeping
in your head when checking this at the bench.

**A is prefilled from the sequence, B never is.** A comes from the sequence
picked at the top when there is one, and is then theoretical: computed from
the sequence, not measured. With no sequence loaded, A is typed too and the
view refuses to compute until it has one. B is always typed, because B is
usually not the protein the screen is pointed at; run it through the analysis section to get its mass from its
sequence. The view refuses to compute until it has both, for the reason the
rest of this screen refuses: an invented mass would set the volume of B to
add, which is the one number this view exists to give.

**The molar ratio decides which partner is limiting.** At 1:1 they are
matched. Above 1 the excess is named in nanomoles, with the reminder that a
covalent one-to-one couple cannot consume it: it stays in the tube unless it
is removed afterwards. Below 1, B becomes the limiting partner.

**The conjugate mass asks whether the bond is a condensation.** It is not
assumed. A condensation releases one water, so the conjugate weighs the sum
of the two partners minus one water; an isopeptide bond, which is what a
SpyTag/SpyCatcher pair forms, is a condensation. Another chemistry may not
be. The app does not tabulate which pair does which, because that is a fact
about your reaction, and a delta taken from a table nobody checks is how a
wrong mass becomes a wrong identity. The water itself is not typed either: it
is derived from its formula with the atomic weights the Buffers section uses.
A's mass is theoretical whenever it came from the sequence. B's is whatever
you typed, which may be a measured mass from an intact LC-MS run of the
partner, and this view cannot tell. So the conjugate mass is at best as good
as the weaker of the two: it is what to compare a measured mass against, not
a measurement.

**No yield is predicted.** The ratio says what to add for a stoichiometry.
What fraction actually ligates depends on your partners and your conditions.
The conjugate concentration the view reports is the one that would hold if
every molecule of the limiting partner reacted: a ceiling, labelled as one.

Two practical warnings. A volume of B below what can be pipetted accurately
becomes a dilution of B, exactly as in Conjugate, with the note that the
molar ratio is unchanged and the error on it is not. And if adding B dilutes
A more than two-fold, the view says so, because a reaction that needs A to
stay concentrated will not get it.

### 5.3c Convert

Two conversions done constantly and constantly from a half remembered
formula. Neither has a fitted constant in it.

**A concentration, between mass and molarity.** Within one family it is a
decimal shift and no molar mass is read at all: a mg/mL is a g/L, and the
rest follows. Crossing between the families needs one, because a molar mass
is the only thing that relates a mass to a count of molecules. When that mass
came from a sequence it is theoretical, and the converted figure inherits
that: it is as good as the mass behind it, and the screen says so rather than
letting a nanomolar look measured. Without a molar mass the view refuses
instead of assuming one.

**A centrifuge, between rpm and relative centrifugal field.** The relation is
the definition of the quantity:

    omega = 2 pi x rpm / 60
    RCF   = omega squared x radius / g

with the radius in metres and g the standard acceleration of free fall. The
widely quoted shortcut, RCF = 1.118e-6 x r(mm) x rpm squared, is this same
expression with the factors collapsed; the app computes it out, so no fitted
constant appears anywhere.

The rotor radius is asked for and never assumed, because there is no such
thing as a default rotor: it is the distance from the axis to the point of
the tube you care about, usually the bottom, and it differs between rotors
and between positions in the same rotor. A speed converted with the wrong
radius is wrong in proportion to it.

The g here is a value fixed by convention rather than measured where you are,
which is exactly what makes a relative centrifugal field comparable between
laboratories: it is a ratio to that number, not to the gravity in your
building. The Provenance screen carries the declaration it comes from.

### 5.4 Purification balance

What came out of each step of a preparation, how much of the previous step
survived it, and how much per litre of culture. The other views in this
section are about one tube; this one follows the material through the
purification, and it is the page a platform hands to whoever asked for the
protein.

One row per step. Give each a volume in mL and a concentration, either as an
A280, which is divided by the extinction coefficient at the top and is
therefore **derived**, or as a reading in mg/mL from a method that does not go
through the sequence, a BCA or a Bradford, which is **measured** and takes
precedence on the same row. Name the method: a concentration without it cannot
be interpreted a year later. A row with no volume or no concentration is left
out rather than counted as zero, and rows can be added or removed.

**Crude steps are the reason this is not a column of divisions.** An A280 on a
lysate, a clarified supernatant or a flow-through is the absorbance of every
protein in it. Divided by the target's extinction coefficient it gives a
quantity of total protein expressed in the target's units, and a ratio between
that and a purified pool is not a recovery of the target: it is the most
flattering number on the page and the least true. Tick **Crude** on those
rows. They keep their total, because it is worth writing down, and stay out of
the recovery arithmetic. Cumulative recovery is therefore counted from the
first step that is not crude, which is named under the table, and is recovery
from capture onwards rather than from the culture.

The app says so rather than quietly producing a number when:

- a step recovers more than the one before it, which cannot happen and means
  a volume or a dilution factor is wrong;
- the steps being compared were not all quantified the same way, in which case
  the recoveries still appear, with the basis beside each row, and are
  approximate;
- an A280 was given with no sequence loaded and no extinction coefficient
  typed, in which case that row gets no concentration instead of a guessed
  one.

**Per litre of culture** appears once you give the culture volume. It is the
final counted pool divided by that volume, and it is the number a platform is
usually asked for.

The table downloads as CSV. Nothing is carried from here into the batch sheet:
retype the final row there, because a number you have not retyped is a number
you have not checked.

### 5.4b How much culture, for how much protein

The purification balance runs forwards: these volumes and absorbances came out
of a preparation, here is what it recovered. This view runs the other way,
which is the question asked before a preparation: somebody needs 5 mg, how much
culture do we set up.

**There is no yield model here and there will not be one.** A yield cannot be
predicted from a sequence, and a number that looked like one would be the most
dangerous figure in this app: plausible, precise, and wrong in a way nobody
notices until a purification has already run. What this view does is divide a
target by a yield **you measured on a previous preparation of the same protein
in the same host**. With no previous preparation to divide by, it says it
cannot help, and the yield box is empty rather than prefilled, for the same
reason the purification balance has no default extinction coefficient.

What you give it:

- **the target**, either as a mass in mg or as a concentration and the volume
  you need it in, in which case the mass is their product. Giving both is
  refused rather than resolved: if the two disagree, one of them belongs to a
  different plan, and silently preferring either would plan a culture for a
  quantity nobody asked for.
- **a margin**, in per cent, added to the target before dividing, for the
  material that goes to assay aliquots and stays in the column. It is yours to
  set. Nothing here knows what your steps lose.
- **the yield you measured**, by one of two routes, which must not be mixed:
  - *mg of purified protein per litre of culture*, from a preparation taken all
    the way through. The purification balance in §5.4 computes exactly this
    figure. The recovery is already inside it, so giving a recovery as well is
    refused: it would count the losses twice, double the culture, and look
    entirely reasonable.
  - *mg per litre expressed, plus the recovery*, for when what you know is the
    expression level and what a purification keeps. Both are needed, because
    expression alone says nothing about what reaches the tube.
- **the working volume of one flask**, optionally, which turns the volume into
  a number of flasks, rounded up: half a flask is a flask, and rounding down
  would plan a preparation that cannot reach its target.

It reports the culture volume, the protein to make including your margin, the
number of flasks, and one line saying exactly what was divided by what. Change
the host, the induction or the construct and the yield you divided by no longer
applies. The app cannot tell that it has changed.

### 5.5 Batch sheet

The page that goes with a tube when it leaves your bench. You give it a lot
number, who prepared it, the host, the purification, the buffer and the
storage, plus whatever you measured, and it produces a one-page PDF.

Four blocks, kept apart on purpose:

- **Preparation**, the free text. Nothing here can be checked by anything.
- **Measured**, what an instrument actually read: an absorbance, a volume, a
  deconvoluted mass. Nothing in this block uses the sequence. A field left at
  zero stays off the sheet, because a page full of zeros reads as a
  measurement of zero, and nothing is carried over from the other views: a
  number you have not retyped is a number you have not checked.
- **Derived from both**, which is where the concentration lives. A
  concentration in mg/mL is the number everybody calls a measurement and
  nobody measures: it is an absorbance divided by an extinction coefficient
  *predicted from the sequence*, then converted to a molarity with a
  *predicted* molar mass. The sheet prints which extinction coefficient it
  used, with the cystines formed or reduced, and says in as many words that
  the result rests on predictions. Total protein and the gap between a
  measured mass and the sequence sit here too, for the same reason.
- **From the sequence**, theoretical, every value of it, and labelled as such.

Keeping them apart is the only reason the sheet is worth generating. A
predicted extinction coefficient quoted a year later as though it had been
measured is the failure this layout exists to prevent.

**How the page shows it.** The lot number is printed under the title, on its
own line, because it is what identifies the tube. A one-line legend under it
says what *measured*, *derived* and *theoretical* mean on this sheet. A
heading that does not already say what kind of number its block holds is
followed by that kind in small capitals: *Preparation* is WRITTEN DOWN and
*From the sequence* is THEORETICAL, while *Measured* and *Derived from both*
already say it. The label column of each block is tinted by kind, green for
measured, amber for derived, blue-grey for theoretical and grey for what was
written down. The tint only helps the eye: the words carry the distinction,
so a sheet photocopied in grey loses nothing. The line saying that the sheet
is not a certificate of analysis, and when and by which version it was
generated, sit at the foot of the page, in the same place on every sheet.

The sheet is one page with every reading, a measured mass and the four derived
values filled in, which a test checks, for a sequence of up to 240 residues:
one VHH fits with room to spare, a biparatopic of two VHHs and a linker does
not. A longer sequence, or a long text in *Notes*, runs onto a second page,
and a long text wraps rather than running off the edge of the page.

If your concentration did not come from an absorbance, switch to **Determined
another way** and name the method. A BCA or a Bradford does not go through the
sequence, so it is a reading and is listed among them, with the method on the
sheet: a concentration without its method cannot be interpreted later.

If the measured mass is more than a couple of daltons from the sequence, the
screen points you at §5.2, which lists the modifications that would explain it
and that your sequence allows. The mass is almost never remeasured, so that
field sits behind a **Mass confirmed by MS** checkbox and, once ticked, comes
prefilled with the sequence mass so you only edit the digits that differ.
Leaving it unticked keeps the line off the sheet entirely, which is the point:
a batch sheet reporting a measured mass identical to the sequence, because
nobody touched a prefilled box, would be the same failure in a different
place. For the same reason the field follows the protein picked at the top:
picking another one replaces it with the new sequence mass, rather than leaving
the previous protein's in a field labelled measured. A record reloaded from its
JSON file keeps its measured mass, since reloading does not change the protein
picked.

**This is not a certificate of analysis.** That term means something specific
in regulated quality control: specifications, acceptance criteria, a release
decision and a signature. There is none of that here, and the PDF says so at
the bottom so the document cannot be mistaken for one later.

**Saving the record.** Beside the PDF there is a JSON file with the same
batch in it. The PDF is for a human and a freezer box; the JSON is for
whatever comes next, a lab database, a spreadsheet, a script that collects a
year of preparations. What it holds is the inputs, the text you typed and the
readings you entered, which are the part that cannot be recomputed, together
with the page as it was rendered so that a reprint can be compared against the
original rather than assumed to match it.

**Reuse a saved record** at the top of the view takes that file back and fills
the form with it. The app stores nothing, so the file is the record: keep it
with the PDF. The derived values are not restored, they are recomputed from
the readings, which is the point of keeping the readings; if the record was
made with an earlier version of the app the view says so, because a later
version could compute them differently. If the record was made for a different
sequence from the one selected at the top, it says that too, and loudly: the
text and the readings would be the record's while everything in the fourth
block would be the current sequence's.

**Tube labels.** Under the sheet, a page of identical labels for the tubes
this batch is aliquoted into: the lot, the protein, the concentration when
there is one, the buffer, the storage and the date. A label is not a record.
What it cannot carry, including how that concentration was arrived at, is on
the sheet the tube travels with, which is why a derived concentration is
marked with an asterisk on the label and explained in a footnote, and a
measured one is printed bare with its method on the sheet. The grid is
63.5 by 33.9 mm, three across and eight down by default, and all four of
those are yours to change; it matches no commercial sheet in particular and says so
rather than naming a product it might be half a millimetre out on, so each
label prints its own cut outline.

A record this app cannot read is refused rather than partly read. A file whose
format number is not the one this version knows, or whose readings are not
numbers, produces an error naming the problem, because a record half
understood reprints a sheet with fields missing and nothing on the page saying
so. It is not an audit trail: nothing stops the file being edited in a text
editor, and nothing in it can tell whether it was.

---

### 5.6 Across lots

One batch record describes a tube. A year of them describes a preparation, and
the question they answer together, whether the last three lots came out like
the first three, is not visible in any single sheet.

Drop the JSON records from §5.5 here, as many as you like, and they line up in
one table: lot, date, host, purification, concentration with its basis, volume,
total, and the difference between the measured mass and the sequence. Nothing
was kept on the server, so these are your own files coming back from wherever
you put them, and they are not stored here either.

Every derived column is **recomputed** from the readings in each record, with
the version of the app you are running now, rather than read back from what the
record said at the time. That is deliberate. A record does carry what its sheet
said, and reprinting that would hide the one thing worth seeing: a figure that
disagrees with an old printout. The **Written with** column says which version
wrote each record, and the table says so in a warning when any of them was
written by another version.

Four things it tells you rather than letting you find out later:

- **the lots do not all carry the same sequence**, so the rows describe more
  than one protein and the concentrations are not comparable even where the
  readings look similar;
- **the concentrations were not all obtained the same way**, some derived from
  an A280 with a predicted extinction coefficient and some read by a method
  that does not go through the sequence. Comparing those compares two methods
  as much as two lots;
- **a lot carries no usable reading**, either because the record has none or
  because it has an A280 and no sequence to divide it by;
- **two records call themselves the same lot**, in which case the file name is
  the only thing separating them.

A file that cannot be read costs its own row and no other: one unreadable
record among twelve should not cost you the other eleven, so it is listed with
the reason and left out of the table.

The chart under the table is drawn only when every lot was quantified the same
way, because a line through two methods looks like one measurement drifting.
It is a line between lots and not a trend: there is no fit, no control limit
and no verdict on whether a lot is acceptable. Those need a specification, and
a specification is a decision somebody makes, not something arithmetic can
supply. **This is not a LIMS**, there is no database behind it and nothing here
is an audit trail.

---

## 6. Buffers & media

What to weigh, or pipette, for a buffer or a medium, at the volume and the
concentration factor you need, with the form of each salt that is actually on
your shelf. Nothing here needs a sequence.

The screen has two views: **From a recipe**, one of the laboratory's own,
and **Compose one**, a buffer assembled from the compounds on the spot.

### 6.1 Using a recipe

Pick a recipe, give the final volume in mL and the concentration factor: 1
for the buffer as used, 20 for a 20X stock. The factor starts at the one the
recipe says your laboratory usually makes. A recipe always describes the 1X
buffer, so a stock and the buffer it gives are one recipe, not two lists of
the same numbers to keep in step.

For each component the table gives its form, its formula, the molar mass,
its concentration at 1X and at the chosen factor, and the amount: a mass to
weigh, or a volume to pipette when it is a % v/v or comes from a stock
solution. Under it, the steps, written from what the recipe declares: how to
handle the pH, the volume to make up to, sterilization, storage, and the
dilution to use a stock. The table downloads as CSV.

### 6.1b Composing a buffer

For a buffer that is not in the files: a one-off, a gradient step, a
variation on a recipe. Pick the compounds, give each a concentration and a
unit, pick the form you weigh, and say how much you are making. The table
and the steps are the ones §6.1 describes, and the arithmetic is the same
one, because a composed buffer is turned into a recipe of the same shape
before anything is computed.

Only compounds listed in `compounds.csv` are offered, since a molar mass is
only as good as the formula behind it; anything missing is added to that
file (§6.6). A compound with no formula (tryptone, Tween 20) offers only the
mass and percentage units.

The pH field is a pH **you** set, with the reagent you name beside it, and
it defaults to none. The app never computes a pH, here or anywhere else
(§6.4).

**Nothing composed here is saved.** The app writes nothing, so a buffer you
will make again belongs in the files with its source, where it is versioned
and where the other view reads it. The composer is for the buffer you make
once.

### 6.2 Hydrates: choosing the form you weigh

The reason this section exists. NaH2PO4 is sold anhydrous, as the
monohydrate and as the dihydrate; Na2HPO4 as the anhydrous salt and as the
di-, hepta- and dodecahydrate. The same buffer needs a different mass of each.

A component that exists in several forms gets a selector, showing each form
with its formula, which is what to compare with the label of the bottle.
Changing the form recomputes the mass so that the buffer gets the same number
of moles:

- a component given in a **molar unit** (mM) does not depend on the form; the
  mass is moles times the molar mass of the form you pick. The recipe may
  name the form usually weighed, which is then offered first;
- a component given as a **mass** (g/L) is tied to the form the recipe names,
  which the recipe file must state; another form is converted through the two
  molar masses. 1.78 g/L of Na2HPO4·2H2O, weighed as the anhydrous salt, is
  1.78 × 141.958 / 177.988 = 1.420 g/L.

Compounds without a defined formula (tryptone, yeast extract, PEG 8000,
Tween 20) cannot be converted, and offer only the form the recipe names.

### 6.3 Where the molar masses come from

**No molar mass is typed anywhere.** Each is derived from the formula with
the abridged standard atomic weights of the IUPAC Commission on Isotopic
Abundances and Atomic Weights (CIAAW), copied into `buffers.py` with the date
they were taken, 2026-11-12, from a page that heads the table *Abridged
Standard Atomic Weights 2024*. An earlier version of this section, and of the
comment in the code, called the table *Atomic Weights 2021* and cited the
IUPAC technical report of that edition (Prohaska et al., Pure Appl. Chem.
2022, doi:10.1515/pac-2019-0603); the values here are the later revision,
zirconium at 91.222 among them, so that report is background rather than
their source. A formula containing an element that
is not in that table is refused rather than given a weight from somewhere
else.

They are therefore **derived**, not measured, and only as right as the
formula on the line. The app cannot tell that the formula is the one on your
bottle, and a typo that yields valid symbols passes: `NaCI`, with a capital
i, reads as sodium, carbon and iodine.

### 6.4 pH

A recipe declares its pH in one of two ways, and the steps differ:

- **adjust**: the 1X buffer is set to that pH with what the recipe names.
  If you prepare a concentrated stock, the app adds that a stock generally
  does not read the pH it gives once diluted, and says to check on a 1X
  dilution rather than assume;
- **measured**: nothing is adjusted, and the pH is what the 1X reads without
  adjustment, according to the recipe's source. The app says **not** to
  adjust. The laboratory's PBS is the example: its 20X stock reads about 6.8,
  and 7.4 once diluted.

The app never computes a pH or a ratio of acid to base: Henderson-Hasselbalch
with a textbook pKa ignores ionic strength and temperature, and the pH meter
has the last word anyway.

### 6.5 What it does not know

**Solubility.** A high concentration factor can ask for more than dissolves,
and the app has no way to say so. Nor does it know that a concentrated stock
may precipitate in the cold: that belongs in the recipe's notes.

**Whose recipes these are.** They are one laboratory's, each with the source
it gives, not a reference collection. They live in `data/buffers/` in the
public repository, read-only from the app like the sequence library, and are
edited by hand and pushed: see §6.6.

### 6.6 Editing the recipes

Three CSV files in `data/buffers/`, described line by line in their own
header comments and in `data/buffers/README.md`:

| File | One row per | Holds |
|---|---|---|
| `compounds.csv` | form of a compound | name, form, formula, optional CAS number |
| `recipes.csv` | recipe | kind, 1X pH and whether it is adjusted, sterilization, storage, usual stock factor, source |
| `recipe_components.csv` | component | 1X concentration and unit, the form a mass refers to, optional stock solution |

Every recipe needs a source. Check the files with
`python3 tools/check_buffers.py` before pushing: it runs the loader the app
uses, so what it accepts is what the app shows. A faulty row is not silently
dropped: the app lists each problem with its file and line, and a recipe with
any faulty component is left out whole, since a buffer missing one salt is a
different buffer. Files saved by a spreadsheet in a French or Belgian locale
use `;` and decimal commas; the check recognises them and says so.

---

## 7. Phage & panning

The third section of the **Bench** group. Batch & QC is about a purified
protein; this one is about the step before it, the phage stocks that go into
each round of panning. Nothing here needs a sequence, so the screen asks for
none.

It used to be a view of Batch & QC, and moved out because it was the only
view there that never used the sequence selected at the top. Its arithmetic
did not change.

**No empirical model lives in this section either.** Every number is a
reading you supply, a constant that cites its source and can be edited, or
arithmetic on those two.

The screen has two views: the **titre** of a stock before a round, and the
**enrichment** that comes out of one.

### 7.1 Phage titre

An absorbance at 260 nm turns into particles per millilitre, and that is what
decides how much stock goes into the next round of panning.

You give the reading, how many times the stock was diluted to take it, and a
**glycerol correction**. The three multiply together into the absorbance the
undiluted stock would have, which is then converted twice.

The glycerol part is the one that is easy to get backwards, so the app asks for
the two volumes rather than for a factor. If you read the absorbance on the
phage and *then* add glycerol, the tube you pipette from afterwards is more
dilute than what you measured, so the correction is **below one**: 500 uL of
phage plus 55.5 uL of pure glycerol is 555.5 uL, 10% glycerol, and the factor
is 500/555.5 = 0.900. If instead you read the absorbance after mixing, the
glycerol is already in the reading and the factor is 1. A factor above one is
for the other question, what the concentration was before the glycerol went in,
which is not the titre of the tube you are about to aliquot.

**Two constants, and they do not agree.** This is the whole point of the view,
so it is worth being blunt about it.

The **empirical** route multiplies by a number measured directly: a titration
in which an A260 of 1 corresponded to 3 x 10^10 particles per millilitre. That
is a correspondence observed for a particular preparation on a particular
instrument, which is why the app lets you edit it rather than burying it.

The **optical** route is the standard filamentous-phage relation,

    virions/mL = (A269 - A320) x 6e16 / (bases in the genome)

which works the absorbance out from the single-stranded DNA the particle
carries. An earlier version of this manual called it "Day's relation". That
attribution has not been confirmed against any primary source, so it has been
dropped: the formula circulates widely in this exact form, in course protocols,
published methods and vendor calculators, always without a citation of its own.
The arithmetic is standard and reproducible; where the constant comes from is
not established here, and that is the reason the empirical route is shown
beside it rather than behind it. The genome length is an input because a phagemid carrying an insert is
not the length of the helper phage; M13mp18 is 7249 bases. Reading at 260 nm
rather than 269, and without subtracting the A320 scatter, costs some accuracy
but not an order of magnitude.

On the same reading these two differ by a factor of 276, which the screen
works out from the three constants rather than quoting: 6e16 divided by
7249 bases divided by 3e10 is 275.9, and this paragraph said 275 while the
screen said 276. A gap that
size is not rounding, and the app says so rather than choosing for you. It
means one of the two is not describing your stock: most often the empirical
factor was established on a different preparation, or the reading carries a
large scattering contribution that a calculation from the genome has no way to
know about. **Use the one you can defend, and record which one in the
notebook.** A plaque or colony titration settles it outright and is the only
one of the three that counts particles that actually infect.

Below that, **how much to take**: pick which titre to work from, give the
number of particles you want for a solid-phase round, and the app gives two
volumes side by side, the solid-phase one and the liquid-phase one, which is
twice it. Showing only the first and leaving you to double it is how a liquid
round gets set up with half the phage it should have had. The factor of two is
a protocol convention and not something the app derives, so if yours differs,
change the target. A round of panning is usually run with 10^11 to 10^13
particles. If a volume comes out below two microlitres it cannot be pipetted
accurately, and the app offers a dilution instead, exactly as the conjugation
planner does and for the same reason.

### 7.2 Enrichment

What came back out of a round. After each round the eluted phage are
titrated on two plates: the panning on the antigen (**+**) and the negative
control without it (**-**). One row per round, four numbers each: the
colonies counted on each plate, and the dilution it was counted at. The
output of a plate is the count times its dilution factor, and the enrichment
is the + output over the - output. Give the volume plated, the same on both
plates, and the outputs are also shown as cfu/mL; the enrichment is a ratio
and does not change.

**Say which dilution you are writing.** A plate is labelled with its
exponent and the arithmetic needs the factor, so the choice above the table
asks which the column holds: **n of 10^-n**, where 3 means a 10^-3 dilution,
or **the factor**, where 1000 means the same thing. The exponent is the
default, because it is what is written on the plate. The factor is there for
a serial dilution that is not a power of ten, a 1:2 or a 1:5.

The reason this is asked rather than stated in a help text is that getting
it wrong does not fail. Thirty colonies at 10^-3 against thirty at 10^-2 is
an enrichment of 10; typing the exponents 3 and 2 into a column that reads
factors gives 1.5, which is a perfectly plausible number and the wrong
answer. In factor mode a dilution between 1 and 10 now raises a warning
pointing at the other convention, without refusing it, since a 1:2 dilution
is a real thing.

The two plates are usually counted at different dilutions, which is the
reason this is not simply one count divided by another: at the end of a
successful campaign the + plate may need a 10^-5 dilution while the - plate
is counted neat, and dividing the raw counts would then understate the
enrichment by five orders of magnitude.

**An empty row is not a zero.** A plate with no colony is a result and is
entered as 0; a plate that was not counted is left empty, and the round is
left out, with a line saying how many were. The two are different things and
the table does not mix them.

**A - plate with no colony gives no enrichment**, and the app says so rather
than dividing by zero or quietly showing a very large number. It is not an
infinite enrichment: it is a plate that was not diluted little enough to
measure anything, and the answer is to count a less diluted one.

**The counting error** beside each ratio is the Poisson floor of the two
counts alone, sqrt(1/N+ + 1/N-), which for 120 and 3 colonies is about 60%.
Pipetting and the dilution series add to that, and nothing here knows by how
much, so it is a floor and not an error bar. Below about 30 colonies on a
plate, the count itself is the dominant uncertainty.

When more than one round has an enrichment, a line under the table compares
the last with the first. That is a comparison of two ratios and nothing
more. **A rising enrichment is not a selection having worked**: a clone that
binds the plastic, or simply grows faster than the rest of the library,
enriches exactly the same way. Sequencing the output is what distinguishes
them, which is what the Sanger sequencing section is for.

The table downloads as CSV.

---

### 7.3 Campaign report

What the batch sheet is to a purified tube, this is to a selection: one page
for a campaign, and the sheet that goes to whoever asked for it.

The same three blocks, kept apart for the same reason. **Written down** is
the free text: the campaign, the antigen, the library, the format, the
elution. **Counted** is what was counted: the input titre of each round when
you have it, and the colonies on the + and - plates. **Derived from the
counts** is where the enrichments live, each with the Poisson floor of its
two counts, and the comparison between the last round and the first.

Each round takes the same four numbers as §7.2, so the dilutions are asked
for separately and the ratio is of outputs rather than of raw counts.

**Every round reaches the sheet, counted or not.** A third block lists them
all with their counts, their enrichment where there is one, and the note the
round earned: that it was not counted, or that the minus plate had no colony
and a less diluted one is worth counting. Both the screen and the PDF carry
it. Until November 2026 they carried neither: the rounds were kept in the
data structure and rendered nowhere, so a round nobody counted vanished from
a report that claimed a round that happened is part of the record.

**An uncounted plate is not a plate with no colony, and neither one
disappears.** A round whose plus plate was counted at zero has an enrichment
of zero, which is a result: it says nothing came back on the antigen. It is
listed with that zero. What it cannot do is anchor the round-against-round
comparison, because a ratio cannot divide by it, so that comparison runs
between the first and last rounds that enriched, names which two it used, and
a note says which rounds are out of it and why. With no two rounds enriching
there is no comparison at all, and a note says that instead. Before this a
zero was indistinguishable from a missing count, and the comparison silently
started one round later.

**The comparison carries the sentence this report exists for.** A rising
enrichment is a rising ratio. A clone that binds the plastic of the well, or
that simply grows faster than the rest of the library, enriches exactly the
same way, and only sequencing the output tells them apart. The PDF says so in
the derived block and again at the bottom, where it states what it is not: it
carries no binding data, no sequences and no decision about which clones to
take forward.

---

## 7b. Plates & dilutions

The fourth section of the **Bench** group, and the one that needs nothing
from the others: a dilution is a volume and a factor, a plate map is a grid.
Two views, and neither asks for a sequence.

**Nothing here models an assay.** A layout says what goes where, not what the
readings will mean. A series says what to pipette, not what the curve will
look like. The only constant in the section is the 2 uL below which this app
treats a volume as not worth pipetting, which it shares with the conjugation
planner in Batch & QC.

### 7b.1 Dilution series

The calculation that is easy to get wrong without noticing, which is why it
is worth writing down once.

**Two protocols, and the app does not choose between them.** They are not two
estimates of one number.

- **By transfer**, each position made from the one before it. One pipette
  setting does the whole series, however deep it goes, and the pipetting
  error of every step travels into every step after it.
- **Independently**, each position made from the stock. No error travels, at
  the cost of more stock and of volumes that stop being pipettable as the
  dilution deepens.

**The carry-over is the point of the first one.** Pipetting a volume V_t into
the next position, which holds V_d of diluent, dilutes by (V_t + V_d) / V_t.
A position that must still hold its final volume *after* passing V_t on has
therefore to be made up with the final volume **plus** the transfer, and the
transfer that satisfies that is

    V_t = V_final / (fold - 1)

from which the diluent per position comes out as the final volume itself: the
same volume of diluent at every position after the first, and the same
transfer between each pair. Position 1 is the undiluted stock and takes
neither, which is why it is the one position whose stock volume is the final
volume plus the transfer. Forget the carry-over and nothing complains; the
last positions simply come out short, or the last dilution is not the one you
meant.

At 2-fold the transfer equals the final volume, which is the case worth
keeping in your head: 100 uL of diluent in every position, 100 uL moved along
each time. At 10-fold, 100 uL of diluent takes an 11.1 uL transfer.

The last position keeps the transfer it never passes on. The screen says so
rather than folding it into the figures: discard it, or accept that one
position holds a little more than the others.

**When a volume is not pipettable** the screen says which volume would fix
it rather than only refusing. A transfer follows from the final volume and
the fold, so the final volume is the knob: at 10-fold steps, a 2 uL minimum
needs at least 18 uL per position. In the independent protocol the same
warning arrives per position, with the suggestion to make an intermediate
dilution first.

Nothing is converted between units. The unit you type is carried into the
table and the arithmetic is the same whatever it says.

### 7b.2 Plate layout

Which well holds what, for a plate you are about to set up. Give the samples,
the dilution points, the replicates and the controls, pick 96 or 384, and the
map comes out as a grid and as one row per well.

**The placement is predictable rather than packed.** Wells fill in order, and
each replicate of each sample starts at the top of a fresh column, so the
printed map matches the way the series is pipetted: the series runs down the
column, the replicates sit side by side, and the next sample starts in the
next column. Dilution-major order would interleave the replicates with the
dilutions and put neither on an axis of the plate. No attempt is made to pack
the plate, because a layout whose positions move when an unrelated sample is
added is one nobody can check against the bench.

Controls go after the samples, with the same number of replicates.

**Leave the outer wells empty** is an option, not a recommendation. Many
protocols leave the outer ring out, or fill it with buffer, because it
evaporates differently from the middle of the plate. The app neither
quantifies that effect nor takes a view on whether it matters for your assay:
it places wells where it is told it may, and the usable count drops from 96
to 60 when the ring is excluded.

A series longer than a column is refused rather than wrapped across two,
because a wrapped series reads on the printed map as two different samples.
Turn off one group per column if you would rather pack the plate.

**What does not fit is counted, not dropped quietly.** Ask for more wells
than the format holds and the screen says how many did not fit and over how
many plates the run would have to be split. That plate count follows whatever
the placement actually spends, and says which: with one group per column a
group occupies a whole column however few wells it fills, so thirty groups on
a plate offering twelve columns is three plates. Dividing wells by wells said
two, and somebody setting up two plates on that number runs out of columns
halfway.

The map carries no volumes. What a well takes depends on the plate and the
protocol rather than on the count of its wells, so no working volume is
tabulated anywhere in this section.

**Labelling the wells with a series.** When the dilution series in §7b.1 has
exactly as many positions as the layout has dilution points, the screen
offers to write each concentration into its wells instead of D1 to Dn. It is
offered rather than done, and only when the counts match: a map whose labels
have slipped by one is worse than one that only numbers them. This is the one
place in the app where a computed figure is carried without being retyped,
and it is allowed because what is carried is a label on a map, not a number
going onto a record.

Three downloads. The **PDF** is the sheet that goes to the bench beside the
plate, laid out the way the plate is held, with the rows lettered down the
left and the columns numbered across the top. It carries no volumes, for the
reason above. The two CSVs are for a machine: the grid, and one row per well.

---

## 7c. Gel quantification

A section of the **Bench** group. It needs no sequence: its input is a gel
image.

Lanes, bands and their relative areas on an SDS-PAGE gel image, with each
band's molecular weight read off the marker. It is the notebook this was
developed in, `gel_quant.ipynb`, around which the screen puts the parameters,
the control figures and the downloads, with two departures from it, both
described below: the marker match is checked, and the noise reference is
measured on the empty lanes. The lanes, the calibration and every band's
position and area are the notebook's. The code is `gel.py` and can be
imported from a notebook like the other modules.

**The image.** Best is the raw 16-bit TIFF from the imager (in Image Lab,
*Export for Analysis*). An 8-bit PNG or JPEG is accepted, with a warning: it
has 256 grey levels where the TIFF has 65536, and its darkest bands are far
more likely to saturate. Colour images are averaged to grey. The file is read
in your session and not kept.

**What you give.** The number of wells, marker included and empty wells
included, because the lane grid is fitted with exactly that number. The marker
lane, counted from 1 on the left. The empty lanes, if any. The marker, from a
list of two, or typed by hand:

| Marker | Bands (kDa), top to bottom |
|---|---|
| Pierce Unstained Protein MW Marker (Thermo 26610) | 116, 66.2, 45, 35, 25, 18.4, 14.4 |
| PageRuler Plus Prestained Protein Ladder (Thermo 26619) | 250, 130, 100, 70, 55, 35, 25, 15, 10 |

Both lists were checked against the manufacturer's product page, which the
provenance register cites. The prestained values are **apparent** molecular
weights: the manufacturer states that the dye shifts mobility, that the values
were calibrated in the Tris-glycine Laemmli system, and that mobility may
differ in other buffer and gel systems. The values are editable, and that is
how you deal with a marker band that ran off the gel or sits outside the
analysed zone: remove it from the list, since the marker search looks for
exactly as many bands as there are values. A colour image of a prestained
marker is averaged to grey like any other; the colours play no part.

The parameters sit in a form and nothing is recomputed until **Analyse** is
pressed. The first analysis of an image takes several seconds (about 12 s for
a 1392 x 1000 px TIFF here), most of it the background; changing a detection
threshold afterwards reuses it, changing anything that moves the lanes does
not.

**How it works**, in the notebook's order:

1. Polarity, dark bands on a light background or the reverse, read from the
   skew of the residuals after a median filter, or set by hand.
2. Lanes. A filter keeps horizontal structures (bands) and drops vertical ones
   (the gel edges), its column profile is searched for peaks, and a grid of
   evenly spaced lanes is fitted to those peaks. A lane with no clear band is
   placed by interpolation between its neighbours and drawn dashed.
3. Background, by a rolling ball (scikit-image's) whose radius is 0.8 times the
   lane spacing, never under 15 px.
4. The marker: the most prominent peaks of the marker lane, as many as there
   are values, or the positions you type in, then log10(MW) against Rf fitted
   by a polynomial of order 2 (order 1 with fewer than four bands). The
   analysed zone runs from 0.8 band gaps above the first marker band to 0.7
   below the last. The match is then checked, see *The marker check* below.
5. Bands. Each lane is integrated over a strip 56 per cent of the lane spacing
   wide; a peak is a band when its prominence exceeds 20 times the robust noise
   of that lane's profile; its area is integrated above a straight baseline
   drawn between the minima on either side.

**Check the two control figures before reading any number.** The first shows
the lane grid: every rectangle should sit on a lane. If one does not, the
detected centres are listed under the figure; paste them into *Lane centres*
in the advanced settings, correct the wrong one, and analyse again. The second
shows the zone actually analysed, with the peaks taken as marker bands marked
in orange and labelled in kDa; a band outside the zone is not looked for. A
wrong grid gives wrong numbers with no other sign.

**The marker check.** The most prominent peaks are taken as the marker bands,
and nothing in the notebook noticed when one of them was not. The match is now
called **doubtful**, with the reason, when either of two things holds:

- a chosen peak is less than 0.2 times as prominent as the median of the
  chosen peaks, which is what a noise peak standing in for a marker band
  outside the zone looks like. On the validation gel the weakest real marker
  band sits at 0.50 of that median and the strongest peak left out at 0.04. A
  real marker band that is very faint is flagged the same way, and the
  message says it may be that;
- the calibration misses a marker value by more than 10 per cent.

Nothing is changed automatically: the remedy is yours, removing from the list
the marker values that are not in the zone, moving the detection zone, or
typing the positions. The matched positions are listed under the zone figure;
paste them into *Marker band positions* in the advanced settings and correct
the wrong one, the same way as the lane centres.

The second test is weak, and the screen says so. A polynomial of order 2 in
log MW fits almost any descending series of peaks, so a wrong match often
stays under 10 per cent: a noise peak in place of a band outside the zone did,
at 6.1 per cent, in the tests. An automatic re-match on the best fit was tried
and dropped for the same reason, since on a synthetic gel it picked the wrong
bands at 4.5 per cent. **A spot as strong as a band, standing in for a faint
marker band, can pass both tests**: the orange marks are the check that
catches it.

**What comes out.**

| Column | What it is |
|---|---|
| band | the number written beside the band on the summary figure |
| lane | counted from 1 on the left |
| y_px | the band's peak, in pixels from the top of the image |
| Rf | position within the analysed zone, 0 at its top and 1 at its bottom |
| MW_kDa | **derived** from the marker calibration, not measured |
| area | relative, in **arbitrary units**: comparable between bands of the same image |
| saturated_px | pixels at the extreme value inside the band's window |
| pct_lane | the band's share of the area of every band detected in its lane |
| note | empty lane, MW extrapolated, faint, saturated |

A band is noted **outside the marker range** when it sits more than a quarter
of a band gap beyond the first or last marker band; its molecular weight is
then an extrapolation of the fit. It is noted **faint** when its area is under
twice the noise reference.

The **noise reference** is measured on the empty lanes themselves: every bump
of their profiles inside the analysed zone is integrated exactly as a band
would be, and the largest area is the reference. It does not depend on the
detection threshold. The notebook took instead the largest area among the
bands *detected* in the empty lanes, which does: with a high threshold, or on
a clean gel, nothing was detected, the reference was zero and no band could be
faint. The screen shows both. The new one is never below the old, so more
bands are called faint: on the validation gel, nine instead of six on the TIFF
(3916 against 3340) and three instead of none on the PNG (501 against 0). With
no empty lane declared there is no reference and nothing is called faint. It is noted **saturated** when any pixel in its window is at
the extreme value, and its area is then underestimated; the screen also says
so above the table. The summary figure draws clear bands in cyan, faint ones in
orange and saturated ones in red, each with its number. It leaves out the empty
lanes and bands under the noise reference; the table lists every detection.

The calibration table, the bands table and the 300 dpi summary figure are each
downloadable. The calibration table's error column is the check on the marker
match: the most prominent peaks are taken as the marker bands, so a zone that
misses a marker band but holds enough other peaks is matched to the wrong ones
rather than refused, and the errors are where that shows.

**What it does not do**, each a known limit of the method rather than a bug:

- **Areas are relative.** There is no standard curve, so an area is not a mass
  and a ratio of areas is not a ratio of amounts unless the stain responds
  linearly over that range, which this screen does not check.
- **Smiling is not corrected.** The calibration comes from the marker lane
  alone, so on a gel that ran unevenly a lane far from the marker gets a
  shifted molecular weight.
- **The marker check can be fooled**, as described above. The orange marks
  are the check that counts.
- **No quantity.** Absolute quantification would need a standard series on
  the gel, which this screen does not use.
- **One gel.** The tuning values (the detection zone, the margins, the
  threshold, the rolling-ball and strip fractions, the marker prominence
  ratio) were checked on a single gel, imaged as a 16-bit TIFF and as an 8-bit
  PNG, and are registered as *observed here* in the provenance register.
  Another imager, stain or gel format is untested.

### 7c.1 Leaving the screen and coming back

The uploaded image and every setting stay as they were when you leave this
screen and come back to it, so the analysis is there again without uploading
anything. The uploader itself shows empty, because Streamlit redraws it that
way; a note above the settings names the image still loaded, with a **Forget
this image** button. Uploading another image replaces it. The image is kept
where the rest of your session is, in the server's memory, until the browser
tab's session ends (§13), the same way as the Sanger chromatograms (§8.1d).

---

## 7d. Curves & spectra

The last section of the **Bench** group: what comes off an instrument once
the tube has been measured. It needs no sequence. Four views, **UV
absorbance**, **CD spectrum**, **Thermal melt (CD)** and **Custom fit**, each
taking one file or several: several
files are drawn on one figure and read into one table, each spectrum in its
own colour in both, its name in the table coloured as its line. Past ten
spectra the colours come round again with a dashed line, then a dotted one,
and the table gains a *line* column naming it. The code is `curves.py` and
can be imported from a notebook like the other modules.

What it does not do yet, said once here rather than as empty views on the
screen: a growth curve and BLI kinetics are planned on the same reading
machinery and are not in this release.

**Example files.** Each view has a **Load the example files** button, for
somebody with no export to hand. The files are **simulated**, and the view
says so while they are loaded: invented curves of the usual shape (a
protein peak at 280 nm, one clean spectrum and one with nucleic acid, a
beta-rich and a helical CD spectrum, two melts near 62 and 70 C, a
Michaelis-Menten series in duplicate), written in
the exact layout of real exports, a Specord table with semicolons and
decimal commas, a plain comma table, a Jasco Spectra Manager CSV, so that
they go through the same reader as an upload, detection included. They can
be downloaded as a zip to see what an export the app reads looks like. None
of them is a measurement of anything.

### 7d.1 How a file is read

Laboratory software writes the same number as `0.25` in one export and
`0,25` in another, depending on a setting or on the language of the computer
it runs on, and separates the fields with a comma, a semicolon or a tab. A
reader that guessed wrong without saying so would read 0.25 as 25, or a whole
line as one field. So every file is read in three decisions, each detected
unless you make it:

| Decision | Detected how | Choices |
|---|---|---|
| Field separator | tab, then semicolon, then comma: the first present on at least half the lines. The comma loses ties because in a semicolon file with decimal commas every line holds both | comma, semicolon, tab |
| Decimal mark | a comma when numbers written with one outnumber those with a point; never a comma when the comma separates the fields | point, comma |
| Encoding | UTF-8, then Windows-1252 | UTF-8, Windows-1252, Mac Roman, Latin-1 |

**How the files are read** holds the three choices, applied to every file of
the view. Left on *Detect*, each file is read the way its own content
suggests, so exports of two instruments can be loaded together. **How each
file was read** gives, for every file, what was decided and whether it was
detected, and shows the first twelve lines of any one of them exactly as
they were read. Mac Roman is offered and never detected: no program can tell
it from Windows-1252 by the bytes, since the same byte is a degree sign in
one and an inverted exclamation mark in the other. A separator and a decimal
mark set to the same character are refused. A file that cannot be read is
named in an error and the others are read anyway.

Two layouts are recognised from the file's content, never from its name:

| Layout | Recognised by | Seen on |
|---|---|---|
| Jasco Spectra Manager CSV | a line `XYDATA`, with `ORIGIN`, `XUNITS` or `YUNITS` above it | J-1500 exports of a CD spectrum and of a thermal ramp at one wavelength |
| A plain table | anything else: the longest block of rows with at least two numbers, its column names taken from the line above when that line holds text | a Specord 200 spectrum |

Each was written against **one real export** of its kind, December 2026, and
the test suite reads those files when they are given to it (they are not in
the repository). The extended information at the end of a Jasco file is read
and never used in a computation: on the export this was written against, its
concentration field said "0.2 mol/L" for a protein solution.

### 7d.2 UV absorbance

For each spectrum: A260, A280, the reading at a scatter wavelength and the
A280/A260 ratio. All are **measured**: readings off your spectrum, with
nothing computed but a quotient. By default the first column of a file is
the wavelength and the second the absorbance; a file with more columns gets
a choice under **Columns of each file**, where several absorbance columns
are several spectra, named after the file and the column. With a single
spectrum the five values are also shown as cards above the figure.

A wavelength that is in the spectrum is read. One that falls between two
measured points is interpolated linearly, and one outside the spectrum is
missing; the *from* columns of the table say which for every value, and a
warning names the spectra concerned, because an interpolated reading is not
a reading.

**Two ratios, and the app does not choose.** The raw ratio divides the two
readings as they are. The scatter-corrected ratio takes the reading at the
scatter wavelength off both terms first, (A280 - As) / (A260 - As). That is
right when the baseline is lifted by turbidity, and wrong when the protein
still absorbs at the scatter wavelength.

| Setting | Default | What it is |
|---|---|---|
| Scatter wavelength | 310 nm | the laboratory's choice. Protocols also use 320, 330 or 340 nm, further from the tail of tryptophan absorption |
| A280/A260 convention | 1.8 | the laboratory's convention, with no published source found. The raw ratio is labelled "at or above" or "below" it |

The convention is a label and not a test of purity. The ratio a pure protein
reaches depends on its tryptophan and tyrosine content, so a protein poor in
both can sit under 1.8 while clean; a ratio under it is called "worth a look,
not a verdict". Both defaults are on the provenance register as conventions.

**No concentration is computed here.** A concentration from an A280 needs an
extinction coefficient, and **Batch & QC > Quantify** (§5.1) does that,
saying where the coefficient comes from and that a concentration from a
predicted coefficient is derived. A button on the screen opens it.

Downloads: the table of readings, the figure, and every point of every
spectrum in one long table (spectrum, file, wavelength, absorbance), since
two files need not share their wavelengths.

### 7d.3 CD spectrum

For each far-UV CD spectrum, its maxima and minima, each set beside the
nearest band of the same sign among those of reference secondary structures.
The extrema are **measured**: positions read off your spectrum. The bands
are **published**:

| Structure | Sign | Band (nm) |
|---|---|---|
| alpha-helix | negative | 222 |
| alpha-helix | negative | 208 |
| alpha-helix | positive | 193 |
| beta-sheet | negative | 218 |
| beta-sheet | positive | 195 |
| disordered | negative | 195 |

From Greenfield NJ (2006) Nat Protoc 1(6):2876-2890,
doi:10.1038/nprot.2006.202, checked against the article: alpha-helical
proteins have negative bands at 222 and 208 nm and a positive band at
193 nm, well-defined antiparallel beta-sheets a negative band at 218 nm and a
positive one at 195 nm, and disordered proteins very low ellipticity above
210 nm and a negative band near 195 nm.

**Columns.** By default the first column is the wavelength, the second the
CD signal, and a column whose name holds "HT" the detector voltage, which is
how a Jasco export is laid out. **Columns of each file** changes any of
them, and the voltage can be set to *(none)*.

**How an extremum is found.** The spectrum is sorted by wavelength. An
extremum is a local maximum or minimum whose prominence, how far it stands
above (or below) the deepest point that separates it from a higher (or
lower) one, is at least a fraction of the spectrum's range: 3 per cent by
default, adjustable on the screen. Lower lists shallower bumps, and
eventually read noise. The default was set on a single spectrum, a VHH on a
J-1500 from 260 to 180 nm with four accumulations, where 5 per cent missed
the minimum at 217 nm: the deep band at 186 nm widens the range, and the
217 nm minimum stands only 1.26 mdeg above its shoulder. The first and last
points of a scan are never extrema, because an edge is where the scan
stopped, not where the signal turned.

On the figure, the extrema are dots, and a faint dotted line marks each
reference band that at least one extremum was set beside, labelled with its
structure and sign. A band no extremum was set beside is not drawn.

**How it is set beside a band.** A maximum above zero is compared with the
positive bands, a minimum below zero with the negative ones, and the nearest
is given with its distance in nm. **No tolerance decides a match**: the
distance is shown, and how close is close enough is yours to judge. A
maximum below zero is a shoulder between two minima, and a minimum above
zero a dip between two maxima: neither is a band of the sign it would be
compared with, so both are listed with no band. On the spectrum this was
written against, the extrema were a minimum at 230 nm (nearest band 222,
8 nm away), a shoulder at 225 nm (no band), a minimum at 217 nm (beta-sheet,
1 nm away), a maximum at 201 nm (beta-sheet, 6 nm away) and a minimum at
186 nm, where the detector voltage had passed 600 V.

**The detector voltage.** Towards the short wavelengths the HT voltage
climbs and the CD signal stops being reliable. When the files carry it, it
is drawn under the spectra, and **Leave out points where HT exceeds** drops
the points above a limit you set, before the extrema are looked for. No
limit is set for you: the right one depends on the instrument and the
sample.

**What this is not.** It is not a deconvolution: estimating the fractions of
helix and sheet needs reference sets, which BeStSel or DichroWeb provide.
On a VHH, read it with care: its spectrum is dominated by beta-sheet, and
the aromatic side chains and the disulfide add bands of their own that a
globular reference protein does not show, so an extremum may sit between two
reference bands, or near none (the 230 nm minimum above is one). The signal
is in the unit the file gives, millidegrees for a Jasco export, not in mean
residue ellipticity: comparing two spectra in millidegrees compares their
concentrations and path lengths as much as their structures.

Downloads: the table of extrema, the figure, and every point of every
spectrum, with its voltage when there is one.

### 7d.4 Thermal melt followed by CD

The CD signal at one wavelength as the temperature rises, one ramp or
several. For each: the signal with a fitted two-state curve, the same data
normalised to the fraction unfolded, a Tm from the fit with its interval,
and a second Tm with no model at all. The signal is **measured**; the Tm,
the enthalpy and the fraction unfolded of each point are **derived**.

**Columns and temperature.** As in the CD view, the first column is the
temperature, the second the signal, and a column whose name holds "HT" the
detector voltage; **Columns of each file** changes them. The temperature is
taken in degrees Celsius unless its column name says `[K]`, and a radio
button changes it; everything is shown in degrees Celsius.

**The model.** Two states, native and unfolded, in equilibrium at every
temperature, each with a signal that drifts linearly with temperature:

    signal = N(T) (1 - f) + U(T) f,   N(T) = aN + bN T,   U(T) = aU + bU T
    f = K / (1 + K),   K = exp(-dH/R (1/T - 1/Tm)),   T in kelvin

which is the same as K = exp(-dH (1 - T/Tm) / RT). Six parameters are
fitted by least squares: the four baseline terms, Tm and the van 't Hoff
enthalpy dH. R is the molar gas constant, computed as the product of the
Avogadro and Boltzmann constants, both exact since the 2019 redefinition of
the SI (NIST, CODATA 2022), rather than typed as a rounded 8.314. Reference:
Greenfield NJ (2006) Using circular dichroism collected as a function of
temperature to determine the thermodynamics of protein unfolding and binding
interactions. Nat Protoc 1(6):2527-2535, doi:10.1038/nprot.2006.204.

A form of this equation in circulation writes the exponent as
dH (1 - T/Tm) / R, without the division by T. It finds the same Tm, because
T changes little across a transition, but what it calls dH is then close to
dH/Tm, an entropy in J/mol/K, smaller than the enthalpy by a factor equal
to the Tm in kelvin, about 335 here; and with a positive dH its native and unfolded baselines come out
swapped. On a synthetic melt with Tm 62 C and dH 400 kJ/mol, that form
returned Tm 61.99 C and "dH" 1196, where dH/Tm is 1194 J/mol/K. The test
suite pins the form used here.

**The normalised curve.** Each point's fraction unfolded is
(signal - N(T)) / (U(T) - N(T)) with the fitted baselines, drawn under the
signal with the model's f(T) over it, so that several melts read on one
scale from 0 to 1. It is derived, and only as good as the baselines: a
baseline that is not reached inside the range is an extrapolation, and so
is every fraction computed from it.

**The derivative Tm.** The temperature where the signal changes fastest:
the data resampled to their median temperature step and differentiated
through a Savitzky-Golay filter of 9 points by default (4.5 C on a 0.5 C
ramp), order 2, adjustable. No model, no baseline, and no interval. It is a
second estimate beside the fit, not a check of it, and **when the two
differ, both are shown and the app does not choose**. On the ramp this was
written against, a VHH at 203 nm heated at 0.5 C/min from 25 to 96 C, the
fit gave 67.27 C (67.14 to 67.40) and the derivative 67.36 C.

**Settings.**

| Setting | Default | What it does |
|---|---|---|
| Fit between | the whole range | leaves out what is not the transition, aggregation after unfolding say. On the ramp above, fitting from 30 to 90 C moved the Tm from 67.27 to 67.43 C: the choice of range is a choice of baselines |
| Reversibility was checked | off | shows the van 't Hoff enthalpy with its interval. Off, no enthalpy is shown and every Tm is called apparent |
| Leave out points where HT exceeds | no limit | drops the points above a detector voltage you set |
| Derivative window | 9 points | the width of the Savitzky-Golay window |

**Reversibility.** The enthalpy has thermodynamic meaning only for a
reversible two-state transition. Tick the box only if a cooling ramp, or a
spectrum after cooling, gave the native signal back. Many VHHs aggregate or
refold only partly after heating; their Tm is then apparent and depends on
the heating rate, which is why the table quotes the temperature programme
each Jasco file states. The enthalpy is van 't Hoff, from the steepness of
the curve, not a calorimetric enthalpy.

**The table and its notes.** Per ramp: the wavelength and the programme the
file states, the points used, the fitted Tm and its 95 per cent interval,
the derivative Tm, the enthalpy when reversibility was checked, and the
temperatures at which the fitted curve is 10 per cent and 90 per cent
unfolded. A note says when one of those lies outside the range fitted (that
baseline is extrapolated), when the Tm itself does, and when a fit did not
converge. The downloads give the table and every point used, with its fitted
value, residual and fraction unfolded: the residuals are where an
intermediate or aggregation shows, as a pattern the model cannot follow.

### 7d.5 Custom fit

Any x, y data, fitted by least squares to one or several models of a fixed
list. Upload a table with x in one column and y in one or several; by
default the first column is x and every other one a y, and **Columns of
each file** changes that. Each y column is its own dataset with its own fit,
unless **The y columns of a file are replicates** is ticked, which stacks
them against the same x and fits them once.

**Why a list and not an equation box.** An equation typed by a visitor and
run on a public server is a way in for arbitrary code, and a free choice of
model invites trying until one fits. The list holds the models most used at
the bench:

| Model | Equation | Parameters (unit, in terms of x and y) | Reference |
|---|---|---|---|
| Straight line | `y = a x + b` | a (y/x), b (y) | standard form |
| Second-order polynomial | `y = a x^2 + b x + c` | a (y/x^2), b (y/x), c (y) | standard form |
| One-phase exponential decay | `y = A exp(-k x) + C` | A (y), k (1/x), C (y) | standard form |
| One-phase exponential rise to a plateau | `y = Y0 + A (1 - exp(-k x))` | A (y), k (1/x), Y0 (y) | standard form |
| Exponential growth | `y = A exp(k x)` | A (y), k (1/x) | standard form |
| Two-phase exponential decay | `y = A1 exp(-k1 x) + A2 exp(-k2 x) + C` | A1 (y), k1 (1/x), A2 (y), k2 (1/x), C (y) | standard form |
| Michaelis-Menten (one-site saturation) | `y = Ymax x / (K + x)` | Ymax (y), K (x) | Michaelis and Menten 1913 |
| Hill equation | `y = Ymax x^n / (K^n + x^n)` | Ymax (y), K (x), n | Hill 1910 |
| Four-parameter logistic (EC50 / IC50) | `y = bottom + (top - bottom) / (1 + (EC50 / x)^h)` | bottom (y), top (y), EC50 (x), h | standard form |
| Boltzmann sigmoid | `y = bottom + (top - bottom) / (1 + exp((x0 - x) / s))` | bottom (y), top (y), x0 (x), s (x) | standard form |
| Logistic growth | `y = K / (1 + exp(-r (x - x0)))` | K (y), r (1/x), x0 (x) | standard form |
| Gaussian peak | `y = A exp(-(x - mu)^2 / (2 sigma^2)) + C` | A (y), mu (x), sigma (x), C (y) | standard form |
| Power law | `y = a x^b` | a (y/x^b), b | standard form |

Michaelis L, Menten ML (1913) Die Kinetik der Invertinwirkung. Biochem Z
49:333-369, English translation by Johnson KA, Goody RS (2011) Biochemistry
50:8264-8269, doi:10.1021/bi201284u; the same hyperbola is the one-site
binding isotherm, with Ymax as Bmax and K as Kd. Hill AV (1910) J Physiol
40:iv-vii. The models marked "standard form" have no single paper behind
them in this app's reading, and the app says so rather than cite one.

The *unit* of each parameter is written in terms of the units of x and y,
which the app does not know: K is in the unit of x, a rate k in one over
it. The Hill equation, the four-parameter logistic and the power law are
defined for x > 0 only; points at or below zero are left out of them, and
the table says how many.

**How a fit is made and reported.** Least squares (`scipy.optimize.curve_fit`)
from a starting point each model computes from the data, within bounds that
keep a rate, a width or a Hill coefficient positive. Each parameter comes
with its estimate and a 95 per cent confidence interval (*low*, *high*),
the estimate plus or minus the t quantile times the standard error from the
covariance matrix. The interval assumes the model is nearly linear in its
parameters near the optimum, which is false when the data barely constrain
a parameter: the bottom plateau of a logistic the data only approach comes
out with a wide interval, and is shown as it is. An interval that cannot be
computed is "not determined", never zero. Notes say when a parameter that is
a position on the x axis (K, EC50, x0, mu) lies outside the data, and when
a parameter ends on a search bound. A fit that cannot be done says why:
too few points for the parameters, too few distinct x values, or no
convergence.

Every 95 per cent interval misses the true value one time in twenty by
construction. The test suite fits every model to data built from known
parameters; across some forty parameters, one interval missed its true value
by a hair, which is the expected rate rather than a defect.

**Several models.** Each chosen model is fitted to each dataset, drawn with
its own line style over the points in the dataset's colour, with the
residuals underneath. The R2 and the AICc are beside the parameters. A lower
AICc means a closer fit for the number of parameters on the same points,
not a truer mechanism, and a difference of a few units is no difference;
**when several models are fitted, all are shown and the app does not
choose**. A pattern in the residuals says the model does not follow the
data, whatever the R2.

**Fit between** limits the fit to a range of x, the same for every dataset.

The example opens on the Michaelis-Menten series with its two replicates
pooled and the Michaelis-Menten and Hill models chosen, which is the
comparison it is there to show: on data built from a hyperbola, the Hill
coefficient comes out near 1 and the AICc does not favour the extra
parameter.

### 7d.6 Leaving the screen and coming back

The files of each view, uploaded or loaded as examples, are kept for the
session, in the server's memory and nowhere else, as the gel screen keeps its image: leaving the screen and
coming back finds them, and the analysis, as they were. **Forget these
files** clears a view's files. The settings are kept the same way.

---

## 8. Sanger sequencing

### 8.1 What it does

You upload the chromatograms from a screening run. For each read the app:

1. quality-trims with **Mott's algorithm**, the one phred and Staden use;
2. translates the read and its reverse complement in three frames each;
3. locates the **PelB leader** to fix the start and the reading frame;
4. locates the **FR4 signature** to fix the end of the VHH;
5. extracts the VHH protein and DNA, and reports what went wrong where it did.

Because all six frames are searched, forward and reverse reads are handled
without
being told which is which.

### 8.1b An example run, when you have no files

*Load an example run* fills the screen with six reads, so the section can be
tried, shown to somebody or checked against a notebook without a screening run
in hand. They are a clean clone read from both ends, a second clone, a clone
with one nucleotide deleted inside the VHH, a read that stops before the end of
the VHH, and an empty well: one of each status the results table reports.

**They are simulated, and the app says so above the table.** The VHH sequences
are real, taken from the bundled library, and they sit in the real pMES3 map in
place of its stuffer, so the cassette, the frames and the His6 tag are genuine.
The chromatogram traces and the quality values are invented: a curve that
rises, holds and falls like a Sanger read, with no measurement behind it. What
the example demonstrates is the app's reading of a clone, not the behaviour of
a sequencing instrument, and no number taken off this example describes any
real run.

The files are built when you press the button rather than stored in the
repository, so they cannot drift away from the library or the plasmid map they
are made from. They can be downloaded as a `.zip`, which is the way to open
them in a chromatogram viewer or to put them through your own pipeline. Each
file names itself a simulation in its own sample name and comment fields, so
the warning travels with the file when it leaves the app.

### 8.1c Naming the reads

A chromatogram arrives named after the provider's order and well, which is a
reference and not a name anybody wants on a figure. **Name the reads**, just
above the results, lists the uploaded files by that reference with an empty
*Your name* cell beside each. Whatever is typed there is the name the read goes
by everywhere afterwards: the results table, the warnings, the quality traces,
the three FASTA downloads, and the sequences sent to the analysis section,
where every table and figure carries it. An empty cell keeps the reference.

Three ways to fill the table:

| Way | How |
|---|---|
| Type | one cell at a time |
| Paste | copy a column of names from a spreadsheet and paste it into *Your name*, in the order of the rows |
| Load a table | a `.csv`, `.tsv` or `.txt` file of two columns, the reference then the name |

A loaded table may have a header row or not, and its separator may be a comma,
a semicolon, as a spreadsheet saved in a French or Belgian locale writes, or a
tab. The reference may be written with or without `.ab1`. Matching is exact,
case included, because provider references often differ by case alone.
Columns past the second are ignored. References in the table that match no
uploaded read are listed under it and not applied; names already typed for
reads the table does not mention are kept. An Excel workbook is not read
directly: save it as CSV, or paste its column. **The names (CSV)** downloads
the names in use in the same two-column form, so a run named once can be named
again next time by loading that file.

The reference is never lost. It is shown in a *Reference* column of the results
table as soon as one read is renamed, beside the read in the warnings, and
always in the `file` column of the full CSV, so a renamed read can be traced
back to the chromatogram it came from.

Two rules apply to the names, and a warning under the table says when either
changed one:

- **Whitespace becomes an underscore.** The analysis section reads a FASTA name
  up to its first space, so "Nb 12" would arrive there as "Nb", and two clones
  named "Nb 12" and "Nb 13" would arrive as one sequence, the second silently
  replacing the first.
- **Every read gets a name of its own.** The duplicate column, the selection
  sent to the analysis and the analysis itself all refer to reads by name. A
  repeat is suffixed `_2`, `_3`, and so on. Giving the forward and the reverse
  read of one clone the same name is the usual way to arrive here, and it keeps
  both reads. A name typed explicitly is served before a reference kept by
  default: renaming read A to the reference of read B suffixes B, which nobody
  named, rather than A.

The table stays open while you type, and a count under it says how many reads
have a name of their own. **Reset to the reference names** clears every name. Names survive adding a file
to the upload; they are held for the session only, like everything else the app
is given, and are not stored on the server.

From a notebook:

```python
import sanger as sg
stems = ["24AB_A01", "24AB_A01_rev", "24AB_B01"]
names = sg.assign_names(stems, ["Nb1", "Nb1", "Nb 2"])
# name: Nb1, Nb1_2, Nb_2, with a note on each one that changed
df, reads = sg.process_reads(files, names=names["name"].tolist())
```

### 8.1d Leaving the screen and coming back

The uploaded chromatograms, the vector and the three reading settings stay as
they were when you leave this screen and come back to it, whether you went to
the Guides, the analysis or anywhere else. The uploader itself shows empty
again, because Streamlit redraws it that way. A note above the settings says
how many chromatograms are still loaded, with a **Forget these files** button.

Uploading files again replaces the ones kept, it does not add to them.
Removing every file from the uploader while you are on the screen forgets
them too. The reads' names (§8.1c) were already kept the same way and still
are.

The files are kept where the rest of your session is, in the server's memory,
until the browser tab's session ends (§13).

### 8.2 Settings

| Setting | Default | Effect |
|---|---|---|
| Vector | pMES3 | which tags are expected after the VHH, read from that vector's own map: pMES3, pMES4 and pHEN6 are PelB–VHH–His6–stop, pMECS is PelB–VHH–HA–spacer(GS)–His6–stop, pHEN25 is PelB–VHH–His6–linker(SPSTPPTPSPSTPP)–Cys(C-term)–stop |
| Trim cutoff | 0.05 | Mott error-probability cutoff, roughly Q13. Lower is stricter |
| Min trimmed length | 150 nt | below this the read is flagged, and the raw sequence is analysed instead of the trimmed one |
| Min mean Phred | 20 | QC threshold on the trimmed window |

The list is the plasmid maps in `data/plasmids/`, and each layout is read out of
its own map rather than written down beside it, so to add a vector you add its
map and nothing else. There is no list of tag layouts to keep in step with the
files.

There was one, and it had drifted. The pMECS entry carried the HA epitope on
record, the nine residues YPYDVPDYA, while the pMECS map annotates its HA tag
over 24 nucleotides, which encode the eight residues YPYDVPDY followed by GS.
The nine-residue form is in none of the six frames of that map, so every correct
pMECS clone was reported as missing its HA tag, here and in the cloning screen's
construct check. What is searched for is now whatever the annotated span
encodes, which for pMECS is those eight residues; they are a prefix of the nine,
so a cassette carrying the canonical epitope still matches, and the motif scan
looks for both forms so neither is missed in a file that carries no annotation.
The eight residues are not a defect in the map: the vectors' authors describe
the tag the same way, giving the C-terminal extension of a pMECS clone as
AAAYPYDVPDYGSHHHHHH (Vincke et al., US 2015/0093336 A1, SEQ ID NO 261 and 262).
Whether an anti-HA antibody detects the shorter form as well as the full epitope
is a question about the antibody, and the app does not answer it.

Two vectors had an entry and three did not, and the three were checked against
pMES3's tags. All five now carry their own.

**What a vector encodes and what its map annotates are not the same set, and
pHEN25 is where that shows.** Its map annotates `6xHis` and nothing after it,
while the nucleotides between those histidines and the first stop codon encode
fourteen more residues, the proline-rich linker SPSTPPTPSPSTPP, and then a
single cysteine. Reading tags from annotations alone cannot see any of it: this
screen announced PelB–VHH–His6–stop for pHEN25, and the cloning screen's
construct check looked for nothing past the histidines, so a clone that had lost
the linker and the cysteine was reported as correct. The stretch between the
last annotated tag and the stop is now translated from the vector's own sequence
and added to the layout, which leaves the other four unchanged because on those
four the stop follows the last tag directly. The screen says, under the layout,
that those residues come from the sequence and not from an annotation, because
everything else in the chain comes from the map and the two are not equally well
attested.

The cysteine is listed as its own element rather than as the last residue of the
linker. That split is this app's wording, not something the map states. It is
there because a free C-terminal cysteine is the handle for site-specific
conjugation and it disulphide-dimerises the protein when it is left unblocked,
so a clone that kept the linker and lost the cysteine is not interchangeable
with one that kept both, and a layout that folds the two together cannot say
which was lost. What is read from the vector is the whole fifteen-residue
stretch, and that is what the construct check searches for.

Those fifteen residues are 45 nucleotides past the His tag, far enough out that
a Sanger read of a correct clone often stops inside them. A read that ends
part-way through the stretch, with no stop codon reached, is reported as ending
inside it, in a `tags_partial` column and in the warnings, rather than as
missing it: the first calls for re-sequencing and the second for discarding the
clone. The two are distinguishable only when the read reached no stop, so that
is the only case in which the partial match is reported; a read that reaches a
stop immediately after the histidines is a clone that lost the stretch, and is
reported flatly as missing it. The threshold for calling a prefix a partial
match is four residues, which is a judgement and not a measurement, and it
changes the wording of a warning and nothing else: the element counts as missing
either way, and the read's **usable** verdict does not depend on it.

What this moves rather than removes is the trust: a map whose annotation is
wrong is read wrongly. The *source* column in the cloning screen's feature
inventory says whether a feature came from the file or was inferred here, which
is the thing to look at when a tag reads oddly.

### 8.3 Reading the results table

Four counters at the top: reads, VHHs extracted, unique sequences, failures.

The table carries the read's name and, once a read has been renamed, its
reference, then the status, QC pass, trimmed length, mean Q, the strand and
frame
where the cassette was found, the VHH length, the tags found and missing,
premature
stops, the copy number, and which read a duplicate duplicates.

Every warning is also reprinted in full underneath the table, grouped by read,
because
a long warning is unreadable in a table cell.

**A failed read is not necessarily a failed clone.**

| Status | Usually means |
|---|---|
| `ok` | cassette found, VHH extracted, no frameshift or internal stop |
| `low quality` | the VHH was extracted but the read failed the QC thresholds |
| `no FR4` | the read stopped before the end of the VHH: sequence further, or from the other end |
| `frameshift` | PelB and FR4 sit in **different reading frames**, so an indel lies between them. The VHH cannot be reconstructed reliably and is deliberately not reported |
| `no PelB` | the leader was not found in any frame: wrong vector, very poor read, or empty well |
| `unreadable` | the file could not be parsed as `.ab1` |

One warning deserves a note: *only the PelB core anchor matched, read starts
inside
the leader*. The short anchor `AAQPAMA` is used when the full leader is not
present.
That is normal for a read that begins part-way through the leader, and the VHH
start is
derived from the anchor that actually matched.

**Identical protein sequences are grouped.** The same colony picked twice shows up as
one sequence with a copy count, and the duplicates are marked.

### 8.4 Quality traces

An expander draws the Phred quality along each read, with the window kept after
trimming in blue and a dashed line at Phred 20. Up to twelve reads are drawn.

### 8.5 Sending clones to the analysis

Below the table, pick the clones worth keeping and press **Send selected to
analysis**.
The app switches to the analysis section with those sequences loaded.

**Duplicates are deselected by default**: one entry per unique protein sequence. Tick
them back on if you want to see them separately.

**The reads behind each protein go with them.** Each sequence is sent with
a header such as

```
>clone_A1_fwd same_protein_reads=clone_A1_fwd,clone_A1_rev
```

which lists, in run order and the read itself included, every read of the
run that gave that same protein, whether or not those reads were selected.
It sits after the name, separated by a space, so the name is untouched: the
analysis reads a name up to its first space. The number of names is the
count of identical reads, the `n_copies` of the results table; the names and
the count are one record, not two that could disagree. The analysis reads
them back from there: the count in the clonal families (§3.12) and the
triage table (§3.2b), the names in the clonal families' table of every read.
The **VHH proteins (FASTA)** download carries the same headers; the DNA one
does not, because two reads of one protein can differ in their DNA.

A read whose name holds a comma cannot sit in that list without being
misread, so a protein with such a read is sent with the bare count instead,
`identical_reads=2`: the analysis then knows how many reads, not which. That
bare count is also what headers written before the names were look like, and
it is still read, from a pasted FASTA as from a session file. The names are
under a tag of their own rather than after `identical_reads=` because a read
may be called `12`, which would then read as a count of twelve.

It counts **reads, not clones**. A clone sequenced from both ends is two
reads, which is exactly what the example run shows: its clean clone, read
forward and reverse, arrives in the analysis as one sequence carrying both
names and a count of 2. Read it as "how often this protein came back", and
read the names to know how many colonies that was.

The text in the analysis input is the only record of the reads. Edit a
header and they follow; delete it and they are gone. A FASTA from elsewhere,
with other words in its headers, gives nothing: only these exact tags are
read, and nothing is guessed.

### 8.6 Downloads

The full per-read table as CSV, and the extracted VHHs as protein or DNA FASTA.

---

## 9. Gene diagnosis

Its own section, reached from the home page or from the **DNA** tab of the
analysis section, which hands its back-translated sequences straight over.

**What you paste stays there.** Leaving the section and coming back does not clear
the box, the same as in the analysis section, Streamlit normally discards an
input's contents once its screen stops being drawn, and both inputs are
explicitly
kept alive against that.

**Several sequences at once.** Paste FASTA, a bare sequence, or several separated
by blank lines, up to 20, 6000 nt each. The overview table puts one row per
sequence: frame, internal stops, GC, rare codons and their clusters, GC-rich
stretches, homopolymers. `in_frame` and `internal_stops` are the deterministic
columns (wrong there means wrong) while the rest is triage. Pick one sequence
from the list for the detailed view and the codon suggestions.

The reverse of the DNA tab: paste a coding sequence that is already in a
plasmid
and ask what might be wrong with it. Written for the case you described, VHHs
that express poorly.

**Read the warning at the top of the tab first.** Codon usage is rarely the first
suspect. A VHH that expresses badly in *E. coli* is more often explained by
periplasmic toxicity, inefficient signal-peptide cleavage, failure to form the
intradomain disulfide, inclusion bodies, plasmid loss or induction conditions.
A
gene with flawless codon usage expresses badly for all of those reasons. This
tab
tells you whether the sequence is *part* of the problem; it cannot tell you
that
it is the problem.

**The deterministic checks come first**, because they are the ones that are
definitely wrong when they are wrong: frame, start and stop codons, internal
stops, and (if you supply the expected protein) whether the translation matches
it. That last one is worth doing every time: a mismatch makes everything else
on
the page beside the point.

**Rare codons.** The codons whose scarcity in *E. coli* is well established, the
ones the Rosetta and CodonPlus strains supplement with extra tRNA genes: AGA,
AGG,
CGA, CGG (Arg), ATA (Ile), CTA (Leu), CCC (Pro), GGA (Gly). What the tab
reports
and ranks are **clusters**, not the total: clustered and tandem rare codons are
the ones associated with ribosome stalling, while scattered ones are generally
tolerated. A gene can carry twenty rare codons and be perfectly fine.

**The CAI is real, and it was not always.** An earlier version of this section
refused to report a Codon Adaptation Index, because computing one needs a codon
usage table and inventing sixty-four values from memory would have produced a
precise-looking number that meant nothing. That refusal has been resolved
rather
than relaxed: the app now ships the measured table,
`data/ecoli_codon_usage.csv`,
from the Kazusa Codon Usage Database (taxid 316407), released under CC0 and
redistributed via the `python-codon-tables` package. Every usage figure and the
CAI come from it.

**It is the Sharp & Li formula over a different reference set, and that
matters.** Sharp & Li (1987) define the index against a set of *highly
expressed* genes, so their `w` measures adaptation to the codons of genes the
host translates hard. The Kazusa table shipped here is a whole-organism table.
The arithmetic is the published one, the reference set is not, and the two are
not interchangeable: a gene scoring 0.9 here uses the codons of the average
*E. coli* gene, not the codons of its most highly expressed ones. The
deviation is deliberate, because a reference set of highly expressed genes
would have to be chosen and shipped, and that choice is itself contested. It
is named here, in the caption on screen and in the `codons.cai()` docstring so
that a number taken out of this app is not quoted as a published CAI.

A CAI near 1 means the gene uses the host's preferred codons throughout.
Methionine, tryptophan and stop codons are excluded, having no synonym to
choose
between. It describes codon choice; it does not predict expression level.

The same table also rebuilt the codon preference order the **DNA** tab uses for
back-translation (§3.13). The previous ordering was written from memory and was
right for 18 of the 20 most-used codons, but wrong in the minor ranks of
isoleucine, leucine, arginine and serine.

**GC.** Overall, and as a sliding window. Stretches that stay outside 30–70% for
at least a window length are listed, merged into regions rather than counted as
windows, since windows overlap by one nucleotide and one awkward 60 nt stretch
would otherwise be reported as thirty separate problems. The GC of the first
fifteen codons is called out separately: a GC-rich start can fold the ribosome
binding region and slow initiation, and it is one of the few places where
silent
changes reliably help.

Homopolymer runs of seven or more are flagged too, they complicate both
synthesis
and Sanger reading.

**Suggested codon changes.** A GC-rich stretch is one of the few sequence problems
with a clean fix: swap codons for lower-GC synonyms. When the tab finds one, it
offers the swaps.

Every suggestion is checked against four constraints before it is offered.

The substitute is not one of the documented rare codons. On its own that is not
enough, so there is a second brake, expressed in the only terms that mean
anything: **the substitute must carry at least a given share of its amino acid
in
real *E. coli*.** Without it the algorithm takes the lowest-GC synonym whatever
its usage, leucine's CTG carries 50% of all *E. coli* leucines and TTA 13%, so
it
would happily make that swap. Neither codon is rare; the swap is still a real
drop. That is the trade you did not want.

The floor is 20% by default, chosen by measurement rather than by feel. On a
GC-rich test gene it clears every stretch at a cost of 0.044 of CAI, where a
10%
floor costs 0.080 by allowing exactly the CTG→TTA swap above. Raise it to 40%
and
the CAI stops falling altogether, but four GC-rich stretches survive, which the
*GC-rich stretches left* figure tells you.

The suggestions table shows `usage_from` and `usage_to` for every change:
measured
frequencies, not an ordering. The **CAI** above the table is the same cost
summed
over the whole gene, so the trade-off reads as two numbers rather than as a
judgement call.

The remaining two constraints are unchanged: the substitute It creates none of
the restriction sites you
choose to preserve (the same list the DNA tab uses, and you can shorten it if a
site no longer matters) and it opens no homopolymer run. The protein is then
translated
from the rewritten sequence and compared to the original; if they differ the
output is refused rather than shown.

*Minimal* and *Maximal* decide how far to go. Minimal applies the biggest GC
reductions first and **stops as soon as no GC-rich stretch survives**. Maximal
swaps every codon it can. On a deliberately GC-rich test gene, minimal cleared
all
four stretches with 26 codon changes where maximal used 56, both left the
protein
untouched and introduced no rare codon. Minimal is the default because you are
paying to synthesise this gene, and a construct that differs from the original
in
twenty places is easier to reason about than one that differs in sixty.

You get a **before-and-after GC profile**: red is the sequence as you pasted
it,
blue after the swaps, the grey band is the acceptable range, and the shaded red
area is what used to sit above it. Ticks along the bottom mark the codons that
changed, when they cluster in one place, that is the stretch that was the
problem. Underneath, the before-and-after GC of each stretch as numbers, the
full
list of swaps with the GC each one buys, and the rewritten sequence as FASTA.

**What this does not promise.** Lowering local GC removes one plausible obstacle to
expression. It does not make the gene express, every cause listed at the top of
this tab is still in play.

---

## 10. Sequence library

The sequences you come back to, one click away instead of being pasted again
every time. The screen has two tabs. **Public library** is a file kept in the
repository, the same for everyone, described in §10.1 to §10.3. **My library**
is a file of your own that you load, edit in the app and download again,
described in §10.4.

**Read-only from the app, on purpose.** Streamlit Community Cloud rebuilds the
container from the repository on every reboot, redeploy and wake-from-sleep, so
anything the app wrote to disk would be erased, usually on the day you had
forgotten it was fragile. Keeping the library in the repository instead makes
it
durable, versioned, and restorable from git history. The cost is that editing
happens on your own machine rather than in the browser, which is the trade this
app makes deliberately.

**And it is public.** The file lives in a public repository, so it is readable by
anyone whether or not they ever open the app. Nothing unpublished, nothing
under
an NDA, nothing from a collaborator who has not agreed, belongs in it.

### 10.1 What is in it

Twenty-two published sequences, every one taken from the source named in its
note (a PDB entry or KEGG) rather than written from memory. They are chosen
to span the range the app has to cope with:

| | |
|---|---|
| **caplacizumab** (7EOW) | the first nanobody-based medicine approved |
| **cAbLys3** (1MEL) | the structure that first showed a VHH paratope; extra CDR1–CDR3 disulfide, 26-residue CDR3 |
| **Nb80** (3P0G) | stabilises the active state of the β2 adrenergic receptor: the conformational-chaperone use |
| **anti-GFP Enhancer / Minimizer** (3K1K, 3G9A) | the pair that raises and lowers GFP fluorescence; the Minimizer carries an extra disulfide |
| **NbALFA** (6I2G) | the ALFA detection-tag nanobody |
| **Ty1** (6ZXN) | neutralises SARS-CoV-2 |
| **7D12** (4KRL), **2Rs15d** (5MY6) | anti-EGFR and anti-HER2, the latter an imaging tracer |
| **Nb.b201** (5VNV) | from a synthetic library rather than an immunised animal |
| **trastuzumab VH, VL, VH+CH1** (1N8Z) | a conventional VH, a light chain, and a two-domain chain |
| **hen lysozyme** (1MEL) | not an antibody at all: and the antigen cAbLys3 binds |
| **cAbBCII10** (3DWT) | anti-β-lactamase VHH, widely reused as a stable framework scaffold |
| **NbSyn2** (2X6M) | against the α-synuclein C-terminus; extra CDR1–CDR3 disulfide |
| **α-synuclein** (1XQ8) | the antigen NbSyn2 binds: 140 residues, disordered, pI 4.7 |
| **neutrophil elastase, human and mouse** (1HNE, KEGG) | the human entry is the mature chain, the mouse one the full precursor, the notes say so, and they are not comparable until the mouse one is trimmed |
| **serum albumin, human, bovine and mouse** (1AO6, P02769, P07724) | the half-life-extension partner, all three as mature chains so they are directly comparable: 583–585 residues, 66 kDa, 70–76% identical to each other. Human and bovine have 35 cysteines, an odd count, so the app flags the free thiol, which is Cys34 |

Together they make a test set as much as a reference: hallmark scores from 0 to
4,
CDR3 lengths from 8 to 26 residues, three with an extra disulfide, humanness
from
66% to 90%, and one entry for each branch of the classification in §3.1c.

Two are worth looking at closely. **Ty1** is a real published alpaca nanobody
that
scores **1/4** on the hallmark tetrad and carries a VH-like `WVRQ` in FR2, so
the
app calls it ambiguous, it proves on a real case what the hallmark caption
claims,
that the score is indicative and not a classification. **NbALFA** scores 2/4
and is
a widely used reagent. A VHH is not required to be 4/4.

Where a deposited construct carried a tag or expression residues, the entry is
trimmed to the variable domain and the note says exactly what was removed.
Three
entries carry DNA, labelled in the note as **back-translated by this app, not
the
published gene**.

### 10.2 Using it

Filter by free text over names and notes, by tag, or by whether an entry
carries
a protein, DNA, or either. Tick the **Send** column for the entries you want,
the same column as in your own library (§10.4), and send them on: the
proteins go to the **analysis** section, the DNA to **gene diagnosis**.
Ticks are kept by entry name, so you can filter, tick, change the filter and
tick again. An entry hidden by the current filter stays ticked and is sent
too; the line under the table says how many are hidden. **Untick all** clears
every tick. The
buttons say how many of your selection carry each kind, and entries that do not
carry the requested one are left out rather than treated as an error, selecting
a protein-only entry and asking for DNA simply sends nothing for it.

Both kinds also download as FASTA if you want them outside the app.

### 10.3 Editing it

The library is `data/library.csv`. Edit it in a spreadsheet or a text editor,
commit, push, the app serves the new version on its next deploy.

| Column | |
|---|---|
| `name` | what it is called here; must be unique |
| `protein` | the amino-acid sequence, or empty |
| `dna` | the coding sequence, or empty |
| `tags` | comma-separated, used by the filter |
| `note` | free text |

A line that starts with `#` is a comment and is skipped. A `#` anywhere
else is part of the data, so a name such as `Nb_cluster#1` is kept whole.

At least one of `protein` or `dna` is required. An entry may carry both, and
when
it does the app checks on load that the DNA translates to the protein and flags
the row if it does not, the only place that check ever happens.

A malformed row is **shown with its problem rather than dropped**: a missing
name, a duplicate, a non-standard residue, a stray character in the DNA. A
library that silently loses an entry is worse than one that tells you which
line
to fix, and the message carries the line number.

### 10.4 My library: your own sequences

For the sequences that must not go into a public repository. Same format as
`data/library.csv` (§10.3), same checks, and the same buttons to send entries
to the analysis or to gene diagnosis.

**Load, edit, download.** Load a CSV file, or start an empty library, or build
one by copying entries from the public library (below). The entries appear in
an editable table: click a cell to change it, type in the last row to add an
entry, tick the box at the left of rows and use the bin icon to delete them.
Under the table, the same checks as the public library run on every change
and list any problem with its line number, a duplicate name or a stray
character in the DNA for example, as in the file you will download. To keep
your changes, click **Download**: you get the whole library back as a CSV,
under the name of the file you loaded, or `my_library.private.csv` if there was
none. Next time, load that file.

**Nothing is kept.** The library lives in your browser session only. The app
never writes it to disk, does not log it, and never puts it in the cache that
speeds up the other screens, which is shared between everyone using the same
server. That is also why it does not survive: closing or reloading the tab
loses it, and on the public site so does the app going to sleep after a period
without use. The screen says **Changes not downloaded yet** whenever the table
differs from what was loaded or last downloaded. The app counts a click on the
download button as a save; it cannot see whether your browser actually kept the
file, or where. Loading another file while there are such changes, or closing
the library, asks you first.

**Where it runs matters.** On the public site, the file passes through the
memory of a server that is not yours, Streamlit Community Cloud, as any
sequence pasted into the app does. For confidential or unpublished sequences,
run the app on your own machine (see the README), where nothing leaves your
computer. Sequences you send on from your library to another section are then
handled like any sequence typed there.

**Keep the file out of the repository folder.** If you work from a clone, a
`git add .` would put your library into a public repository. Store it
elsewhere. As a safety net, `.gitignore` excludes `*.private.csv` and a
`private/` folder, which is why the default download name ends in
`.private.csv`; a file named otherwise is not covered.

**Copying from the public library.** In the **Public library** tab, select
entries and click **Copy to my library** (**Start my library with these** when
none is open). The copies are yours to edit; the public library is not
changed. An entry whose name is already in your library is left as it is
rather than overwritten or added twice, and the screen lists which ones were
skipped.

**Sending entries on.** Tick the **Send** column of the editor for the
entries you want, then use the send buttons right under it. The tick belongs
to its row, so it stays on the right entry when you edit, add or delete other
rows. It is not part of your library: it is not written to the downloaded
file, and ticking does not count as an unsaved change.

**Moving between screens.** Your library and its unsaved changes stay while
you visit other sections in the same tab.

---

## 11. In-silico cloning

One screen, three steps.

### 11.1 Recipient vector

Five vectors ship with the app: **pMECS, pMES3, pMES4, pHEN6, pHEN25**. You can
also
upload your own in SnapGene `.dna`, GenBank or FASTA.

SnapGene and GenBank carry their own features, which are read as they are. A
bare
FASTA carries only sequence, so the app detects what it can from short protein
motifs
(PelB, His6, HA, Myc, FLAG, Strep, protease sites, and the VHH scaffold
itself). A histidine run is reported once, at the length it actually has, so ten
histidines read **His10** and not five overlapping His6. The HA tag is found
whole or truncated: the epitope is the nine residues YPYDVPDYA, and pMECS and
pMES4 both encode eight of them followed by the linker GS, so both forms count
as the tag and the feature's note says which one the vector carries. It
deliberately does **not** guess large elements such as gIII, AmpR or the
origin: doing
that properly needs a reference database, and a confident wrong annotation on a
cloning
tool is worse than none. The **source** column in the feature inventory always
says
whether a feature came from the file or was inferred here.

The **cloning window** is the span between the end of the signal peptide and
the first
tag. That is where the insert will land, and the app shows the coordinates it
found.

**The expected cassette is read from the vector, not chosen.** Under the picker
the app states the layout it found, for pMECS
*PelB → VHH → HA → spacer(GS) → His6 → stop*, and that is what the finished
construct is checked against when it is translated back. There used to be an
*Expected tags* selector here, offering the two vectors the app had layouts
written out for, which made it possible to check a pMES3 clone against pMECS and
be told its HA tag was missing. Each tag is read from the annotation that covers
it and translated in its own frame, so what the check looks for is what the
vector encodes: pMECS gives the eight residues YPYDVPDY, not the nine the HA
epitope is known by. A vector whose annotation yields no tag at all says so, and
the construct check then reports the translated cassette without looking for a
tag in it.

**What the map does not annotate is read from the sequence.** On pHEN25 the
annotation stops at the histidines while the vector goes on to encode
SPSTPPTPSPSTPP and a cysteine before the stop, so the layout stated here is
*PelB → VHH → His6 → linker(SPSTPPTPSPSTPP) → Cys(C-term) → stop* and the
construct check expects that cysteine in the assembled cassette like any other
element: a pair of enzymes that leaves it out is reported as losing it. Before
this was read, a construct ending at the histidines passed. A caption under the
layout says that the last residues of the chain carry no annotation and were
translated from the sequence between the last tag and the stop, so the two kinds
of evidence are not presented as one. Section 8.2 has the rest of it, including
what the cysteine is split out for and why the other four vectors are unaffected.

The cassette **ends at the first stop codon**, read in the tags' own frame and
not the leader's, because an empty vector's stuffer puts the two out of frame. A
tag beyond that stop is named under the picker as something the vector carries
which the soluble protein does not. pMES4 is the case to know: its order is
His6, amber stop, HA, gIII, so in a suppressor strain the HA rides on the phage
fusion and in a non-suppressor strain the protein stops at the His6 and carries
no HA. Expecting it would report a missing HA tag on every correct pMES4 clone.
It stays on the map and in the feature inventory, where it is real.

The map of the vector and the full feature inventory are **here**, under the
measurements, rather than at the foot of the screen. There is one map, showing
the file's features in blue, motifs detected here in orange and a VHH scaffold
in green, and it gains the usable enzyme sites in red once you have pasted a
donor and the plan has been worked out; the caption says which of the two you
are looking at. Switch between the whole plasmid and the cloning region with the
selector above it.

### 11.2 Donor DNA

Two kinds of donor:

**A plasmid that carries the VHH.** The app locates the domain, picks the primer pair
that brackets it, and amplifies it in silico. The amplicon becomes the insert.

**A VHH fragment amplified with primers.** It must already carry the restriction sites
those primers added. A bare coding sequence cannot be cloned by restriction,
and the
app says so rather than failing quietly.

Paste the DNA, or load a file and the sequence is filled in for you.

**Primer selection is automatic.** Each primer in the list is tried as written *and* as
its reverse complement, because a primer is often noted as the plus-strand
sequence of
its target rather than as the oligo that primes back towards the insert. The
shortest
bracketing product wins, and the app tells you which form of which primer it
used.

The bundled list is MP57, GIII, FP and RP, in `data/primers.csv`. You can
upload your
own CSV with `name,sequence` columns; nothing is stored.

That file carries a `source` column since 2026-12-04, and one of its four
entries needed it. **GIII is stored as the reverse complement of the oligo
Pardon et al. publish**, which reads `CCACAGACAGCCCTCATAG`. It binds either
way here, because every primer is tried as written and as its reverse
complement, so nothing in the app was wrong; what was wrong is that somebody
ordering from the file would have received the other strand, and the note said
only "see orientation note". MP57 is stored as published. FP and RP are
laboratory stock sequences that this repository does not trace to a primary
source, and the column says that rather than leaving it blank.

**No melting temperature is reported, and that is deliberate.** The table
gives each primer's GC instead. One was reported until December 2026,
computed by Biopython's `Tm_NN` called with the sequence and nothing else,
which means its defaults: the nearest-neighbour table of Allawi and
SantaLucia 1997 at 25 nM of each strand in 50 mM Na+ with no magnesium. Those
are not PCR conditions. The bundled MP57 read 52.1 °C there, against about
62.5 °C at 250 nM primer and 1.5 mM Mg2+, so the column sat roughly ten
degrees under anything you would set an annealing block to, was labelled only
"Tm (°C)", and went into the downloaded CSV that way.

There were two honest ways out: take the concentration and the salts as
inputs, or stop reporting a temperature this app cannot stand behind. The
second was chosen. What the column was really used for is comparing two
oligos with each other, and GC does that without a buffer to assume. For a
real annealing temperature, use a calculator you can give your own conditions
to, your polymerase supplier's for preference, since the nearest-neighbour
table and the salt correction differ between them.

### 11.3 The plan

The app cuts, joins and translates **every candidate enzyme pair for real**,
then
compares the VHH the construct encodes with the VHH in the donor. A pair is
only
recommended when both hold:

- the protein survives unchanged, and
- nothing annotated in the vector is deleted.

Among the pairs that pass, the one disturbing the vector least is recommended.
On the
bundled vectors that is usually **PstI + BstEII**, which is the classic
nanobody
strategy.

**The protein check has three outcomes.**

| Status | Meaning |
|---|---|
| **identical** | the construct encodes exactly the donor's VHH |
| **donor part preserved** | the construct carries extra N-terminal residues contributed by the recipient vector, upstream of the 5' restriction site. Everything the donor encodes is unchanged |
| **changed** | a real difference, listed position by position |

The middle case is normal for a bare amplified fragment: it starts at the 5'
restriction
site, a few codons into FR1, so the first residues necessarily come from the
recipient.
The app names the residues added rather than calling it a mismatch.

**Two things worth knowing, because they bite on real vectors.**

*The vectors do not all start the domain the same way.* pMECS begins the VHH with
**QVQLQ**, pHEN25 with **EVQLQ**. Moving a VHH from pMECS into pHEN25 through PstI
therefore changes residue 1 from Q to E, so that pair is rejected and NcoI +
BstEII is
proposed instead, its site sitting upstream of the difference.

*An enzyme pair that translates perfectly can still be wrong.* HindIII + BstEII gives a
readable cassette on pMES3 while removing 120 bp that include the PelB leader.
Pairs
that delete an annotated feature are rejected even when the protein check
passes, and
the table of all pairs says exactly what each rejected pair would have deleted.

**There is deliberately no "insert length must be a multiple of 3" test.** An empty
phage-display vector carries a stuffer, so its downstream tag is usually *out*
of frame
with the leader until a correctly sized VHH is cloned in. Comparing against the
empty
vector's frame would flag every correct construct. Translating the finished
construct
is the only check that means anything.

### 11.4 What you get

The recommended enzyme pair, the construct size, the VHH length, how much
vector is
removed. The donor and construct VHH side by side. The translated cassette
(signal peptide, VHH, tags) so you can read it yourself.

Downloads: the construct as **GenBank**, annotated with the insert and the
cassette
parts so SnapGene or Benchling opens it ready to read; as FASTA; and the
amplicon as
FASTA. Plus a short protocol paragraph.

### 11.5 Folded-away detail

- **All enzyme pairs considered** (every pair with its verdict and, when rejected, why. - **Restriction sites**) every enzyme that cuts the backbone, how often, where, and
  whether it also cuts the insert. An enzyme that cuts the insert is not
necessarily
  wrong: BstEII is used on purpose, its site sitting in FR4 at the 3' end of
the domain.
- **Primers on this vector**: where each binds and in which orientation. Primers with
  no site are listed as not applicable; that is usually a property of the
vector rather
  than a mistake, since pHEN6 has no gIII for a gIII primer to sit in.
The vector map and the feature inventory used to be here. They are in §11.1
now, where the vector is chosen: looking at the recipient is step 1, and this
part of the screen cannot be reached until a donor has been pasted.

---


### 11.6 Ligation

How much insert to add to a given amount of vector, **counted in molecules
rather than in nanograms**. A 500 bp insert and a 5000 bp vector at 3:1 are
three molecules of insert per molecule of vector, which is three tenths of
the vector's mass and not three times it. Doing the ratio in nanograms is the
commonest way to be out by the length ratio, and nothing downstream complains
when it happens, so the screen spells both out: the picomoles it used and the
mass ratio they come to.

The vector length is filled in from the vector loaded in step 1. For a cut
backbone, type the length of the fragment you gel-purified rather than that
of the whole plasmid; neither length is assumed, because a length decides the
molar mass and the molar mass decides the whole answer.

**The molar masses are derived, not looked up.** A nucleoside is a base plus
deoxyribose minus a water, a nucleotide is that plus HPO3, and a base pair in
a duplex is the two nucleotides minus one water per strand, worked with the
same CIAAW atomic weights the Buffers section weighs salts with. That gives
617.9. An A-T pair comes out at 617.4 and a G-C pair at 618.4, a spread of
0.16%, which is why the GC content is not asked for: it cannot move the
answer by as much as the pipetting does. The ends add one water per strand.

**Two conventions are in use, and the screen names both.** The derived figure
is what Qiagen publishes, 617.96 per base pair plus 36.04 for the two end
waters, with the same per-base values this derivation reproduces. NEB works
at 650 throughout its own calculators, a round number that carries
counterions and cannot be reproduced from the formulas. An earlier version of
this section said the 617.96 circulated without a primary source, which was
wrong: Qiagen states the whole formula.

What the choice changes is worth being precise about, because the obvious
guess is wrong. **The insert mass does not move.** It is the vector mass
times the ratio times the length ratio of the two molar masses, so the mass
per base pair appears above and below and cancels: 50 ng of a 3300 bp vector
with a 400 bp insert at 3:1 gives 18.184 ng under either convention, to four
decimal places. What you pipette does not depend on this at all. **The
picomoles move by about 5%**, 0.0245 against 0.0233 for that vector, because
there the mass per base pair does not cancel. The screen reports both figures
for the vector, so a number checked against a vendor calculator has somewhere
to land instead of looking like one of the two tools being broken.

A volume of insert below what can be pipetted accurately is flagged with the
remark that scaling the whole reaction up leaves the ratio unchanged.

**Nothing here says whether the ligation will work.** The ratio is a starting
point that protocols give and that people titrate; efficiency depends on the
ends, the enzyme, the insert and the incubation, none of which this knows.

---

## 12. Reference tables

The two tables you look up rather than work out: the genetic code, and the
twenty amino acids. Reached from **Reference** in the sidebar, under the
manual, because it is something you consult rather than something you run.

The first two tables on that screen are not typed in, and that is the only
reason they are there.
A reference table maintained separately can disagree with the app printed next
to it, and when it does the reader has no way of telling which of the two is
wrong. So the codon table is Biopython's, the usage figures are the measured
*E. coli* table that §9 scores CAI against, the rare-codon flags are the same
eight that §9 raises, and the residue masses, hydropathy and charges are the
same constants §3 builds its profiles from. They cannot contradict each other,
because they are the same numbers.

The third table is the exception and says so on the screen: it is a list of
what this app does **not** compute. See §12.3.

### 12.1 Genetic code

First the textbook block: rows are the first two bases, columns the third.
Read across a row and the amino acid usually does not change, which is the
wobble position and the reason a synonymous swap is available at all.

Then all 64 codons, filterable by amino acid or down to the rare ones:

- **share** is the codon's share of its own amino acid's codons, which is what
  matters when choosing a synonym.
- **w** is that share divided by the best synonym's, the relative
  adaptiveness; CAI is the geometric mean of these. A codon with w near 1 is
  the one the host prefers.
- **rare_in_ecoli** marks the eight codons §9 flags. Six of them carry the
  name of the tRNA that is limiting for them. CGA and CGG have an empty tRNA
  column: they are flagged because the supplementing strains carry extra
  copies of their tRNAs, not because one tRNA is the documented bottleneck.

Stop codons have no share, because they do not compete with a synonym for an
amino acid, so a share would be a number about nothing.

### 12.2 Amino acids

Twenty structures, drawn as they exist **at pH 7.4**: the zwitterion, with
aspartate and glutamate deprotonated and lysine and arginine protonated.
Histidine is drawn neutral, because its side-chain pKa is near 6 and at 7.4 the
neutral imidazole dominates; it is the one residue whose picture would be
different at a pH you might plausibly work at. A drawing of a charged species
without its pH is a drawing of nothing in particular, which is why the number
is on the screen rather than in a footnote.

The stereo descriptors are the CIP ones. Every amino acid here is L, which is
S at the alpha carbon for all of them except cysteine, where the sulfur
outranks the carboxyl and the same spatial arrangement is called R. Threonine
is 2S,3R and isoleucine 2S,3S.

Below the structures, the properties:

- **residue_da** is what the residue adds to a chain, and is the number every
  molecular weight in the app is built from. **free_da** is the free amino
  acid.
- **hydropathy** is Kyte and Doolittle, the scale behind the hydrophobicity
  profile in §3.
- **charge_profile** is the approximation the charge profile uses, where
  histidine counts as +0.1 rather than being treated as fully protonated or
  fully neutral.
- **side_chain_pka** is for the free amino acid. In a folded protein the local
  environment moves these, sometimes by several units, so they say what to
  expect and not what is the case.

The structures are SVG files committed to `data/aminoacids/`, not drawn when
the page loads. They are produced once by `tools/aminoacids/build.py`, which
checks each one's formal charge and its molecular weight against Biopython's
before writing it and refuses to finish quietly if either is wrong. Doing it
that way keeps RDKit, 66 MB installed, out of the app for the sake of twenty
pictures that never change. The carbon skeleton is drawn in `currentColor` so
it follows the light or dark theme instead of being black in both.

---

### 12.3 Elsewhere

The one table in this app whose contents are transcribed rather than derived,
and the only one where that is the right answer: a list of the questions about
a VHH worth asking that this app does not answer, with the published method
that does.

Every other number here comes with a caption saying what it is and is not.
This is the other half of that, collected in one place you can read **before**
trusting a column rather than after. Entries are grouped by status, because
the four are different promises:

| Status | What it means |
|---|---|
| **not implemented** | A published method this app could approximate and does not, because the approximation would not be comparable to the published values. The TAP patch scores are the clear case (§3.8b). |
| **approximated here** | This app computes something in the same spirit, with weights it states rather than fits. The aggregation profile against CamSol (§3.8). |
| **out of reach** | Needs model weights, a GPU or a database this app cannot host in a container that may have 690 MB. The deep-learning nativeness and melting-temperature predictors. |
| **data** | A curated collection rather than a predictor. Useful for putting your own measurement in context. |

What is listed, in short: **TNP** for the three patch scores, **AbNatiV** for
learned humanness and VHH-nativeness, the **Harvey polyreactivity** model,
**CamSol** for a validated solubility number, **NanoMelt** and **TEMPRO** for
predicted melting temperature, **NbThermo** for measured ones, and
**SAbDab-nano** and **PLAbDab-nano** for structures and published sequences.

Each citation was checked against the publication or its record, and each
entry carries a DOI. The DOI is the identifier, not the URL: a web server
moves, a DOI does not. Where a tool's own server address is given as well, it
is where the authors put it and may be stale.

The list lives in `elsewhere.py`, which is importable like everything else,
and adding an entry there adds a row to the screen.

## 12b. The provenance register

Below the divider in the sidebar, beside this manual, there is a page listing
every constant the app computes with: what it is, what its value currently is,
what it is worth, and where it came from.

It exists because that information used to be real but invisible. Each constant
sat beside a comment in the source saying what it had been checked against, and
a user deciding whether to trust a number had to find the right caption on the
right screen or read the code. The register puts all of it on one page.

**"Every constant" is now checked rather than claimed.** It was not true when
this section first said it: the register listed the constants somebody had
thought to add, and a dozen numbers that change what you read were not among
them, including the lower ipTM band, the per-residue charges behind the charge
profile, the liability base scores and the rarity thresholds in the repertoire
comparison. The register now carries a second list beside it, of the constants
that hold no scientific claim: guard rails that stop a container being killed,
cache settings, figure sizes, widget defaults and unit conversions that are
exact by definition. Each is named with the reason. The test suite walks the
modules the app requires, finds every public constant holding a number, and
fails if one is in neither list, so a new threshold cannot reach the app
without somebody saying which of the two it is. The page shows both counts.

What that check cannot do is force an honest classification. Somebody can
always call a threshold a guard rail, and nothing but reading the code catches
it. What it makes impossible is adding a number silently, which is what
happened to the dozen above.

**It reads past module level, which it did not at first.** The scan looked at
module-level assignments only, so a number written as a default argument was
invisible to it, and a set of CDR length limits sitting inside a function
contradicted the data file it claimed to be measured from without this page
noticing. It now reports upper-case names assigned inside a function and
numeric default arguments as well, which is where a threshold most often
hides: `def mott_trim(quals, cutoff=0.05)` is a scientific constant with a
name and a line number.

That widening found forty-six named numbers nobody had classified. Thirty hold
no scientific claim and are declared. The other sixteen decide a result, and
registering them meant changing their shape: a register entry names a value by
its import path, so a default argument cannot be registered at all. Each was
promoted to a module constant with its signature reading it, which is what
lets the page show the value the code runs on, and which puts the reasoning
above the function instead of nowhere. Ten are working conventions of this
laboratory, three are conventions of the field it teaches, one is fixed by a
published model, and one, the Sanger trimming cutoff, is Biopython's own
default and not this laboratory's at all.

A third list exists for the case the other two cannot hold: a number that
decides a result where nobody can say where the value came from. It is empty
today. The mechanism stays, because "we do not know" is sometimes the true
answer and a page about provenance should be able to say it rather than
inventing a source to look complete. When it holds anything, the screen shows
the count as an open gap.

What the scan still cannot see is a bare literal in the middle of an
expression, which has no name to report and would drown the result in array
indices. The honest claim is that every *named* number is accounted for, not
every number, and the page says so.

That gap is not theoretical, and the December 2026 audit walked into it. The
six thresholds of the developability flags, the ones that put "Instability
index ≥ 40" or "3 methionines, oxidation liability" on the properties table,
were written inside the `if` that fires on each of them, so six numbers a user
reads as warnings were absent from the page that says what the app's numbers
rest on. They are named constants now, registered like the rest: one carries a
publication, ExPASy's own cut for the instability index, and five are this
laboratory's triage cuts, which is what the register says about them. The two
percentiles that decide whether a CDR length is called unusual went the same
way. The primer Tm, the one user-facing number of the cloning screen that had
no provenance at all, went the other way and was removed. The
rule the audit suggests, and which the suite cannot enforce: a number a user
will read is a named constant, whatever it costs in line length.

**The values on that page are read from the modules that own them while the
page is drawn.** No constant is typed into the register, and the test suite
parses the file and fails if a number appears in it. So the page cannot show a
value the app is not using, and a constant that gets renamed in a refactor
breaks the page loudly instead of leaving it to show a stale number.

Each constant carries one of six standings, which is the useful part:

| Standing | What it means |
|---|---|
| **published** | from a publication, checked against it. Changing it means the reading of the paper was wrong |
| **vendor** | a manufacturer's own figure for a product. Lot-specific in principle, so your vial's certificate of analysis outranks it |
| **standard** | a value every table agrees on, with no single paper behind it in this app's reading |
| **convention** | a choice, not a finding. Defensible and widely used, and nothing fixes it at this value rather than a nearby one |
| **observed here** | set from a measurement made while building this app, on a small number of cases named in the source. Not a validated parameter |
| **unverified** | in wide circulation and traceable to no primary source this project could find. Used because the arithmetic is standard, and shown beside an alternative route wherever the app can offer one |

Several of the entries say plainly that an attribution could not be confirmed.
Those are the useful ones: the filamentous-phage optical constant, the
side-chain pKa table and the lysine helix propensity all carry what was and
was not checked, and the app shows a second route beside the phage titre for
exactly that reason.

**What the page cannot do**, because it would be easy to assume otherwise: it
cannot check that the sentence still describes the value. The value comes from
the code; the source text is prose written by a person. If a threshold moves
and the sentence under it does not, the page will show the new number with the
old justification. The code beside each constant is the authority, and the
repository is public.

---

## 13. How your data is handled

Sequences, chromatograms and plasmids are **never written to a persistent file,
logged,
or sent to a third party**. They are processed in the server's memory.

What you give a screen is also kept in your browser session while you move
between screens, so that coming back to a screen finds it as you left it: the
analysis input, the Sanger chromatograms and their names, the gel image, and
the settings and numbers typed on every screen (§2). It is in the server's
memory, it belongs to your session only, and it ends with the session, which
closing or reloading the tab does. The Sanger screen also has a **Forget these
files** button (§8.1d), and the gel screen a **Forget this image** button
(§7c.1).

Results are held in a short-lived cache (10 minutes, 8 entries for analyses,
with per-item caps elsewhere) which exists only to keep the controls
responsive. It is
cleared when it expires and when the app restarts. Nothing is written to
persistent storage. Several steps do write to a temporary directory that is
destroyed in the same block that creates it: the alignment, which hands a
FASTA to FAMSA, and the builders of the PDF report, the batch sheet, the
label sheet, the plate map and the campaign report, each of which writes the
file it then hands to your browser. An earlier version of this section named
the alignment as the only exception, which was too narrow. None of them
outlives the request.

**But the app runs on Streamlit Community Cloud, i.e. on third-party infrastructure.**
Traffic is encrypted and nothing is stored, but the data does pass through a
server
that is not yours. For genuinely confidential or unpublished material, run the
app on
your own machine (see the next section) and nothing ever leaves your computer.

Uploads are capped at 20 MB per file, 50 sequences per analysis. The upload
cap comes from `.streamlit/config.toml`, which has to be in the repository for
it to apply: a deployment that does not carry that file runs with Streamlit's
own default of 200 MB instead, and this sentence is then wrong wherever it is
read.

20 MB is set so that the structure section's own limit, 200 000 atoms, is the
one that decides: that is about 16 MB of PDB or 14 MB of mmCIF, so below 20 MB
a structure would have been refused by a byte count rather than by the thing
that makes it expensive. It is not generous on purpose. A parsed structure
costs roughly 0.6 to 1.2 kB an atom, so a file at the atom limit adds 120 to
240 MB to a server that has between 690 MB and 2.7 GB in total. A VHH is about
a thousand atoms and an antibody complex a few tens of thousands, so nothing
this app is for comes near either limit.

**The app counts nothing about how it is used either.** There is no account,
no analytics script and no record of which screens were opened. The one usage
figure that exists is Streamlit Community Cloud's count of visitors, which the
platform keeps for the app's owner, not the app. A visit says nothing about
whether anything was computed, so the home page asks instead: the **Using it
in your work? Say so** panel, and the **using it? tell us** link in the
footer, open a GitHub issue pre-filled with the version and three questions,
which sections you use, for what kind of project, and what is missing. The
issue is public, like any other, so leave sequences and anything confidential
out of it; none is needed. Without a GitHub account, or to say it privately,
the same panel opens an e-mail to the author with the same questions. The
same request appears as one line under the analysis downloads (§3.15) and
under the batch sheet (§5.5), the two places where the app has just given you
something to keep; there the links also say which screen they came from.
Either is optional, and either decides what gets improved next.

**The files you keep stay readable.** Since the app stores nothing, three
files are the only memory of your work: a batch record (§5.5), a session file
(§3.16) and your own library (§10.4). Each carries its format, and a file
written by any 1.x release is read by every later 1.x release; a release that
stopped reading one would be numbered 2.0, and its changelog would say so.
What is not promised is that the numbers recomputed from a file stay the same:
the app recomputes rather than restores, so a corrected calculation gives the
corrected value, and the record and the session file say which version wrote
them so that a difference can be traced. A file from a newer release than the
one you are running may be refused, with the reason.

---

## 14. Running it on your own machine

If you have never installed Python or used a terminal, follow the step-by-step
guide instead of this section, which the **💻 Install on your computer**
button of the home page also opens:
<https://github.com/TyrosinDuck/vhh-analyzer/blob/main/INSTALL.md>. It covers
Windows and macOS from a computer with nothing on it, in about 20 minutes,
and what to do when a step fails. What follows is the short version, for
people who already have Python 3.14 and know their way around a terminal.

```bash
git clone https://github.com/TyrosinDuck/vhh-analyzer
cd vhh-analyzer
pip install -r requirements.txt
streamlit run app.py
```

It opens on `http://localhost:8501`.

`requirements.txt` pins every package to the version the deployed app runs,
and was resolved for Python 3.14, the interpreter of the deployed app. Some of
those pins do not install on an older Python. On another version, install
`requirements.in` instead, which holds the same dependencies as ranges, and
you get the newest versions that fit. The footer's **Running on** line says
which versions you ended up with.

On a Mac, install the lock through the ranges instead:
`pip install -r requirements.in -c requirements.txt`. The lock is resolved on
Linux and pins watchdog, which Streamlit only uses off macOS and which has no
macOS wheel for Python 3.14 (measured on 2026-12-10), so
`pip install -r requirements.txt` builds it from source and needs Apple's
command line tools. With the lock as constraints, every package lands on its
locked version and a Mac never asks for watchdog. On an Intel Mac, Biopython
1.88 has no wheel either; INSTALL.md gives the two ways round it.

ANARCI is optional. Without it the app silently uses the regex annotator and
says so in
the sidebar; the hallmark and germline features degrade accordingly. To get it:

```bash
conda install -c conda-forge -c bioconda hmmer anarci
```

A `Dockerfile` is included if you would rather run it in a container, or deploy
it
somewhere other than Community Cloud.

---

## 15. Limits and caveats, in one place

- Every physico-chemical value is theoretical. Confirm pI and ε280 experimentally.
- Secondary structure is a propensity estimate, not a prediction.
- CDR boundaries depend on the method; IMGT and the regex anchors give different CDR1
  and CDR2 lengths, so always say which you used. The regex annotator assumes a
  canonical VHH scaffold, so where both methods run, a disagreement between ANARCI
  and the anchors usually means a non-canonical framework: worth looking at rather
  than ignoring.
- The reference comparison is the one view with no fallback. It matches positions by
  IMGT number, which only ANARCI produces, so it needs ANARCI *and* the HMMER binary
  ANARCI calls; without them it says so instead of comparing.
- The hallmark score is indicative. IMGT 49 is shared with VH3.
- Germline identity is not an immunogenicity prediction.
- Liability motifs and developability flags are triage heuristics with hand-set
  thresholds.
- The codon optimiser ignores mRNA secondary structure, codon-pair bias and tRNA
  availability.
- The cloning assembly is a top-strand design check. It assumes the ends ligate; it
  does not predict efficiency, and it does not simulate the transformation.
- A Sanger read flagged as a frameshift has its VHH withheld on purpose, because a
  reconstructed sequence across an indel would be wrong.
- The structure section measures one static conformer of one model you supply. It
  does not predict structure, dock, estimate affinity or model flexibility.
- On a predicted model, side-chain accessibility is indicative: side chains are the
  part a predictor places least reliably, even at high pLDDT.
- Surface patches use a transparent threshold, not SAP or CamSol, and the default
  exposure cut-off was checked against a single complex.
- A structural epitope says which residues are covered, not which ones the binding
  energy depends on.
- Buffer molar masses are derived from formulas, not measured, and only as right as
  the formula typed for each form. The recipes are one laboratory's, and nothing in
  the app knows solubilities.
- A panning enrichment is a ratio of two colony counts. It says the output grew,
  not that the selection worked: a background binder and a faster-growing clone
  enrich alike. Its stated error is the counting floor, not the total error.
- The culture plan is one division, by a yield you measured on a previous
  preparation. It predicts nothing, and it cannot tell that the host, the
  induction or the construct has changed since that yield was measured.
- The comparison across lots recomputes each derived value with the version you
  are running, and draws no trend: no fit, no control limit, no verdict on
  whether a lot is acceptable. It is not a LIMS and nothing in it is an audit
  trail.
- A session file records the inputs of a run, not its environment. It says
  which Python, Streamlit, Biopython and ANARCI the run saw, which is enough to
  tell you that two runs are not comparable and not enough to make them
  comparable.
- The worked example in `examples/` is a baseline, not a validation: the
  expected numbers were produced by this code. The one exception is the molar
  mass, which the test suite also computes from the residue formulas and the
  CIAAW atomic weights in this repository and finds to agree within 14 ppm.
  The isoelectric point and the extinction coefficients have no second source
  here, so nothing in the suite checks them.
- The provenance register shows the live value of every constant and cannot
  check that the sentence beside it still describes that value.
- Each instrument layout in Curves & spectra was written against one real
  export of its kind, and the extended information of a Jasco file is shown
  but never used in a computation.
- The A280/A260 convention of 1.8 has no published source and depends on the
  protein's aromatic content; it labels a reading and decides nothing.
- The extrema of a CD spectrum are set beside published bands as a hint, not
  a deconvolution, and the signal is not converted to mean residue
  ellipticity.
- A thermal melt is fitted as a two-state transition. Without a check of
  reversibility its Tm is apparent and depends on the heating rate, and no
  enthalpy is shown; with one, the enthalpy is van 't Hoff, not calorimetric.
  The fraction unfolded rests on the fitted baselines.
- A custom fit gives the parameters of the model chosen, from a fixed list;
  it does not say the model is the right one. Several models are shown side
  by side, never ranked into a verdict.
- The example files of Curves & spectra are simulated.

---

## 16. Troubleshooting

**An upload fails with "AxiosError: Request failed with status code 500".** The
browser could not hand the file to the server, and the request never reached
any of this code, which is why nothing appears in the app's logs. Two causes,
in the order worth trying.

First, a stale container. Push, then **Reboot app** in the Community Cloud
dashboard, then reload the page in the browser with a forced refresh
(Ctrl+Shift+R, Cmd+Shift+R on a Mac). A plain reload is not enough: the open
tab keeps asking for JavaScript files that the new container no longer has,
which shows up separately as "TypeError: Importing a module script failed",
usually in a panel that only appears once you click something, because those
parts of the page are fetched on demand.

Second, the configuration. `.streamlit/config.toml` must keep
`enableXsrfProtection = false`, which is what Community Cloud runs every app it
hosts with. Turning it on breaks every upload on the deployed app while
leaving a local `streamlit run` working perfectly, because locally there is one
origin and no proxy in between. A test fails if the setting comes back.

If neither helps, and uploads work after a restart but degrade again over
hours, the cause is memory rather than configuration: look in **Manage app**
for a container that was killed and restarted.

**"The app is updating", or a traceback, right after a deploy.** Community
Cloud swaps the source files under a server that is already running, and a
page loaded in that window can ask for a module in the middle of the swap,
which used to show `KeyError: 'generator'` or similar as a traceback. The app
catches that now, on every one of its own imports, and says it is updating;
reload after a few seconds. Underneath, in small type, it names the error it
caught. If the message is still there after several reloads, it is not an
update: that line says which import failed, typically a file missing from
the deployment.


**Did my change actually deploy?** The footer carries a seven-character
fingerprint of the source files, for example `v1.0.0 (build 20261028.1aed6b5)`.
It changes whenever a file the deployed app is made of changes: the code, this
manual, everything in the `data` folder (the sequence library, the codon usage
and germline position tables, the primers, the plasmid maps and the amino acid
structures), the Streamlit configuration and
the two dependency lists Community Cloud installs. If it still reads the same
after a push that touched one of those, Streamlit is serving the old container,
not your new code. Every Python package is pinned in `requirements.txt`, so a
dependency cannot change version without the fingerprint changing too.
**Reboot app**
in the Community Cloud dashboard. A build date alone cannot tell you this: two
pushes on the same day carry the same date.

**Which versions is the deployed app running?** The line under the footer,
for example `Running on Python 3.14.6 · Streamlit 1.66.1 · Biopython 1.88 ·
ANARCI 2026.2.13.2`, is read from the running server, not from a file, so it
covers what the fingerprint cannot: the interpreter Community Cloud actually
runs. Streamlit and Biopython
are the versions loaded in memory; ANARCI is the installed package, and reads
`absent` when it is not installed. A version there does not mean ANARCI works:
it also needs HMMER, and the analysis sidebar is where that is tested.

**"Some modules are out of date."** Every file is released together, and each one
carries a version `app.py` checks on startup. The message names the file and
both
versions; copy the whole folder rather than individual files. If it persists
after
a correct update, Streamlit is serving a cached import, **Reboot app** from the
Community Cloud dashboard clears it.

**No CDR annotation, or no germline table.** ANARCI is not installed in this
deployment. The sidebar caption confirms it. The regex annotator still works.

**"anchor not found: …"** on a sequence. The regex annotator could not find the
landmark it names. Either the construct is non-canonical, or the sequence is
truncated.
Check the sequence around that landmark.

**A `.ab1` read comes back as `no PelB`.** Either the wrong vector is selected, the read
is very poor, or the well was empty. Look at the quality trace.

**The cloning section says the fragment carries no sites.** A fragment amplified with
plain primers cannot be cloned by restriction. You need primers whose 5' tails
add the
sites the recipient also has.

**The cloning section rejects every pair.** Widen the enzyme set to *All commercial
enzymes*, check that the insert really carries the sites you expect, or try
another
recipient. The table of all pairs gives the reason for each rejection.

**A result looks wrong.** Please say so, with the sequence and what you expected. That
is the single most useful thing you can send back.

---

## 17. Under the hood

Built on Biopython (ProtParam, Restriction, pairwise alignment), ANARCI for
IMGT
numbering, FAMSA via `pyfamsa` for multiple alignment, `pymsaviz` for the
alignment
figure, `dna_features_viewer` for the plasmid maps, `reportlab` for the PDF,
and
Streamlit for the interface.

The synthetic-sequence generator uses a position-frequency matrix derived from
**PLAbDab-nano** (OPIG, University of Oxford); please cite that resource if you
publish anything built on the generated sequences.

The code is in two layers. The science is in importable modules with no
dependency
on the interface (`vhh_core.py`, `structure.py`, `codons.py`, `cloning.py`,
`sanger.py`, `repertoire.py`, `generator.py`, `constructs.py`, `triage.py`,
`library.py`) so a Jupyter notebook can use them
exactly the same way:

```python
import vhh_core as vc
df, annotations, errors = vc.analyze({"MyNb": "EVQLVESGGG..."})
```

The interface is the second layer: `app.py` routes, `shell.py` holds the
chrome,
`compute.py` holds every cached call, and `sections/` holds one module per
screen, each a `render(settings)` function that draws and computes nothing.
The analysis screen is a package rather than a module, `sections/analysis/`,
with one module per family and what they share in `_shared.py`.
Every screen has that same signature, which is what lets `app.py` work out the
whole set of screens from `shell.SECTIONS` instead of listing them: adding a
section is one entry there and one file in `sections/`. `app.py` was a single
3 911-line script before those screens were pulled out of it; the README lists
the files and the three rules that keep it from growing back.

There is a test suite: `pip install -r requirements.txt -r requirements-dev.txt`
then `pytest`. It also needs HMMER, which is a binary rather than a Python
package (`apt-get install hmmer`, `brew install hmmer` or
`conda install -c bioconda hmmer`); the run says so on its first line if it is
missing.
Almost
every test in it is a bug the app actually had, frozen so it cannot return.
GitHub Actions runs the whole suite on every push and pull request, and once a
week, on the Python version and the pinned dependencies the deployed app uses,
so the result on the repository's **Actions** tab is for the same combination
that runs online.

The source is at <https://github.com/TyrosinDuck/vhh-analyzer>, under the **MIT
licence**: use it, change it, redistribute it, build on it, keep the copyright
notice. One caveat is spelled out in `LICENSE`: that covers the app's own code
and cannot change its dependencies' terms, and one of them, `pyfamsa` (FAMSA,
used for the multiple alignment), is GPL-3.0-or-later.

If you use the app in published work, cite it by its DOI:
**10.5281/zenodo.23742269**. That is the *concept* DOI, it always resolves to
the latest archived release. The home page has a **Citing this tool** panel
with
the citation and a BibTeX entry ready to copy, and each release has a version
DOI
of its own on Zenodo for saying exactly which code produced a result.
