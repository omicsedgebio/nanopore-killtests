<h1 align="center">Nanopore kill tests</h1>

<p align="center"><strong>Small, honest experiments that decide whether a nanopore tool is worth building, before we build it.</strong></p>

<p align="center">
  <img alt="Test A: running" src="https://img.shields.io/badge/test%20A-running-b0501c">
  <img alt="Public data only" src="https://img.shields.io/badge/data-public%20only-0a6b67">
  <img alt="Cost: $0" src="https://img.shields.io/badge/cost-%240%20(GitHub%20Actions)-33568f">
  <a href="LICENSE"><img alt="MIT licence" src="https://img.shields.io/badge/licence-MIT-56607a"></a>
</p>

<p align="center">
  <img src="docs/img/killtest-flow.svg" width="820" alt="Animation: an idea, then the pass mark is locked, then the test runs on public data, then a gate decides: pass means build the tool, fail means stop and publish the negative result.">
</p>

## In one minute

- **The idea.** It is easy to build a tool that solves a problem nobody has, or one that an existing tool already solves. A *kill test* checks that first.
- **The rule.** We write down the pass mark **before** looking at any data. Then we run the test. If the idea misses the mark, we stop and publish the negative result.
- **The setup.** Only public data. Everything runs on free GitHub Actions. Nothing is re-sequenced or re-basecalled.

| Test | Question in plain words | Status |
|---|---|---|
| **A** | When the *same* RNA is sequenced, do barcodes or run conditions change the measurements? | ⏳ running |
| B | How much RNA modification is missed when the base itself is misread? | planned |
| C | Are some modification calls just "echoes" of a real one next door? | planned |

---

## Test A: does barcoding or the run itself change direct RNA measurements?

### Why ask?

Direct RNA sequencing reads native RNA molecules one at a time. Two of the things it measures matter a lot to biologists:

- **poly(A) tail length**: the string of A's at the end of an RNA, which affects how long the RNA lasts;
- **m6A**: a chemical mark on RNA bases, studied in many diseases.

In May 2026 Oxford Nanopore released a kit that lets you **barcode** up to 24 RNA samples and sequence them together. That saves money, but it raises a question: *does the barcode, or where and when a molecule was read, nudge these numbers?*

There is a reason to check. In an open Dorado issue ([#1473](https://github.com/nanoporetech/dorado/issues/1473)), a lab using home-made barcodes found that poly(A) lengths shifted with the barcode, and Dorado's developers agreed with their diagnosis (the step that trims the adapter off the RNA). A fix is on their backlog. We found no published check of the new official kit.

### The design

<p align="center">
  <img src="docs/img/test-a-design.svg" width="820" alt="Animation: one tube of RNA is split into four barcodes that share one flow cell, and is also run without barcodes on a second flow cell. Molecules move into pores over a run of about 70 hours. Because the RNA is the same everywhere, any difference is technical.">
</p>

Oxford Nanopore published exactly the experiment we need (`UHRR_HG002_2026.06` open data):

- **One** RNA sample (a human reference RNA plus spike-in controls) is split across **4 barcodes** on one flow cell.
- The same RNA is also run **without barcodes** on the standard kit.
- Every design is repeated on **2 flow cells**.

Because the RNA is identical everywhere, **any difference must be technical, not biological.**

### The built-in ruler

<p align="center">
  <img src="docs/img/test-a-ruler.svg" width="820" alt="Illustration, not results: four barcode tracks measure a spike-in RNA whose tail is 30 nucleotides. First all four match the ruler. Then barcode 03 reads 10 nucleotides longer, the kind of shift the test looks for.">
</p>

The library contains **SIRV spike-ins**: man-made RNAs whose isoform set is made with a **30-nt** poly(A) tail ([Lexogen](https://www.lexogen.com/sirvs/design/)). That gives a ruler inside every run. A few "long SIRVs" with no stated tail length make up about 3% of the spike-in reads; they are spread evenly across groups, so they cannot create a difference between groups. In a quick check of 20,000 non-human reads from one barcode, about 11,000 were spike-ins, and their tails measured a median of **28 nt** (middle half 23–34 nt). The ruler is there and readable.

### What counts as "a problem"

<p align="center">
  <img src="docs/img/test-a-rules.svg" width="820" alt="Diagram: three locked pass marks. Gene poly(A) tails shift by 5 nt or more in at least 10 percent of genes; m6A shifts by 5 points or more at 10 percent of sites or more; the spike-in ruler shifts by 5 nt or more. Any one cleared means pass.">
</p>

We compare the groups a lab cannot control or often ignores: **barcode, kit, time in the run, pore well, and how fast the RNA moved through the pore.** A shift only counts if it is clear statistically **and** repeats on both flow cells.

- **PASS** (a technical shift exists): we build a tool that finds these shifts in anyone's run, with an interactive report.
- **FAIL** (no shift that matters): we stop and report that the new kit looks equivalent. That is also useful to know.

The full rules are in **[PROTOCOL_A.md](PROTOCOL_A.md)**, committed before any analysis ([4d9f95a](https://github.com/omicsedgebio/nanopore-killtests/commit/4d9f95a)). One clarification was added before analysis and is listed openly in its Deviations section.

### Result

**Running now.** The verdict, and figures drawn from the real data, will appear here, whether the test passes or fails.

---

## Words used here

| Word | Meaning |
|---|---|
| Flow cell | The consumable chip with thousands of tiny pores that read molecules |
| Pore well | Each channel on a flow cell has 4 wells; only one is read at a time |
| Barcode | A short tag added to each sample so several samples can share a flow cell |
| Translocation speed | How fast the RNA strand moves through the pore (about 115 bases per second in a quick check of this data) |
| Median | The middle value: half the reads are above it, half below |
| Spike-in | A known, man-made RNA added to a sample as a control |

## Why kill tests?

Our previous nanopore idea, [StableCall](https://github.com/omicsedgebio/stablecall), was built first and tested second. Its pilot showed it mostly repeated what the variant caller's own quality score already says, so we stopped it and published the negative result. Kill tests put that check first.

## How it runs

```
GitHub Actions (free)
  prep     pick ~300 genes, fetch the spike-in reference
  sites    stream ONT's m6A tables, keep sites in those genes      × 10 files
  sample   stream read slices from ONT's BAM files over HTTPS      × 10 files
  analyze  apply the locked rules, write the verdict
```

No large files are stored. Only small per-read tables are kept as run artifacts.

To run the tests on your own computer (unit tests only, no big downloads):

```
pip install -e '.[dev]'
pytest -q
```

## Data

- Oxford Nanopore Technologies open data, `s3://ont-open-data/UHRR_HG002_2026.06/` (Dorado 2.0.0, `rna004_sup@v6.0.0`)
- Lexogen SIRV Set 4 sequences (spike-in reference)
- GENCODE release 49 gene annotation

Part of [OmicsEdge](https://www.omicsedge.bio). MIT licence.
