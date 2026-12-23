<h1 align="center">Nanopore kill tests</h1>

<p align="center"><strong>Small, honest experiments that decide whether a nanopore tool is worth building, before we build it.</strong></p>

<p align="center">
  <img alt="Test A: no batch effect" src="https://img.shields.io/badge/test%20A-no%20batch%20effect-1a7f37">
  <img alt="Test B: fail" src="https://img.shields.io/badge/test%20B-fail-56607a">
  <img alt="Test C: fail" src="https://img.shields.io/badge/test%20C-fail-56607a">
  <img alt="Test C2a: echoes persist" src="https://img.shields.io/badge/test%20C2a-echoes%20persist-b0501c">
  <img alt="Public data only" src="https://img.shields.io/badge/data-public%20only-0a6b67">
  <a href="LICENSE"><img alt="MIT licence" src="https://img.shields.io/badge/licence-MIT-56607a"></a>
</p>

<p align="center">
  <img src="docs/img/killtest-flow.svg" width="820" alt="Animation: an idea, then the pass mark is locked, then the test runs on public data, then a gate decides: pass means build the tool, fail means stop and publish the negative result.">
</p>

## In one minute

- **The idea.** It is easy to build a tool that solves a problem nobody has, or one that an existing tool already solves. A *kill test* checks that first.
- **The rule.** We write down the pass mark **before** looking at any data. Then we run the test. If the idea misses the mark, we stop and publish the negative result.
- **The setup.** Only public data, analysed on GitHub Actions or a free Google Colab GPU. Nothing is re-sequenced.

| Test | Question in plain words | Status |
|---|---|---|
| **A** | When the *same* RNA is sequenced, do barcodes or run conditions change the measurements? | ✅ done: no barcode or run effect ([result](#result)) |
| B | How much RNA modification is missed when the base itself is misread? | ❌ done: too little to matter ([result](#test-b-result)) |
| C | Are some modification calls just "echoes" of a real one next door? | ❌ done: echoes are real, but no better flagger ([result](#test-c-result)) |
| C2a | Do Dorado's newer (v2) modification models remove those echoes? | ⚠️ done: only slightly smaller, still there ([result](#test-c2a-result)) |
| C2b | Can public human rRNA data, where real modifications sit side by side, test an echo flagger against the simple rule? | ✅ feasible: all 6 gates passed on one liver run ([gates](FEASIBILITY_C2b.md), [result](results/c2b_feasibility/summary.txt)); test itself not yet designed. Feasibility notebook: [notebook](notebooks/killtest_c2b_feasibility_colab.ipynb) · [open in Colab](https://colab.research.google.com/github/omicsedgebio/nanopore-killtests/blob/main/notebooks/killtest_c2b_feasibility_colab.ipynb) |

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

<p align="center">
  <img src="docs/img/test-a-result.svg" width="820" alt="Results from the real data. Barcode, pore well, time in run and kit clear none of the pass marks: for example 0 of 302 genes shift by barcode and all four barcodes measure the 30-nucleotide spike-in at 28 nt. Read speed clears the gene poly(A) mark in every gene: fast reads have tails 41 nt (barcoded) and 50 nt (standard kit) longer than slow reads, while the spike-in ruler moves only 1 to 2 nt.">
</p>

**In short: barcoding and run conditions did not change the measurements.** The four barcodes, the four pore wells, early versus late in the run, and barcoded versus standard kit all gave the same poly(A) tails and the same m6A levels, within the pass marks, on both flow cells. All four barcodes measured the 30-nt spike-in ruler at 28 nt.

**One mark was cleared, by read speed.** Within every gene, the fastest third of reads had longer poly(A) estimates than the slowest third (median +41 nt barcoded, +50 nt standard kit). By the locked rules this makes the formal verdict **PASS**. But it does not support the tool the test was for:

- It is a difference **between reads**, not between barcodes or runs. A tool that audits barcodes or runs would have nothing to flag here.
- The spike-in ruler, whose tails are all the same length, moves only 1–2 nt with speed. So the tail estimate is not simply thrown off by speed.
- A follow-up check (not pre-registered; 10,084 reads from 6 genes) found that fast reads also have longer tails in the **raw signal** (+26%), while the speed correction inside the basecaller adds about 13%. This points mostly to real differences between molecules rather than a measuring error. We have not checked whether earlier studies describe it, so we make no new claim here.

**Decision: we do not build a barcode or run audit tool.** The barcoded kit looks equivalent to the standard kit on this data. Next is test B.

| | Data |
|---|---|
| Run | [51225415217](https://github.com/omicsedgebio/nanopore-killtests/actions/runs/51225415217) (code [6f16cba](https://github.com/omicsedgebio/nanopore-killtests/commit/6f16cba)) |
| Reads | ~90,000 gene reads per barcode, ~360,000 per standard-kit flow cell, 100k–130k spike-in reads per barcode |
| Checks | every file read to the end; reads span the full 72-hour run |
| Full numbers | `results.json` and the per-factor tables in the run's `results` artifact |

---

## Test B: does counting misread bases fix modification levels?

### Why ask?

Dorado only looks for inosine at positions it reads as A, and for pseudouridine at positions it reads as U. But inosine is often read as **G**, and pseudouridine as **C**. Those reads drop out of the count, so the measured modification level can come out too low. ONT confirmed this and knew of no fix ([dorado#1615](https://github.com/nanoporetech/dorado/issues/1615)).

### The design

ONT released synthetic RNAs where every copy is modified at known sites, plus matching unmodified copies. We mix reads from the two in known proportions (0%, 10%, … 100%) and ask each method to recover the proportion. Five methods compete:

- the **standard count** (what modkit-style tools report),
- the standard count **plus the misread bases**,
- both of those, **calibrated** on separate training RNAs,
- a **new method** that uses every read, including misread ones, in a simple statistical model.

Methods are scored only on RNAs held back from training. The rules were locked before any reads were opened: **[PROTOCOL_B.md](PROTOCOL_B.md)** ([8ee4e64](https://github.com/omicsedgebio/nanopore-killtests/commit/8ee4e64)). To pass, the problem has to be real (at least 5% of modified reads misread at a typical site), and the new method has to cut the best other method's error by at least 30%.

### Test B result

<p align="center">
  <img src="docs/img/test-b-result.svg" width="820" alt="Results from the real data. Error in the measured modification level for five methods. Inosine: standard 3.6 points, count miscalls 2.2, standard calibrated 2.9, miscalls calibrated 1.9, new method 1.6, which is 15 percent better where 30 percent was needed. Pseudouridine: 3.1, 2.7, 3.1, 2.5 and 2.3, 8 percent better.">
</p>

**FAIL. The problem is real but small with the current models.** At a typical site only 2.5% of inosine reads were misread as G, and 1.3% of pseudouridine reads as C, below the 5% mark. The standard count was already within about 3–4 percentage points of the truth. The new method cut the best other method's error by 15% (inosine) and 8% (pseudouridine), well short of 30%. Simply adding the misread bases to the count gets most of the way.

One thing worth knowing (seen after the test, not part of its rules): the misreads cluster in certain sequence contexts. For inosine, 19 of 256 sites had a quarter or more of their reads misread, and one had 84%. At those sites the standard count will undercount noticeably.

**Decision: we do not build a stoichiometry tool.** These are man-made RNAs, so real samples could behave differently, but that would need its own test.

| | Data |
|---|---|
| Run | [51234501154](https://github.com/omicsedgebio/nanopore-killtests/actions/runs/51234501154) (code [2b35f44](https://github.com/omicsedgebio/nanopore-killtests/commit/2b35f44)) |
| Reads | about 2.1–2.4 million read observations at the known sites per sample; 128 training and 128 test sites per modification |
| Full numbers | `results_B.json` and per-site counts in the run's `results-b` artifact |

---

## Test C: are some modification calls "echoes" of a real one next door?

### Why ask?

A modified base changes the nanopore signal for a few bases around it. So a model can call a modification at a position *next to* a real one, even though that position is unmodified. ONT has described this ([dorado#1376](https://github.com/nanoporetech/dorado/issues/1376)), and a 2026 benchmark in *Nucleic Acids Research* names it as one of two main sources of false calls. Comparing against unmodified RNA cannot remove these echoes, because the unmodified RNA lacks the real modification that causes them.

### The design

Same synthetic RNAs as test B, now for four modifications (m6A, inosine, m5C, pseudouridine). We count how often *any* modification is called up to 4 bases away from a real one, compared with unmodified RNA. Then we compare three ways of cleaning up a list of called sites:

- **no filter**,
- the **simple rule**: drop a call if a stronger call sits within 2 bases,
- a **learned profile** of how strong echoes usually are at each distance, learned on separate training RNAs.

Locked before analysis: **[PROTOCOL_C.md](PROTOCOL_C.md)** ([983ae08](https://github.com/omicsedgebio/nanopore-killtests/commit/983ae08)). To pass, echoes must add at least 2 percentage points of false calls next to a real site, **and** the learned profile must beat the simple rule by at least 0.10 F1. The protocol also says, in advance, that this data makes the second part hard to pass: real sites here are about 9 bases apart, so the simple rule almost never throws away a real site.

### Test C result

<p align="center">
  <img src="docs/img/test-c-result.svg" width="820" alt="Results from the real data. Left: extra false-call rate one base from a real modification, compared with unmodified RNA: 19.5 points next to m6A, 11.4 next to inosine, 24.8 next to m5C, 22.2 next to pseudouridine, against a pass mark of 2. Right: F1 with no filter, the simple rule and the learned profile: m6A 0.49, 0.78, 0.61; inosine 0.57, 0.73, 0.60; m5C 0.53, 0.85, 0.69; pseudouridine 0.48, 0.74, 0.60.">
</p>

**FAIL, but the problem is real and large.** One base away from a real modification, the false-call rate rises by 11 to 25 percentage points over unmodified RNA, far above the 2-point pass mark. The biggest single case: next to m5C, the base before it is called 2′-O-methyl-G 44 percentage points more often than in unmodified RNA.

**Our learned profile did not help.** The simple ±2 rule did better for all four modifications (F1 0.73–0.85 against 0.60–0.69). Looking at why, after the test: the profile was learned on fully modified RNA, and when only part of the RNA is modified, the background from unmodified copies makes echoes look relatively stronger than the profile expects. We record that as a design flaw of this test, not something to fix after seeing the answer.

Two more observations, outside the test's rules:

- Even after the simple rule, 24–43% of the remaining calls were false. Many echoes sit 3–4 bases away, outside its window.
- The simple rule threw away 1–5% of real sites, because an echo was stronger than the real call.

**Decision: no tool from this test.** The echo problem is clearly worth solving, but showing that a flagger beats the simple rule needs RNA with real modifications close together, and ideally Dorado's newer (v2) modification models, which ONT says reduce false calls in some contexts. That would be a new test with its own protocol.

| | Data |
|---|---|
| Run | [51239913412](https://github.com/omicsedgebio/nanopore-killtests/actions/runs/51239913412) (code [f3c6fc4](https://github.com/omicsedgebio/nanopore-killtests/commit/f3c6fc4)) |
| Reads | about 300,000 reads per file; about 8,000 reads per site; 128 test sites per modification |
| Full numbers | `results_C.json` (rates by modification type and distance) and per-position counts in the run's `results-c` artifact |

---

## Test C2a: do Dorado's newer models remove the echoes?

### Why ask?

Test C used Dorado's first (v1) RNA modification models. In November 2026, Dorado 2.2.0 released v2 models for m6A, inosine, m5C and pseudouridine, with fewer false calls in some contexts. If v2 had already removed the echoes, there would be nothing left for a tool to do.

### The design

From each of the seven test C samples we took the same 50,000 reads (chosen by a fixed hash, not by their results). We compared ONT's released v1 calls with fresh v2 calls on the same raw signal, made with Dorado 2.2.0 on a free Google Colab GPU (Tesla T4, about 20 minutes per sample). The 2′-O-methyl-G model has no v2 yet, so it is left out of the score.

Locked before analysis: **[PROTOCOL_C2a.md](PROTOCOL_C2a.md)** ([d585e1d](https://github.com/omicsedgebio/nanopore-killtests/commit/d585e1d)). The idea would be **stopped** if, with v2, the echo rate one or two bases from every one of the four modifications fell below 2 percentage points.

### Test C2a result

<p align="center">
  <img src="docs/img/test-c2a-result.svg" width="820" alt="Results from the real data, same reads with v1 and v2 models. Largest extra false-call rate one or two bases from a real modification, v1 then v2: m6A 18.2 and 11.0 points; inosine 11.0 and 10.5; m5C 13.9 and 13.2; pseudouridine 21.4 and 18.5. Calls at the real site itself were unchanged: about 84 to 91 points with both.">
</p>

**The echoes survive the newer models.** With v2, the echo rate one base from a real modification is still 10.5 to 18.5 percentage points, far above the 2-point mark that would have stopped this idea. The biggest drop is next to m6A (18.2 to 11.0 points, from fewer m5C calls on the neighbouring base). For the other three it fell by 0.5 to 2.9 points.

**Real sites are found just as well.** The call rate at the modified base itself moved by less than half a point for all four.

One thing to know when reading these numbers: with v2, 55–82% of the 50,000 reads per sample were kept after alignment (single best match, forward strand, on a test RNA), against all 50,000 with v1. Each echo rate compares modified with unmodified RNA *within* the same model version, so this does not create or remove echoes, but the v1 and v2 numbers are not from exactly the same reads.

**Decision: the echo problem is still open, but this still does not justify building a tool.** What would justify it is evidence that a flagger beats the simple ±2 rule where it is known to fail: RNA with real modifications close together. That needs a different public dataset and its own locked test.

| | Data |
|---|---|
| Code | notebook [notebooks/killtest_c2a_colab.ipynb](notebooks/killtest_c2a_colab.ipynb) at [bea4289](https://github.com/omicsedgebio/nanopore-killtests/commit/bea4289); run on 23 Dec 2026 |
| Basecaller | Dorado 2.2.0, `rna004_sup@v6.0.0` with the `inosine_m6A_2OmeA@v2`, `m5C_2OmeC@v2`, `pseU_2OmeU@v2` and `2OmeG@v1` models |
| Full numbers | [results/c2a/](results/c2a/): `results_C2a.json`, the per-position counts (`counts.tar.gz`), and file checksums |

To re-score from the saved counts:

```
tar -xzf results/c2a/counts.tar.gz -C /tmp
python -m killtest_c2a.analyze /tmp/counts /tmp/c2a_out
```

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
| Modification level | The share of copies of an RNA that carry a chemical modification at one position (also called stoichiometry) |
| F1 | One score for a list of calls that balances missing real sites against including false ones (1 is perfect) |
| Inosine, pseudouridine | Two common RNA modifications; inosine is read like G, pseudouridine looks a lot like U |

## Why kill tests?

Our previous nanopore idea, [StableCall](https://github.com/omicsedgebio/stablecall), was built first and tested second. Its pilot showed it mostly repeated what the variant caller's own quality score already says, so we stopped it and published the negative result. Kill tests put that check first.

## How it runs

```
GitHub Actions, test A
  prep     pick ~300 genes, fetch the spike-in reference
  sites    stream ONT's m6A tables, keep sites in those genes      × 10 files
  sample   stream read slices from ONT's BAM files over HTTPS      × 10 files
  analyze  apply the locked rules, write the verdict

GitHub Actions, test B
  extract  count what each read shows at every known site          × 4 files
  analyze  mix reads, score five methods, write the verdict

GitHub Actions, test C
  extract  count calls up to 4 bases around every known site        × 8 files
  analyze  measure echoes, compare three filters, write the verdict

Google Colab (free T4 GPU), test C2a
  select   take the same 50,000 reads from each sample
  call     basecall them again with Dorado 2.2.0's v2 models         × 7 samples
  extract  count calls around every known site, v1 and v2
  analyze  compare echo rates, write the verdict
```

No large files are stored. Only small per-read tables are kept, as run artifacts or in [results/](results/).

To run the tests on your own computer (unit tests only, no big downloads):

```
pip install -e '.[dev]'
pytest -q
```

## Data

- Oxford Nanopore Technologies open data, `s3://ont-open-data/UHRR_HG002_2026.06/` (Dorado 2.0.0, `rna004_sup@v6.0.0`)
- Lexogen SIRV Set 4 sequences (spike-in reference)
- GENCODE release 49 gene annotation
- Oxford Nanopore Technologies open data, `s3://ont-open-data/rna-mod-validation-all5mer-2026.07/` (synthetic all-5-mer RNAs, Dorado 2.0.0, v6 SUP with modification models; raw signal re-basecalled with Dorado 2.2.0 for test C2a)
- Human rRNA direct RNA data, ENA `PRJEB108556` (Seguineau de Préval et al., *iScience* 2026), and the rRNA modification map of Taoka et al. 2018 (*Nucleic Acids Research*), for test C2b
- NCBI RefSeq rRNA sequences NR_003286.4, NR_003285.3, NR_003287.1

Part of [OmicsEdge](https://www.omicsedge.bio). MIT licence.
