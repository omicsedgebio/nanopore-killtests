# Kill test C2b: does a learned echo flagger beat simple rules where real modifications sit side by side?

Status: **locked** when committed. Written 2026-12-23. No modification rates had been computed from these data when this was written: the feasibility check ([FEASIBILITY_C2b.md](FEASIBILITY_C2b.md), [result](results/c2b_feasibility/summary.txt)) looked only at read counts, mapping, depth, time and tag presence.

## Question

Tests C and C2a showed that Dorado makes many false modification calls next to real ones ("echoes"), with both v1 and v2 models. A simple rule (drop a call if a stronger one sits within 2 nt) removes many of them. But it must also drop real modifications that sit next to stronger real ones, and the test C data could not show that cost.

Human rRNA has many such clusters. **Can a flagger that learns echo patterns from one rRNA beat the simple rules on another?** If not, an echo-flagging tool is not worth building.

## Prior art (checked 2026-12-23, one search pass)

- Neighbour effects are widely reported:
  - a 2026 *NAR* benchmark of Dorado models names "current alterations at sites neighbouring a modified residue" as a major source of false positives;
  - an eLife analysis of m6A;
  - nanoSundial (bioRxiv 2025);
  - SWARM (bioRxiv 2025).
- Existing remedies:
  - matched IVT or synthetic modification-free controls (NAR 2026; *Genome Biology* 2026; bioRxiv 2025.05.01.651717);
  - modelling neighbours inside the detector's training (SWARM; DirectRM);
  - fixed offset corrections (*E. coli* rRNA benchmark, bioRxiv 2026.04.15.718756).
- This pass found no post-hoc flagger for Dorado's own calls that works **without** a control. "Not found" does not mean absent, so a PASS would still need a fuller prior-art check before any novelty claim.

## Data

- **Signal:** ENA PRJEB108556 (Seguineau de Préval et al., *iScience* 2026), human rRNA, SQK-RNA004, converted FAST5. Fifteen runs, grouped into three tissues:
  - **liver:** Liver1_rep1, Liver1_rep2, Liver2_rep1, Liver2_rep2, Liver3_rep1, Liver3_rep2 (ERR16775800–ERR16775805);
  - **iPSC:** Stem1_rep1–rep3, Stem2_rep1–rep3 (ERR16775806–ERR16775811);
  - **HeLa:** HeLa1–3 (ERR16775812–ERR16775814).

  SKOV3ip1 (ERR16775815, 64 GB) is not used, because of its size. Each tarball is checked against its ENA MD5.
- **Known sites:** Taoka et al. 2018, *NAR* 46:9289, Table 1 (mass spectrometry; TK6 and HeLa cells), as [killtest_c2b/sites_taoka2018.tsv](killtest_c2b/sites_taoka2018.tsv).
- **Reference:** 18S NR_003286.4, 5.8S NR_003285.3, 28S NR_003287.1. All 228 sites sit on the expected base (checked by `killtest_c2b.reference`).

## Processing

1. Per run:
   - convert FAST5 to POD5;
   - take the **20,000 reads with the smallest sha1 of the read ID** (all reads if the run has fewer);
   - basecall with **Dorado 2.2.0**, `rna004_sup@v6.0.0`, with modification models `inosine_m6A_2OmeA@v2`, `m5C_2OmeC@v2`, `pseU_2OmeU@v2` and `2OmeG@v1`, and `--modified-bases-threshold 0`;
   - align to the reference with Dorado's built-in aligner, default settings.
2. **Speed rule.** If the first run's basecalling speed projects more than 9 h in total, the per-run read number is cut by the same factor for all runs (minimum 10,000). This is decided before any counts exist.
3. **Counting.**
   - Use reads that are primary, forward, mapped and not supplementary.
   - Count each reference position where the read base equals the reference base.
   - For every modification code of that base, add 1 to *valid*, and add 1 to *modified* if the code's probability is ≥ 0.5.
   - Codes:
     - A: `a` (m6A), `17596` (inosine), `69426` (Am);
     - C: `m` (m5C), `19228` (Cm);
     - G: `19229` (Gm);
     - T: `17802` (Ψ), `19227` (Um).
   - A base in the read with no probability recorded counts as probability 0 when the MM tag uses implicit mode (`.` or none), and is skipped in `?` mode.
4. **Pooling.** Counts from all runs of a tissue are added together. A position is scored in a tissue only if its *valid* count is ≥ 100.

## Calls

- In each tissue, a position is **called** if its highest code rate (modified / valid) is at least **0.10**.
- Its **strength** is that highest rate.
- Calls are judged by position only. The code that wins is reported but not scored, because cross-reactivity is a different question from echoes.

## Truth

- **Positive:** a Taoka site of a type Dorado can call (Ψ, Am, Cm, Gm, Um, m6A, m5C) with percent ≥ **90**. 28S Am1521 is excluded, because its printed value of 109 is suspect.
  - This gives 59 positives in 18S and 84 in 28S. Of the 28S positives, 33 have another known site within 2 nt and 50 within 4 nt.
- **Not scored:**
  - Taoka sites of callable types below 90%, and Am1521 (76 sites);
  - the 9 sites of types Dorado cannot call (m1acp3Ψ, ac4C ×2, m7G, m62A ×2, m3U, m1A, Ψm), and every position within 4 nt of them.
- **Negative:** every other scored position.

## Train and test split

Fixed now, by molecule:

- **Training: 18S + 5.8S.**
- **Testing: 28S.**

The three tissues give three separate sets of training examples. No 28S data is used to fit or tune anything.

## Filters compared

Each filter is applied to the list of called positions in one contig and one tissue.

| Name | Rule |
|---|---|
| N | no filter |
| H2 | drop a call if another call within 1–2 nt is stronger (ties: keep both) |
| H4 | the same, within 1–4 nt |
| L0 | logistic model on the call's own features only: strength, and a one-hot of the reference base (A/C/G/T) |
| **L** | L0's features plus, for each offset d = −4…−1, +1…+4: the neighbour's strength if it is called (else 0), and whether that neighbour is stronger (0/1) |

- **Fitting (L0 and L):**
  - Features are standardised with training means and standard deviations.
  - The model is L2-penalised logistic regression (penalty 1.0 on standardised weights, intercept not penalised), fitted by Newton–IRLS (tolerance 1e-8, at most 100 iterations), with balanced class weights.
  - Training examples are the called positions in 18S and 5.8S, pooled over tissues. A call is kept if the predicted probability is ≥ 0.5.
- L0 is there so that any gain from L can be attributed to neighbour information, not to simply learning a better threshold.

## Scoring (28S only, each tissue separately)

- TP = kept call at a positive.
- FP = kept call at a negative.
- FN = positive not kept, including positives that were never called.
- F1 = 2TP / (2TP + FP + FN).

## Pass mark

For each tissue t: **ΔF1(t) = F1(L) − max(F1(N), F1(H2), F1(H4), F1(L0))**.

**PASS** if the median of ΔF1 over the three tissues is ≥ **0.10**, and ΔF1 > 0 in **all three** tissues. Otherwise, **FAIL**.

## Decision

- **PASS:** run a full prior-art check. Then the owner decides whether to start an open-source echo-aware filter for Dorado modBAM / bedMethyl output.
- **FAIL:** stop the search for a nanopore modification tool, and publish the negative result in this repository.

## Reported but not deciding

- Recall at 28S positives that have another known site within 2 nt, for H2, H4, L0 and L.
- Precision and recall for every filter and tissue, and the winning-code mix.
- Sensitivity checks:
  - positives at ≥ 80% instead of ≥ 90%;
  - a call threshold of 0.05 or 0.20 instead of 0.10;
  - training on 28S and testing on 18S.
- The feasibility run showed 5,003 primary records for 5,000 basecalled reads. The count of records per read ID is reported.

## Known limits, stated before the result

- There is no unmodified (IVT) control, so calls are scored against the known-site map, not as excess over a control. Real but unlisted sites (for example, Ψ sites listed only by Holvec et al.) count as false positives equally for every filter.
- The Taoka stoichiometry comes from TK6 and HeLa cells, while two of the three tissues here are liver and iPSC. Using only ≥ 90% sites limits this, because most of those are constitutive.
- The test set is one molecule (28S) with 33 clustered positives within 2 nt, so the clustered-site recall is noisy.
- Reads run 3′→5′, so the 5′ part of 28S has the lowest depth (feasibility: lowest projected depth at 28S 389 and 1768–1849).
