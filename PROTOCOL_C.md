# Kill test C: are some modification calls "echoes" of a real one next door?

Locked before any test C analysis. Written 2026-12-23. Test B used the Inosine, pseU, control_A and control_U BAMs for different counts; no neighbour positions were looked at.

## Question

A modified base changes the nanopore signal for several neighbouring bases. A modification model can then call a modification at a position next to a real one, even though that position is unmodified. ONT has described this ("most likely a m5C FP call next to a real m6A", dorado#1376). A 2026 NAR benchmark (Diensthuber … Novoa, gkag349) names neighbouring sites as one of two main sources of false positives. Unmodified controls cannot remove these calls, because a control lacks the real modification that causes them.

Test C asks two things:

1. Are neighbour false calls common enough to matter in current v6 data?
2. If yes, does a learned neighbour profile flag them clearly better than the simple rule "drop a call if a stronger call sits within ±2 nt"?

## Data

ONT open data `s3://ont-open-data/rna-mod-validation-all5mer-2026.07/` (Dorado 2.0.0, `rna004_sup@v6.0.0` with all four `@v1` mod models, `--modified-bases-threshold 0`):

| Target | Positive BAM | Control BAM | Truth sites |
|---|---|---|---|
| m6A | `m6A.bam` | `control_A.bam` | `m6A_positions.bed` |
| Inosine | `Inosine.bam` | `control_A.bam` | `Inosine_positions.bed` |
| m5C | `m5C.bam` | `control_C.bam` | `m5C_positions.bed` |
| pseU | `pseU.bam` | `control_U.bam` | `pseU_positions.bed` |

Each target has 256 sites on 32 oligos, about 9 nt apart. The positive sample is modified only at its truth sites.

## Counts

Reads: primary, forward-strand, mapped, covering the truth site ±6 nt.

At each truth site, offsets −4 … +4 are examined, and every modification code that Dorado reports for the base there:

| Base | Codes |
|---|---|
| A | m6A `a`, inosine `17596`, 2′-O-methyl-A `69426` |
| C | m5C `m`, 2′-O-methyl-C `19228` |
| G | 2′-O-methyl-G `19229` |
| U | pseU `17802`, 2′-O-methyl-U `19227` |

For each (oligo, site, offset, code) we count *valid* reads (the read shows the code's canonical base there) and *modified* reads (a valid read with probability ≥ 0.5 for that code). A canonical call with no entry for the code counts as unmodified.

## Split

As in test B: per target, the 32 oligos are ordered by sha1 of the name. The first 16 are training oligos and the last 16 are test oligos. All endpoints use test oligos.

## Endpoint 1: problem present

For each target, code and distance d ∈ {1, 2} (offsets ±d pooled), take the pooled modified / valid rate in the positive sample minus the same in the control.

**Problem present** if, for any target, some code at d = 1 or d = 2 has an excess of ≥ 0.02 (2 percentage points).

## Endpoint 2: flagger vs simple rule

This is site-level, the way a user sees a pileup. For each test site, each fraction f ∈ {0.25, 0.5, 1.0} and 3 replicates (seed 20261224), every (offset, code) position gets a simulated depth of 200: valid reads drawn as Binomial(200, f·r_pos + (1−f)·r_ctrl), where r is that position's modified/valid rate. Positions with fewer than 50 valid reads in either sample are skipped.

A position is **called** when its simulated rate is ≥ 0.10. Truth: offset 0 with the target's code is a real site. Every other called position (offset ≠ 0) is false. Offset 0 with a different code (cross-reactivity) is outside the scope and is not scored.

Within one site window, three filters are compared:

- **None:** keep every call.
- **H (simple rule):** drop a call if another call within ±2 nt has a higher rate.
- **L (learned profile):** from training oligos at f = 1, for each (target, signed offset, code) take the 95th percentile of rate(neighbour) / rate(true site). A call at offset d from another call t is dropped if rate ≤ that ratio × rate(t), with offset and code taken relative to t. If no ratio was learned for that combination, H is applied.

Score: F1 for recovering the real sites, pooled over test sites, fractions and replicates, per target.

**Endpoint 2 is met** if, for any target, F1(L) − F1(H) ≥ 0.10.

## Verdict

**PASS** needs both endpoint 1 and endpoint 2 (for the same target in endpoint 2). Otherwise **FAIL**.

If endpoint 1 is met but endpoint 2 is not, the result reads: "the problem exists, but this data cannot show a better flagger". Real sites here are never within 2 nt of each other, so the simple rule almost never drops a real site. That is the main way it can fail on real RNA. Showing that would need a dataset with adjacent real modifications and its own protocol.

## Known limits, stated in advance

- The data uses the v1 mod models. Dorado 2.2.0's v2 models claim fewer false positives in specific contexts, so a problem seen here may be smaller with v2.
- Synthetic oligos; known sites; independent simulated draws.
- Fixed thresholds (0.5 per read, 0.10 per site) stand in for user settings.

## Reported regardless of verdict

The excess false-call rate by target, code and offset (−4 … +4), and F1, precision and recall for None, H and L per target.
