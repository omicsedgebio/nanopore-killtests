# Kill test B: does counting miscalled bases fix modification levels?

Locked before any read data were opened. Written 2026-12-23.

## Question

Dorado's inosine and pseudouridine (pseU) models only score a read position when the basecaller called the canonical base there (A for inosine, U for pseU). Inosine pairs like G and is often basecalled as G; pseU is often basecalled as C. Those reads are left out of the modification level (stoichiometry), so the level can be wrong. ONT confirmed this behaviour and knew of no fix (dorado#1615, closed 2026-07-23).

Test B asks whether a simple miscall-aware estimator measures the modified fraction at a site clearly better than the standard approach and its obvious fixes. If not, there is no tool to build.

## Data

ONT open data `s3://ont-open-data/rna-mod-validation-all5mer-2026.07/` (v6 SUP, all mod models, `--modified-bases-threshold 0`):

| Target | Positive BAM | Control BAM | Reference | Truth sites |
|---|---|---|---|---|
| Inosine (ChEBI 17596) | `basecalls/Inosine.bam` | `basecalls/control_A.bam` | `A_reference.fasta` | `Inosine_positions.bed` (256 sites, 32 oligos) |
| pseU (ChEBI 17802) | `basecalls/pseU.bam` | `basecalls/control_U.bam` | `U_reference.fasta` | `pseU_positions.bed` (256 sites, 32 oligos) |

The positive sample is treated as 100% modified at the truth sites, and the control as 0%.

## Per-read observation at a site

Primary, forward-strand, mapped reads whose alignment covers the site ±5 nt. At the site each read falls in one of 7 categories:

| Category | Meaning |
|---|---|
| c0, c1, c2, c3 | canonical base called; target mod probability in [0, .25), [.25, .5), [.5, .75), [.75, 1] |
| mis | the expected miscall: G for inosine, C for pseU |
| sub | any other base |
| del | deletion at the site |

Mod probability is (ML + 0.5) / 256 for the target code; a canonical call with no target entry counts as c0. Only per-site category counts are kept.

## Split

The 32 oligos of each target are ordered by sha1 of the oligo name. The first 16 are training oligos and the last 16 are test oligos. All scores below are on test oligos only.

## Simulated mixtures

For each site with ≥ 200 reads in both the positive and the control sample, and each true fraction f in {0, 0.1, …, 1.0}, draw 200 reads without replacement: round(200·f) from the positive counts and the rest from the control counts (multivariate hypergeometric). There are 3 replicates per site and f, with RNG seed 20261223.

## Estimators

- **B1 (standard):** (c2 + c3) / (c0 + c1 + c2 + c3). This is what a modkit-style count gives at a 0.5 threshold.
- **B2 (count miscalls):** (c2 + c3 + mis) / (c0 + c1 + c2 + c3 + mis).
- **B3, B4:** B1 and B2, each passed through an isotonic calibration (truth f on estimate) fitted on the training-site mixtures.
- **N (miscall-aware mixture):** a category distribution for "modified" and "unmodified" reads, estimated from pooled training-site counts of the positive and control samples (+0.5 per category). For each mixture, f̂ is the maximum-likelihood mixing fraction on a grid of 1,001 points in [0, 1].

## Endpoints, per target

1. **Problem present:** the median, over test sites, of the fraction of positive-sample reads in `mis` is ≥ 0.05. If not, the target fails: the miscall problem is too small here.
2. **Accuracy:** the median absolute error |f̂ − f| over test sites, f ≠ 0 and replicates. N must be ≤ 0.70 × the smallest of B1–B4.
3. **No extra false signal:** at f = 0, the mean f̂ of N minus the smallest mean f̂ among B1–B4 is ≤ 0.02.

**PASS for a target** needs all three. **Verdict PASS** if inosine or pseU passes. Otherwise FAIL.

## Known limits, stated in advance

- Synthetic oligos with known positions are the best case. ONT's models may have seen similar designs, so a PASS would be optimistic. Before building any tool, a PASS must be checked again on biological RNA (planned as UHRR inosine sites, to be specified in a later protocol).
- The positive samples may not be fully 100% modified. This affects every estimator equally.
- Reads are simulated as independent draws from one sample pair. Real mixtures may differ.

## Reported regardless of verdict

Per-target MAE for every estimator, the error by true fraction f, the miscall fraction distribution, and the f = 0 false signal.

## Clarifications before analysis

1. (2026-12-23, after reading 3 reads per BAM for tag format only.) The BAM headers show alignment with `-x map-ont`, not `-x sr` as ONT's `commands.sh` states. We use the BAMs as released. They are unsorted, so each file is streamed in full. Unmapped, secondary and supplementary records are skipped.
