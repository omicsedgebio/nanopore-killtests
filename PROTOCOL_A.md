# Kill test A: do run conditions or barcodes shift direct RNA measurements?

Status: **locked 2026-12-22, before any measurement data were analysed.** Changes after this commit must be listed in the Deviations section with a reason.

## Question

When the same RNA is sequenced with ONT direct RNA chemistry, do technical factors (barcode, kit, time in run, translocation speed, pore well) shift the measurements people use (per-read poly(A) length, site m6A level) by amounts that matter, beyond chance and reproducibly across flow cells?

If not, a run-and-barcode audit tool has nothing to report and is not built (negative result, reported as such). The strongest existing baseline is the default assumption made by current tools (e.g. TAILcaller, modkit dmr): no technical effect beyond replicate noise.

## Data (public, ONT open data, `s3://ont-open-data/UHRR_HG002_2026.06/`)

| Unit | Kit | Flow cell | Files |
|---|---|---|---|
| DRB rep1 | SQK-DRB004-24, barcodes 01–04, same library `UHRR_SIRV_1` | PBM60157 | `analysis/dRNA/SUP/UHRR/DRB004_24/UHRR_DRB004_24_PolyA_1/samples/barcode0{1..4}/` |
| DRB rep2 | as above | PBK76730 | `…/UHRR_DRB004_24_PolyA_2/samples/barcode0{1..4}/` |
| RNA rep1 | SQK-RNA004 singleplex | (from BAM header) | `analysis/dRNA/SUP/UHRR/RNA004/UHRR_RNA004_PolyA_1/samples/UHRR_RNA004_PolyA_1/` |
| RNA rep2 | as above | (from BAM header) | `…/UHRR_RNA004_PolyA_2/…` |

All: Dorado 2.0.0, `rna004_sup@v6.0.0`, mod models `@v1`, `--estimate-poly-a`, minimap2 to GRCh38 (ONT's files; nothing re-basecalled). Inputs per unit: `alignment/reads.bam` (+ `.bai`, always passed explicitly as `file##idx##file.bai`), `mods/*.mods.bedmethyl.gz`. SIRV reference: Lexogen SIRV Set 4 (`SIRV_ERCC_longSIRV_multi-fasta_20210507.fasta`).

## Read sampling (fixed)

1. **Genes.** From ONT's cohort `gene_counts.tsv` of DRB rep1: GENCODE genes on chr1–22, X (no chrM), with 1,000–5,000 reads in barcode01. If more than 400, take 400 by a fixed hash of the gene ID (sha1, lowest 400). Coordinates: GENCODE v49 basic GTF `gene` records.
2. **Reads per gene.** All primary, mapped reads (MAPQ ≥ 10) overlapping the gene on the gene's strand; reads overlapping two selected genes are dropped. Keep a read if `sha1(read_id)` falls in the lowest *f* of hash space, *f* chosen per file so the expected count is 300 per gene per DRB barcode file and 1,200 per gene per RNA004 file.
3. **SIRV reads.** All unmapped reads in each file, mapped with `minimap2 -ax splice -uf -k14` to the SIRV/ERCC reference; keep primary hits with MAPQ ≥ 1 to SIRV contigs (not ERCC). RNA004 files: keep the 25% hash subsample.
4. **Per-read fields.** `pt` (poly(A) estimate), `pa`, `ns`, `du`, `st`, `ch`, `mx`, `er`, `qs`, query length, read group (barcode, flow cell).
   - Poly(A) analyses use reads with `pt > 0`.
   - Time in run = `st` minus the run's `acquisition_start_time` (hours).
   - Body speed (bases/s) = query length / ((`ns` − poly(A) end sample from `pa`) / 4000); reads without a valid poly(A) end are excluded from speed.
5. **Per-read m6A.** Candidate sites = `a` (m6A) records in the RNA rep1 bedMethyl with valid coverage ≥ 100 and percent modified ≥ 10, inside selected genes. Per read and covered candidate site: modified if the m6A probability ≥ 0.5, otherwise not modified (no fail filter). Used only for the per-read factors (time, speed, well).

## Factors and levels (fixed)

| Factor | Levels | Within |
|---|---|---|
| Barcode | barcode01–04 | each DRB flow cell |
| Well (`mx`) | 1, 2, 3, 4 | each flow cell, pooled over barcodes |
| Time in run | first vs last third of that flow cell's reads by time | each flow cell |
| Body speed | slowest vs fastest third | each flow cell |
| Kit | DRB (pooled barcodes) vs RNA004 | pairings rep1–rep1 and rep2–rep2 |

## Endpoints and pass rules (fixed)

The effect for a multi-level factor (barcode, well) is the largest |level median − median of all other levels|. For two-level factors it is the difference between the two levels.

**E1. Gene poly(A).** For genes with ≥ 50 reads in every compared level, compute the effect and a Mann–Whitney p-value (multi-level factors: Kruskal–Wallis). Apply BH correction per factor and flow cell.
- A gene is *affected* if |effect| ≥ 5 nt and q < 0.05 in **both** flow cells (kit: both pairings) with the same direction. For multi-level factors the same level must be extreme in both.
- Factor passes if affected genes ≥ 10% of eligible genes.
- Kit only: it must also reach ≥ 2× the affected fraction for RNA rep1 vs RNA rep2, which is the same-kit flow-cell noise floor.

**E2. Site m6A level.**
- Barcode and kit use ONT's full-depth bedMethyl `a` records with valid coverage ≥ 30 in every compared unit. Test each site with Fisher's exact test (multi-level: χ² test on the 2×k table) and apply BH correction.
- Time, speed and well use the per-read candidate-site calls from sampling, with ≥ 30 reads per level.
- A site is *affected* if |Δ percent modified| ≥ 5 points and q < 0.05 in both flow cells (kit: both pairings), with the same direction.
- Factor passes if affected sites ≥ 10% of eligible sites. Kit also needs ≥ 2× the RNA rep1 vs rep2 fraction.

**E3. SIRV poly(A) (true tail 30 nt).** Take the median `pt` of SIRV reads per level, using levels with ≥ 200 SIRV reads.
- Factor passes if the effect is ≥ 5 nt in both flow cells (kit: both pairings) with the same direction, and the bootstrap 95% CI of the effect (1,000 resamples) excludes 0 in both.
- Kit also needs |effect| ≥ 2× |median(RNA rep1) − median(RNA rep2)|.

**Verdict.** **PASS** (build the tool) if any factor passes any endpoint. **FAIL** (kill; report negative) otherwise. Descriptive outputs (channel-level spread, end-reason mix, accuracy, read length, SIRV absolute bias) are reported but do not affect the verdict.

## Limits stated in advance

- One sample type (UHRR + SIRV), one basecaller version, 4 of 24 barcodes, 2 flow cells per kit. A FAIL means "no material effect detected in this design", not "never".
- SIRV tails are nominally 30 nt; synthesis variation is unknown. E3 uses differences between levels, not absolute error.
- Kit and flow cell are confounded by design; the noise-floor rule only partly addresses this.

## Compute

GitHub Actions only (public repo, free runners). Streams region slices and bedMethyl files by HTTPS; stores only per-read feature tables and filtered site tables as artifacts. Nothing processed on the owner's Mac beyond unit tests on synthetic data and a ≤ 20,000-read smoke test.

## Deviations

1. 2026-12-22, before any measurement data were analysed (clarification). For well, time and speed, "both flow cells" means the two flow cells of one kit. The DRB pair (PBM60157, PBK76730) and the RNA004 pair (PBK76718, PBK77354) are evaluated separately, and the factor passes if either pair meets the rule. This gives two chances instead of one, a mild loosening that is reported with the result. Time and speed thirds are cut on each flow cell's gene reads and applied unchanged to its SIRV reads and m6A calls. Barcode applies to DRB only; kit uses the pairings DRB rep1–RNA rep1 and DRB rep2–RNA rep2. The RNA004 25% SIRV subsample uses `samtools view --subsample 0.25 --subsample-seed 1` (hash of read name).
2. 2026-12-22, before analysis. The gene band 1,000–5,000 reads in barcode01 gives fewer than 400 genes (309 before chromosome filtering), so all eligible genes are used, as the rule allows.
