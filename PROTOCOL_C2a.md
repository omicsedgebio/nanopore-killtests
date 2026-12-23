# Kill test C2a: do Dorado's v2 modification models remove the echoes?

Locked before any v2 basecalling. Written 2026-12-23.

## Why

Test C found large "echo" calls next to real modifications with the v1 RNA modification models: 11–25 percentage points above unmodified RNA, one base away. Dorado 2.2.0 (23 Nov 2026) added v2 models that ONT says give "reduced false positive rates in specific contexts". If v2 removes the echoes, there is no echo-flagging tool to build, and we stop.

## Data and calls

Same ONT synthetic RNAs as test C (`s3://ont-open-data/rna-mod-validation-all5mer-2026.07/`). Seven samples: m6A, Inosine, m5C, pseU, control_A, control_C, control_U.

- **Reads:** from each sample's released v1 BAM (`basecalls/<sample>.bam`), take the primary, forward-strand, mapped reads; keep the 50,000 read IDs with the smallest sha1. If the speed check below forces it, use a smaller N, fixed before any results are seen and never below 20,000.
- **v1 calls:** the released v1 BAM, restricted to those read IDs.
- **v2 calls:** Dorado 2.2.0 on `subset/<sample>.pod5`, restricted to the same read IDs (`--read-ids`).
  - Base model `rna004_sup@v6.0.0`; mod models `inosine_m6A_2OmeA@v2`, `m5C_2OmeC@v2`, `pseU_2OmeU@v2` and `2OmeG@v1` (no v2 exists).
  - `--modified-bases-threshold 0`, aligned to the same reference FASTA with Dorado's default minimap2 preset (`map-ont`, as in the v1 BAM headers).
- **Where:** v2 basecalling runs on a free Google Colab GPU; only small count tables are kept. Counting uses `killtest_c.extract` unchanged, plus a read-ID filter.
- **Speed check:** before the full run, basecall 2,000 reads of one sample. If the estimated time for 7 × N reads is over 9 hours, N is reduced to fit, down to 20,000 at the lowest. If it still doesn't fit, the test stops and we report that.

## Measure

Exactly test C's endpoint 1 statistic, on all 32 oligos per target. There is no split, because nothing is learned. For each target, modification code and distance d ∈ {1, 2}:

pooled modified / valid rate in the positive sample − the same in its control.

E(model) = for each target, the largest such excess over d ∈ {1, 2} and over the codes from the updated models (m6A, inosine, 2′-O-methyl-A, m5C, 2′-O-methyl-C, pseU, 2′-O-methyl-U). 2′-O-methyl-G is reported but not used in the decision, because its model did not change.

## Decision

- **KILL (v2 fixed it):** E(v2) < 0.02 for all four targets (m6A, inosine, m5C, pseU).
- **SURVIVES:** E(v2) ≥ 0.02 for at least one target. The echo problem persists in v2. The next step would be test C2b (a flagger on RNA with adjacent real modifications), under its own protocol.

## Reported regardless

- E(v1) and E(v2) per target, and the excess by code and offset (−4 … +4) for both.
- **Sensitivity check:** the call rate at the true site (offset 0, target code), positive minus control, for v1 and v2. If v2 is more than 10 points lower, we say so, because fewer echoes could then partly come from fewer calls overall.
- Reads basecalled, GPU type, Dorado version, and SHA-256 of the inputs.

## Known limits

- Synthetic oligos with sites about 9 nt apart, as in test C.
- The v1 BAMs came from Dorado 2.0.0 and v2 calls from 2.2.0. The base model is the same (`rna004_sup@v6.0.0`), but base calls can differ slightly between versions. Comparing the same reads keeps this small.
- Colab GPUs are not on ONT's tested list; Dorado's README says GPUs from Pascal onwards with ≥ 8 GB "are expected to work".
