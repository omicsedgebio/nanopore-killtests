# Kill test C2b: feasibility check (before any protocol)

Written 2026-12-23, before the notebook was run.

**Purpose.** Test C showed that modification "echoes" are large, but its synthetic RNAs never have two real modifications close together, so it could not test where the simple ±2 nt rule fails. Human ribosomal RNA does have such sites. Before writing and locking a C2b protocol, this check asks only whether the public data can support one. **It computes no modification rates.**

## Data

- Signal: ENA [PRJEB108556](https://www.ebi.ac.uk/ena/browser/view/PRJEB108556), human rRNA, SQK-RNA004 (Seguineau de Préval et al., *iScience* 2026, doi:10.1016/j.isci.2026.118476). This check uses one small run: `Liver1_rep1` (ERR16775800, 0.49 GB, MD5 3624480a2fcc7535f78749feecb0fbb2).
- Known sites: Taoka et al. 2018, *NAR* 46:9289, Table 1 (228 sites, mass spectrometry), in [killtest_c2b/sites_taoka2018.tsv](killtest_c2b/sites_taoka2018.tsv).
- Reference: NCBI 18S NR_003286.4, 5.8S NR_003285.3, 28S NR_003287.1. All 228 sites fall on the expected unmodified base in these sequences.
- Clustered sites: 62 sites of a type Dorado can call (Ψ, Am, Cm, Gm, Um, m6A, m5C), at least 50% modified, with another known modified site within 2 nt.

## Method

1. Convert the run's FAST5 files to POD5 and count its reads.
2. Pick 5,000 reads with the smallest sha1 of the read ID.
3. Basecall them with Dorado 2.2.0: `rna004_sup@v6.0.0` with the v2 models `inosine_m6A_2OmeA`, `m5C_2OmeC` and `pseU_2OmeU`, plus `2OmeG@v1`. Align to the reference above.
4. Summarise with `python -m killtest_c2b.feasibility summarise`.

## Gates (all must pass)

| Gate | Pass if |
|---|---|
| F1 reads | the run has at least 10,000 reads after conversion |
| F2 mapping | at least 50% of the 5,000 reads map forward (primary) to 18S, 5.8S or 28S |
| F3 coordinates | all 228 known sites sit on the expected base in the reference |
| F4 depth | projected to the whole run, at least 80% of the 62 clustered sites reach 200 reads |
| F5 time | basecalling enough reads for F4's depth takes at most 9 h on the Colab GPU used |
| F6 tags | at least 95% of mapped reads carry modification calls for all four bases |

**If all pass:** write and lock `PROTOCOL_C2b.md` (neighbour-aware flagger vs the ±2 rule, scored against the known sites), then run it.

**If any fails:** stop the C2b line, unless the failure has a cheap fix that changes no gate, such as pooling several small runs of the same tissue for depth. That decision will be recorded before any modification rates are looked at.

## Known issues, decided now

- Two Table 1 values are printed above 100 (28S Am1521: 109; 28S m3U4500: 120). They are kept as printed. In C2b, Am1521 will be left out of the scoring; m3U is not a type Dorado can call.
- There is no unmodified (IVT) control in this dataset. C2b must therefore score calls against the known-site map rather than as excess over a control.
