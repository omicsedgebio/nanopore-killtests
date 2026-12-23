# OmicsEdge nanopore kill tests

Small, pre-registered experiments that decide whether a proposed nanopore tool is worth building. Each test fixes its pass threshold before it runs, uses only public data, and runs on free GitHub Actions. Negative results are kept and reported.

| Test | Question | Protocol | Status |
|---|---|---|---|
| A | When the same RNA is sequenced, do barcodes or run conditions (time in run, pore well, translocation speed, kit) shift poly(A) length or m6A level by amounts that matter? | [PROTOCOL_A.md](PROTOCOL_A.md) | locked, not yet run |

Data: Oxford Nanopore open data (`UHRR_HG002_2026.06`), streamed over HTTPS. Nothing is re-basecalled.

Run locally (unit tests only): `pip install -e '.[dev]' && pytest -q`
