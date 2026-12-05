# Livestock-WGS-Resilient 1.0.0 — validated research release

Research workflow for interruption-resilient livestock WGS. GitHub Actions run #4 (5 December 2026, commit 70dc00e) passed actual synthetic genomic execution after a masking correction. The exact tested corrected module is now permanently included. Historical sources remain unchanged. The test used 508 read pairs, two known homozygous variants and one strictly callable SNP; it is not a genome-wide accuracy or full VM-loss test. Nextflow alignment and cache reuse and corrupted BAM recovery were exercised. See functional_validation/ for logs and evidence. GitHub Actions run #5 (5 December 2026, commit 1517b07) passed the permanently corrected code without a temporary masking patch. The subsequent archive update adds evidence and documentation only.

Verify: `sha256sum -c SHA256SUMS.txt`; `(cd portable && python -B -m unittest -q)`; `(cd workflow && python -B -m unittest -q test_smoke)`; `python -B portable/verify.py saved_evidence`.

The portable comparator is a reconstruction, not the authenticated original Phase72G2 source. Large normalized A/B livestock tables are excluded; saved-result checks do not independently reproduce the original experiments. See RIGHTS.md for licensing scope. Reserved Zenodo version DOI: 10.5281/zenodo.24822615 (unpublished at packaging).

Run #5: 43 s workflow duration; 508 synthetic read pairs; 1,016 canonical records identical across A/B/C; two homozygous variants recovered in all arms; one strict jointly callable SNP; no heterozygotes; Nextflow/Python concordance and corrupted BAM recovery passed. Five archived BAM SHA-256 digests independently checked against the supplied report. See functional_validation/run5_evidence.zip.
