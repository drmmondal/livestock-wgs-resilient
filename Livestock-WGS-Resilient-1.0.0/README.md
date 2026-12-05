# Livestock-WGS-Resilient 1.0.0 — corrected release candidate

Research workflow for interruption-resilient livestock WGS. GitHub Actions run #4 (5 December 2026, commit 70dc00e) passed actual synthetic genomic execution after a masking correction. The exact tested corrected module is now permanently included. Historical sources remain unchanged. The test used 508 read pairs, two known homozygous variants and one strictly callable SNP; it is not a genome-wide accuracy or full VM-loss test. Nextflow alignment and cache reuse and corrupted BAM recovery were exercised. See functional_validation/ for logs and evidence. The final packaged layout has not yet been rerun on GitHub.

Verify: `sha256sum -c SHA256SUMS.txt`; `(cd portable && python -B -m unittest -q)`; `(cd workflow && python -B -m unittest -q test_smoke)`; `python -B portable/verify.py saved_evidence`.

The portable comparator is a reconstruction, not the authenticated original Phase72G2 source. Large normalized A/B livestock tables are excluded; saved-result checks do not independently reproduce the original experiments. See RIGHTS.md for licensing scope. Reserved Zenodo version DOI: 10.5281/zenodo.24822615 (unpublished at packaging).
