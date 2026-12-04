# Livestock-WGS-Resilient 1.0.0 — code release candidate
Research companion to the GigaScience Technical Note, Resource-aware and interruption-resilient whole-genome analysis of livestock in ephemeral cloud computing environments.

Authors: Mohan Mondal and Adamou Akourki.

## Scope
- `portable`: dataset-specific reconstructed comparator, not authenticated original Phase72G2 source.
- `historical_sources`: preserved Python and Nextflow snapshots; not an integrated executable workflow.
- `workflow`: later assembly of historical modules; smoke-tested, not established as end-to-end validated.
- `saved_evidence`: saved numerical comparison results and ten window checkpoints, not a complete restart directory.
- `validate_release.py`: optional synthetic integration script, not evidence of genotype concordance.

## Local checks (Linux)
```sh
python -m pip install -r requirements-review.txt
sha256sum -c SHA256SUMS.txt
(cd portable && python -B -m unittest -q)
python -B portable/verify.py saved_evidence
(cd workflow && python -B -m unittest -q test_smoke)
```
These checks do not rerun the original genomic experiments. Do not use Python -O. Full-input comparison requires separately supplied normalized A/B tables; C was represented by B based on historical matching fingerprints. No full VM-loss test or independent external deployment is claimed.

See RIGHTS.md before publication. DOI and RRID not yet assigned.
