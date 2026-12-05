# Livestock-WGS-Resilient

## Resource-aware and interruption-resilient whole-genome analysis of livestock in ephemeral cloud computing environments

**Version:** 1.0.0 (Validated research software)

## Overview

Livestock-WGS-Resilient is a research software framework designed to support resource-aware, checkpoint-enabled and interruption-resilient whole-genome sequencing analysis in ephemeral and resource-constrained computing environments.

The framework integrates checkpoint management, workflow recovery, semantic quality control, genomic concordance assessment and computational provenance preservation, with livestock whole-genome sequencing as a research application.

## Key features

- Resource-aware whole-genome analysis
- Checkpoint-based execution and interruption recovery
- SHA-256-based integrity verification
- Detection and recovery of corrupted BAM files
- Fixed-partition reproducibility assessment
- Genomic variant concordance assessment
- Python and Nextflow workflow implementations
- Support for resource-constrained computing environments
- Preservation of computational provenance

## Software and documentation

The versioned software package is available at:

[Livestock-WGS-Resilient-1.0.0](./Livestock-WGS-Resilient-1.0.0/)

The package includes source code, historical workflow implementations, environment specifications, software tests, validation evidence, execution documentation and SHA-256 integrity manifests.

## Functional validation

GitHub Actions functional validation was successfully completed on 5 December 2026.

The permanently corrected software passed Run 5 (commit 1517b07) without requiring a temporary masking correction.

| Validation component | Result |
| --- | --- |
| GitHub Actions Run 5 | PASS |
| Workflow duration | 43 seconds |
| Synthetic paired-end reads | 508 pairs |
| Canonical alignment records | 1,016 |
| Continuous, partitioned and resumed alignment concordance | 100% |
| Known homozygous variants recovered | 2/2 |
| Strict jointly callable SNP concordance | 1/1 |
| Python–Nextflow alignment concordance | PASS |
| Nextflow cache reuse | PASS |
| Corrupted BAM recovery | PASS |
| Comparator unit tests | 9/9 PASS |
| Workflow smoke tests | 4/4 PASS |
| Saved numerical comparisons | 66/66 PASS |

Validation logs, reports and archived evidence are available in the [functional validation directory](./Livestock-WGS-Resilient-1.0.0/functional_validation/).

## Reproducibility and verification

Run the following commands from the versioned software directory in a compatible Linux environment:

```bash
python -m pip install -r requirements-review.txt
sha256sum -c SHA256SUMS.txt
(cd portable && python -B -m unittest -q)
(cd workflow && python -B -m unittest -q test_smoke)
python -B portable/verify.py saved_evidence
```

Consult the packaged README and environment specifications before executing the genomic workflows.

## Scope and limitations

The functional validation establishes successful execution of the tested software components under controlled synthetic conditions.

It does not establish genome-wide variant-calling accuracy, independent replication of all original livestock genomic experiments, heterozygous variant accuracy or recovery following complete virtual-machine loss.

The portable concordance comparator is a reconstructed implementation rather than the authenticated original Phase72G2 source. Historical workflow implementations are preserved separately.

Saved numerical verification establishes consistency with archived computational evidence and should not be interpreted as independent experimental replication.

## Authors

**Mohan Mondal**

Animal Physiology & Reproduction Laboratory, ICAR–National Dairy Research Institute, Eastern Regional Station, A-12 Block, Kalyani–741235, West Bengal, India.

**Adamou Akourki**

Département des Sciences et Techniques d’Elevage, Faculté d’Agronomie et des Sciences de l’Environnement, Université Dan Dicko Dankoulodo de Maradi, BP 465, Maradi, Niger.

## Correspondence

Mohan Mondal

- drmmondal@gmail.com
- Mohan.Mondal@icar.org.in

## Associated manuscript

Mondal M, Akourki A. Resource-aware and interruption-resilient whole-genome analysis of livestock in ephemeral cloud computing environments.

Research manuscript prepared for submission to GigaScience.

## Licensing

Eligible original software is licensed under the MIT License.

Eligible original documentation and research materials are licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0).

Third-party materials remain subject to their applicable licensing and redistribution conditions.

See the packaged LICENSE and RIGHTS.md files for details.

## Data availability

Original sequencing data are available through their respective public sequencing repositories, subject to applicable usage conditions.

Large normalized livestock genomic input tables are not included in this software distribution. Saved numerical results and synthetic functional validation evidence are included.

## Citation and persistent identifiers

**Software:** Livestock-WGS-Resilient, version 1.0.0.

**Authors:** Mohan Mondal and Adamou Akourki.

**Year:** 2026.

**Reserved Zenodo version DOI:** 10.5281/zenodo.24822615

**Reserved Zenodo concept DOI:** 10.5281/zenodo.24822614

The Zenodo identifiers remain reserved pending publication of the archival record.

**Research Resource Identifier (RRID):** Pending registration.

## Repository status

Functional validation completed. Official versioned release and archival deposition are being finalized.
