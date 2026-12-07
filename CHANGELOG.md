# Changelog

All notable changes to this project are documented in this file.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project
uses [Semantic Versioning](https://semver.org/).

## [6.4.0] - 2026-12-07

Initial public release (source code only).

### Included
- Nextflow DSL2 pipeline: Trio / Singleton modes, FASTQ or VCF start.
- SNV/indel calling (DeepVariant, GATK HaplotypeCaller, GLnexus), annotation (VEP and plugins),
  SV (Manta, DELLY, Smoove), CNV (CNVkit, GATK gCNV, ExomeDepth, ClinCNV, XHMM, SavvyCNV and a
  standalone WES read-depth caller), repeats / mobile elements, phasing, mtDNA, PGx.
- PyQt5 desktop GUI suite.
- Clinical sheet / integrated report generators.
- LICENSE (MIT), CITATION.cff, THIRD_PARTY_NOTICES.md, repository-hygiene tests (`tests/`).
