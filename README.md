# Synthetic ASO Tag

**Hansen Zhang · SUSTech-BIO · iGEM 2026**

Can a synthetic RNA tag give an antisense oligonucleotide (ASO) a target that rarely resembles human RNA? This project compares two tag core lengths against human mature transcripts and a pre-mRNA proxy derived from sense-oriented gene spans.

## What changed with two extra bases?

Across two equally sized cohorts, **398 of 2,000** 22 nt cores passed the sequence screen, compared with **14 of 2,000** 20 nt cores. Both cohorts used GENCODE 50 and GRCh38.p14. The screen rejected cores with a match within edit distance two in either reference.

| Stage | 20 nt | 22 nt |
| --- | ---: | ---: |
| Generated | 2,000 | 2,000 |
| Passed sequence quality checks | 1,554 | 1,534 |
| Passed both reference screens | 14 | 398 |
| Pass rate among all generated cores | 0.70% | 19.90% |
| No full-length match within three edits | 0 | 57 |
| No match within three edits including terminal trims | 0 | 1 |

The last two rows show how strongly the definition of a near match affects the result. Only one 22 nt core survived the stricter test. These data support prioritizing 22 nt for sequence distinctness in this comparison. They do not establish knockdown efficacy, accessibility in a specific construct or biological safety.

[Study design](design_v2/docs/DESIGN.md) · [Comparison statistics](results/comparison_statistics.tsv) · [Reference attrition](results/reference_stage_attrition.tsv) · [GC strata](results/GC_stratified_comparison.tsv)

## Explore the implementation

- [Core pipeline](src/core_pipeline.py) handles candidate generation, filtering and ranking.
- [C++ search](src/exhaustive_endpoints.cpp) complements the Bowtie substitution screen with gapped matching.
- [Length comparison](design_v2/src/v2_pipeline.py) runs both cohorts under the [same configuration](design_v2/config/comparison.json).
- [Locus analysis](design_v2/src/v2_loci.py) summarizes matches by genomic location.

## Run the tests

Use Python 3.13, a C++17 compiler and Bowtie 1.3.1. Place the extracted Bowtie distribution in `environment/bowtie-1.3.1/` with its executables directly inside. Run from the repository root in a fresh checkout. The fixture scripts regenerate local test data and indexes.

```sh
python3.13 -m venv environment/venv
source environment/venv/bin/activate
python -m pip install -r requirements.txt
c++ -O3 -std=c++17 src/exhaustive_endpoints.cpp -o environment/exhaustive_endpoints
python src/make_validation_fixture.py
python src/make_core_fixture.py
python -m pytest -q tests design_v2/tests
```

The tests use artificial fixtures. The summary tables come from the original human reference run. A full rerun requires separate reference downloads, indexes and environment checks. This source snapshot excludes reference genomes, raw alignments, local binaries and wet-lab records.
