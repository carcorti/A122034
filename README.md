# OEIS A122034 — Computational Extension to 34,958 Terms

This repository contains code, data, verification scripts, and an accompanying paper for a computational extension of OEIS sequence A122034.

## Sequence

OEIS A122034 consists of the primes `p` admitting exactly five representations of the form

```text
p = a^2 + b^3
```

with positive integers `a,b`.

## Main results

The computation extends the sequence from 22 previously known terms to a verified table of 34,958 terms covering every prime

```text
p <= 10^15
```

Main values documented in the paper:

```text
a(22)    = 184799233
a(23)    = 194460281
a(34958) = 999900907167457
```

## Repository layout

```text
.
├── data/
│   ├── a122034.txt
│   ├── A122034_v8_1_10^15_merged_tsv.zip
│   ├── b122034.txt
│   └── segment_manifest.tsv
├── paper/
│   ├── A122034_v10.pdf
│   └── A122034_v10.tex
├── src/
│   ├── A122034.c
│   └── Makefile
├── verify/
│   ├── check_a122034.sh
│   ├── check_b122034.sh
│   ├── README_verify.txt
│   ├── verify_b122034.gp
│   └── verify_calls.gp
├── LICENSE
├── PARI_BUILD.txt
├── SHA256SUMS
├── README.md
├── CITATION.cff
└── .gitignore
```

## Data files

- `data/a122034.txt` — OEIS a-file with all five witness pairs per term (34,958 rows, 12 columns)
- `data/b122034.txt` — OEIS b-file (34,958 rows, 2 columns)
- `data/segment_manifest.tsv` — index of the 310 campaign segments
- `data/A122034_v8_1_10^15_merged_tsv.zip` — merged campaign output (compressed); contains the full sorted TSV of all 310 segments

The OEIS-format b-file is:

```text
data/b122034.txt
```

## Computational method

The computation uses a segmented pair-enumeration algorithm for values of `a^2 + b^3`, with:

- residue filtering modulo `30030`;
- radix sorting of surviving pair-sums;
- detection of runs of multiplicity exactly five;
- deterministic Miller--Rabin primality certification;
- C17 implementation with OpenMP parallelization;
- adaptive segment sizing and a RAM guard.

## Hardware and software environment

Main computation environment:

- AMD Ryzen 9 7940HS;
- 64 GiB RAM;
- Linux;
- GCC with OpenMP support;
- PARI/GP for independent verification and validation scripts.

## Validation

The repository includes verification material in `verify/`, including shell scripts and PARI/GP scripts.

Validation covers:

- independent verification of the reported terms;
- reconstruction checks using PARI/GP;
- verification that reported primes have exactly five representations;
- consistency checks for the data files.

## Build

From the repository root:

```bash
cd src
make
```

## Verification

See:

```text
verify/README_verify.txt
```

and the scripts in `verify/`.

## Checksums

Checksums are provided in:

```text
SHA256SUMS
```

Use them to verify the byte-level contents of the published files.

## Paper

The current paper files are:

```text
paper/A122034_v10.tex
paper/A122034_v10.pdf
```

## Availability of code and data

The code, data files, verification scripts, checksum file, and paper source are included in this repository.

After Zenodo archival, the DOI should be added here, to `CITATION.cff`, and to the paper source if appropriate.

## License

See `LICENSE`.

## Citation

Please cite the accompanying paper and the archived repository release.

Before Zenodo archival, cite the GitHub release tag. After Zenodo archival, cite the Zenodo DOI.

A machine-readable citation file is provided in `CITATION.cff`.
