# Public cyclic-peptide benchmark

This directory contains the frozen **516-sequence** public benchmark used in
the MARS-Turbo manuscript. These are curated head-to-tail cyclic peptides,
represented with the 20 standard amino-acid letters, with lengths **12–30**
(median 30, mean 29.14). This release copies the saved benchmark inputs
without re-curating the databases or rerunning experiments.

## Files

| File | Contents |
| --- | --- |
| `cyclicpep_public.fas` | 516 curated sequences, preserving their database-derived sequence starts. |
| `cyclicpep_public_rotated.fas` | The same records and order, with an additional random left rotation per sequence. This is the benchmark input. |
| `offsets.csv` | `seq_id,offset`: the additional left-rotation offset for each record. |
| `funnel.json` | Saved source-specific curation counts and final length statistics. |

FASTA identifiers beginning with `CP` refer to CyclicPepedia; those beginning
with `CYB` refer to CyBase. Identifiers retain the source record numbers.
Database-derived sequence starts are not a shared biological reference frame;
the offsets describe only the artificial rotations added for the benchmark.

## Sources and curation

- **CyclicPepedia:** <https://www.biosino.org/iMAC/cyclicpepedia/>, version
  V1.3.1, downloaded on 2026-11-13; downloaded files were versioned 2024.01.25.
  Its 8,751 records contributed **18** final sequences.
- **CyBase:** <https://www.cybase.org.au/>, accessed on 2026-11-13. Wild-type,
  cyclic entries in head-to-tail classes contributed **498** final sequences:
  **494 cyclotides, 2 primate peptides and 2 orbitides**.

CyclicPepedia entries were retained when their condensed notation indicated
head-to-tail cyclisation and a closure marker linked the first and last
residues. All residues had to map unambiguously to standard amino-acid letters.
Chirality prefixes, supported N-methyl/substituted residues and allo-forms
were mapped to their parent letters; unsupported residues were excluded.
This computational representation does not imply chemical equivalence.
Additional crosslinks did not exclude an otherwise head-to-tail cyclic peptide.

CyBase entries were restricted to wild-type, cyclic head-to-tail classes and
the standard uppercase amino-acid alphabet; synthetic analogues and linear
precursors were excluded. Both sources were restricted to lengths 12–30 and
deduplicated using the lexicographically smallest cyclic rotation as the key.
Record order is CyclicPepedia first, then CyBase, sorted by identifier within
each source. Raw database downloads are not included.

The length window permits the benchmark settings `q=3`, `l=4`, `P=1` even for
the shortest sequence: `q < l` and `P*l <= floor(length/3)`.

## Rotation convention and example

Offsets were generated with Python's `random.Random(42)`, taking one
`rng.randrange(len(sequence))` per record in file order. For an offset `k`,
the rotated sequence is `sequence[k:] + sequence[:k]`. All 516 saved offsets
and rotated sequences were checked against the curated FASTA before release.

After building MARS, an example command from the repository root is:

```sh
./mars -a PROT -m 0 \
  -i data/public_cyclic_peptides/cyclicpep_public_rotated.fas \
  -o public_cyclic_peptides_Q1.fasta -q 3 -l 4 -P 1 -Q 1 -T 16
```

The output contains re-framed sequences, not a final multiple alignment;
downstream MSA is a separate step. This example was not executed as part of
the data release.

## SHA-256 checksums

These identify the exact frozen inputs. From this directory, verify them with
`sha256sum cyclicpep_public.fas cyclicpep_public_rotated.fas offsets.csv funnel.json`.

```text
7c9c34aeb1798f65b382f5750b729a5b3e6752c76f9490a749dab800685d9062  cyclicpep_public.fas
d7e6216eeaf8296364db8d94ae37f4b3a90df104146309a108480951a208bffb  cyclicpep_public_rotated.fas
f2200cd3d217c07f3e279a04f68139a556a1530da1874e5a05355cc204c2c3bf  offsets.csv
7909bc99f0b18cea9104e6e9610d4551673168cd4e8c94c65d4087c68fcf222e  funnel.json
```

## Reproducing the benchmark

`scripts/` contains the benchmarking and evaluation code behind the
manuscript's public-benchmark results:

| File | Role |
| --- | --- |
| `bench_public.py` | runs MARS presets Q0–Q3 and the no-MARS baseline on the rotated input, computes all quality metrics, resumable |
| `genetic_measures.py` | AVPD (average pairwise distance) on a Clustal Omega alignment |

### Requirements

- MARS built from this repository (the manuscript's benchmarks use commit
  `7abdb90`: `./pre-install.sh && make`; documented build GCC 11.4.0 with
  `-mavx2 -mfma -g -O3 -std=c++11 -fopenmp`; `make NOAVX=1` for a scalar build).
- Clustal Omega (published results used 1.2.4) on `PATH`, or its location in
  the `CLUSTALO` environment variable.
- Python 3 with numpy (for `genetic_measures.py`); everything else is stdlib.
- The MARS binary is taken from the repository root (`mars`), from `PATH`, or
  from the `MARS_BIN` environment variable.

No absolute paths are hardcoded: tools resolve via `MARS_BIN` / `CLUSTALO` /
`PATH`, inputs default to the frozen files in this directory (override with
`BENCH_DATA`), and the thread count defaults to 16 (`BENCH_THREADS`).

### Run

From any working directory (outputs go to `./results` there, or `--out-dir`):

```
python3 <repo>/data/public_cyclic_peptides/scripts/bench_public.py --dry-run
python3 <repo>/data/public_cyclic_peptides/scripts/bench_public.py --limit 10 --only Q3 --out-dir smoke
python3 <repo>/data/public_cyclic_peptides/scripts/bench_public.py
```

Protocol: `-a PROT -m 0 -q 3 -l 4 -P 1 -T 16` plus `-Q {0,1,2,3}`; three timing
replicates per preset; one quality run per preset; baseline = Clustal Omega
directly on the rotated input. `-l 4` is forced by the shortest sequence: MARS
requires `q < l` and `P*l <= floor(length/3)` per sequence, so with length 12
and `q=3` the largest valid block length is 4 (the script computes this from
the data and refuses to run if no valid `l` exists).

Metrics: AVPD on the Clustal Omega MSA of each MARS output; direct Hamming
AVPD over equal-length pairs of the ungapped output stack (the public set has
variable lengths); rotation recovery against the curated input frame (exact
rate and circular variance of the circular errors, i.e. agreement up to one
global frame; `offsets.csv` supplies the rotation ground truth and is checked
for coverage). The manuscript's public-benchmark table reports AVPD and
Hamming; the rotation metrics are diagnostic extras of this script.

### Expected results

Expected quality values are those of the manuscript's public-benchmark table
(AVPD and Hamming per configuration); they are deterministic for a fixed build
and input. Runtimes depend on the machine and thread count (published runtimes
used 16 threads on the authors' benchmark host). A full run takes a few
minutes, dominated by the three `-Q 0` replicates.

## Attribution and usage terms

The depositor confirmed permission to publicly redistribute this curated
collection from both sources. This confirmation does not grant broader
downstream reuse rights or relicense the originating databases' content.
The repository's GPLv3 code licence does not grant additional rights in
third-party sequence data.

CyBase's source-snapshot terms permit academic research use with citation;
for other uses, contact the provider. No explicit CyclicPepedia database
licence was identified in the downloaded source snapshot. Consult the
originating providers' current terms and obtain any permissions required
for your intended use. An article's open-access licence should not be
assumed to cover its database.

Please cite the originating databases when using these sequences:

- Liu et al. (2024). *CyclicPepedia: a knowledge base of natural and synthetic
  cyclic peptides.* Briefings in Bioinformatics.
  <https://doi.org/10.1093/bib/bbae190>.
- Wang et al. (2008). *CyBase: a database of cyclic protein sequences and
  structures, with applications in protein discovery and engineering.*
  Nucleic Acids Research. <https://doi.org/10.1093/nar/gkm953>.
- Mulvenna et al. (2006). *CyBase: a database of cyclic protein sequence and
  structure.* Nucleic Acids Research. <https://doi.org/10.1093/nar/gkj005>.
