# PEXMap – Peptide Exon Mapping Tool

PEXMap (**P**eptide **EX**on **Map**per) maps peptides that have already been identified by MS/MS to the **genes, transcript isoforms, exons and exon–exon junctions** they come from.

Conventional tools usually stop at the gene or protein level. PEXMap adds an exon- and junction-level layer, using the ENACT exon nomenclature (exon unique identifiers, EUIDs), so you can see which exons and splice junctions each peptide supports and whether that evidence is shared across isoforms or specific to some of them.

**How it works, in one paragraph:** every protein-coding isoform in the reference is cut into overlapping 8-amino-acid fragments (8-mers), both within exons and across exon–exon junctions, and each 8-mer is indexed with its gene, transcript and exon/junction. Your peptides are cut into 8-mers in the same way and looked up in this index. Each peptide is assigned to the gene, transcripts and exon/junction with the most distinct matching 8-mers. A final check then confirms that the whole peptide really occurs, uninterrupted, in the assigned isoform.

---

## Contents

- [Quick start](#quick-start)
- [Installation](#installation)
- [Reference database](#reference-database)
- [Input format](#input-format)
- [Running PEXMap](#running-pexmap)
- [Output](#output)
- [Example run with expected results](#example-run-with-expected-results)
- [Building your own database](#building-your-own-database)
- [Benchmark and analysis scripts](#benchmark-and-analysis-scripts)
- [Limitations](#limitations)
- [Runtime and resources](#runtime-and-resources)
- [Troubleshooting](#troubleshooting)
- [Repository structure](#repository-structure)
- [Additional features of PEXMap](#additional-features-of-pexmap)
- [Citation](#citation) · [License](#license) · [Author](#author)

---

## Quick start

```
git clone https://github.com/deepanshicbg/PEXMap.git
cd PEXMap
mkdir data        # put the downloaded octamerDB.pkl here (see "Reference database")

# 1. peptides -> 8-mers
python scripts/generate_kmers.py --input example/example_tandem_MSpeptides.txt --output my_kmers.txt

# 2. 8-mers -> gene / transcript / exon / junction annotation
python scripts/annotate_peptides.py --kmers my_kmers.txt --database data/octamerDB.pkl --organism human --peptides example/example_tandem_MSpeptides.txt --output my_annotations.tsv
```

Then check the results against the expected numbers in [Example run with expected results](#example-run-with-expected-results).

Starting from mass spectra instead? One command runs the search and every step: see [Run everything from spectra](#run-everything-from-spectra-in-one-command).

---

## Installation

**Requirements**

- **Python ≥ 3.8**, accessible from the command line.
- **No third-party Python packages.** All scripts use only the Python standard library; `requirements.txt` documents this.
- **Operating system:** Linux, macOS or Windows (on Windows, see [Troubleshooting](#troubleshooting) for multi-line commands).
- **Memory:** the reference database (~1 GB on disk) is loaded fully into memory, so full-scale runs need a machine with ample RAM (see [Runtime and resources](#runtime-and-resources)).

**Steps**

1. Clone the repository:
   ```
   git clone https://github.com/deepanshicbg/PEXMap.git
   cd PEXMap
   ```
2. (Recommended) create an isolated environment so the Python version is fixed:
   ```
   # with conda
   conda create -n pexmap python=3.10
   conda activate pexmap

   # or with venv
   python3 -m venv pexmap_env
   source pexmap_env/bin/activate        # Windows: pexmap_env\Scripts\activate
   ```
3. Install dependencies (there are none beyond the standard library; this simply confirms the environment):
   ```
   pip install -r requirements.txt
   ```
4. Check the installation:
   ```
   python scripts/generate_kmers.py --help
   ```

---

## Reference database

The reference database (`octamerDB.pkl`) is too large for GitHub and is hosted externally. It contains the 8-mers of human protein-coding isoforms from both exons and exon–exon junctions.

| Version | Use | Link |
| ------- | --- | ---- |
| ENACT v0.5 | used in the manuscript | https://drive.google.com/uc?id=1jPU8HE6Fcwk4mAU8Fk5m7VJGLtnrrKKF |
| Latest | recommended for new analyses | https://drive.google.com/file/d/124p7-jL0uxcfmfKGvxBqu2JAOXGH2GqM/view?usp=sharing |

After downloading, create a `data` folder inside PEXMap and place the file there:

```
PEXMap/data/octamerDB.pkl
```

If you downloaded `octamerDB_latest.pkl`, either rename it to `octamerDB.pkl` or give its actual name to `--database`.

> `.pkl` files are Python pickle objects, which can run code when loaded. Only load database files from the links above or ones you built yourself with `scripts/build_database.py`.

---

## Input format

PEXMap does **not** identify peptides from spectra. Its input is a list of peptides that have **already been identified and FDR-controlled**. You can either provide such a list directly (e.g. from PeptideAtlas), or start from your search engine's PSM file and let [Step 0](#step-0--prepare-peptides-from-a-psm-file-optional) control the FDR and create the list.

- One peptide per line, uppercase one-letter amino-acid code.
- No modification symbols (e.g. `M(ox)`), charges or flanking residues.
- Remove common contaminants (keratins, trypsin, BSA, e.g. the cRAP list) **before** running PEXMap; see [Contaminants](#contaminants-and-low-coverage-mappings).
- Peptides shorter than 8 residues cannot form an 8-mer; they are counted and reported, not silently dropped.
- Starting from a PSM file instead? See [Step 0](#step-0--prepare-peptides-from-a-psm-file-optional).

Example (`input_peptides.txt`):

```
MTEYKLVVVGAG
ADLASRDE
VAVWPTMV
```

The length filter is the only filter applied by these scripts. Any other filtering (for example removal of low-complexity peptides) should be done before input.

---

## Running PEXMap

PEXMap runs in three steps. Steps 1 and 2 produce the annotation; Step 3 is a recommended check. If you start from a PSM file, first prepare the peptide list with [Step 0](#step-0--prepare-peptides-from-a-psm-file-optional), described under [Additional features of PEXMap](#additional-features-of-pexmap).

### Step 1 — Generate k-mers

```
python scripts/generate_kmers.py --input input_peptides.txt --output kmers.txt --kmer_length 8 --excluded_output excluded_short_peptides.txt
```

Splits each peptide into overlapping k-mers (default k = 8, which must match the database). Duplicate peptides are processed once. Prints a summary such as:

```
Input peptides: 3725
Excluded because shorter than 8 aa: 336
Processed unique peptides (k-mers generated): 3389
Total unique k-mers written: ...
```

### Step 2 — Annotate peptides

```
python scripts/annotate_peptides.py \
  --kmers kmers.txt \
  --database data/octamerDB.pkl \
  --organism human \
  --peptides input_peptides.txt \
  --min_coverage 0 \
  --output PEXMap_annotations.tsv
```

Writes:

| File | Contents |
| ---- | -------- |
| `PEXMap_annotations.tsv` | the annotation table (see [Output](#output)) |
| `PEXMap_annotations.tsv.unmapped.txt` | peptides with no match in the database |
| `PEXMap_annotations.tsv.below_coverage.txt` | peptides below `--min_coverage` (only when a threshold > 0 is set) |
| `PEXMap_annotations.tsv.fdr_by_coverage.tsv` | number of calls, estimated FDR and expected false calls at each coverage cut-off (see [Estimated FDR](#estimated-fdr-of-each-annotation)) |

### Step 3 — Verify each assignment (recommended)

Matching all 8-mers of a peptide does **not** guarantee that the whole peptide occurs, uninterrupted, in the assigned isoform: the 8-mers can be found in the right gene but in a different order or position. Step 3 checks each assignment by looking for the complete peptide sequence in the protein sequence of the assigned transcript(s). On the benchmark, ~0.9% of assignments failed this check at every k tested (`results/k_sensitivity_summary.txt`).

First build the transcript sequence reference once, from the same ENACT per-gene annotation files used to build the database:

```
python scripts/extract_sequences.py --input_folder organism_gene_files --output data/transcript_sequences.pkl
```

Then verify:

```
python scripts/verify_mapping.py \
  --annotations PEXMap_annotations.tsv \
  --sequences data/transcript_sequences.pkl \
  --output PEXMap_annotations_verified.tsv \
  --drop_failed
```

This adds an `Exact_match` column: `PASS`, `FAIL`, `NA` (multi_gene or no transcript call) or `No_reference_sequence`. With `--drop_failed`, `FAIL` rows are removed from the output; without it they are kept and flagged. We recommend using `--drop_failed` (or discarding `FAIL` rows) for any downstream analysis.

### Arguments

**`generate_kmers.py`**

| Argument | Description |
| -------- | ----------- |
| `--input` | input peptide file (one sequence per line) |
| `--output` | output k-mer file (`peptide<TAB>k-mer`) |
| `--kmer_length` | k-mer length (default 8; must match the database) |
| `--excluded_output` | optional file listing peptides shorter than `--kmer_length` |

**`annotate_peptides.py`**

| Argument | Description |
| -------- | ----------- |
| `--kmers` | k-mer file from Step 1 |
| `--database` | reference database (`octamerDB.pkl` or your own) |
| `--output` | output annotation table (TSV) |
| `--organism` | optional organism filter (e.g. `human`); database entries from other organisms are ignored |
| `--peptides` | optional original input file, so the summary also reports input and excluded counts |
| `--kmer_length` | k used in Step 1 (only used with `--peptides`; default 8) |
| `--min_coverage` | minimum k-mer coverage (%) for a peptide to be written to the output (default 0 = keep all) |
| `--unmapped_output` | file for unmapped peptides (default `<output>.unmapped.txt`) |

**`verify_mapping.py`**

| Argument | Description |
| -------- | ----------- |
| `--annotations` | output table from Step 2 |
| `--sequences` | transcript sequence file from `extract_sequences.py` |
| `--output` | output table with the added `Exact_match` column |
| `--drop_failed` | remove `FAIL` rows from the output instead of flagging them |

### Run everything from spectra in one command

If you have mass spectra rather than identified peptides, `run_pexmap.py` runs the whole workflow: it searches the spectra with a search engine of your choice (default: [Sage](https://github.com/lazear/sage)) and then runs Steps 0–3.

```
python scripts/run_pexmap.py \
  --spectra sample1.mzML sample2.mzML \
  --database data/octamerDB.pkl \
  --sequences data/transcript_sequences.pkl \
  --contaminants crap.fasta \
  --output my_results
```

**Choosing the search engine** (`--engine`)

| Engine | `--engine` | Install | How the FDR is controlled |
| ------ | ---------- | ------- | ------------------------- |
| [Sage](https://github.com/lazear/sage) (default) | `sage` | single program, open source | Sage's peptide-level q-values (Sage adds the decoys) |
| [Comet](https://uwpr.github.io/Comet/) | `comet` | single program, open source | Step 0 target-decoy competition on Xcorr (Comet adds the decoys) |
| [MSFragger](https://msfragger.nesvilab.org/) | `msfragger` | `MSFragger.jar` + Java; free for academic use, licence required | Step 0 target-decoy competition on the hyperscore (PEXMap adds reversed decoys to the database) |

```
# Comet
python scripts/run_pexmap.py --engine comet --spectra sample1.mzML --database data/octamerDB.pkl --sequences data/transcript_sequences.pkl --output my_results

# MSFragger
python scripts/run_pexmap.py --engine msfragger --engine_path /path/to/MSFragger.jar --java_memory 32g --spectra sample1.mzML --database data/octamerDB.pkl --sequences data/transcript_sequences.pkl --output my_results
```

For Comet and MSFragger, the parameter file is created from the engine's own default template (`comet -p`, `java -jar MSFragger.jar --config`) and only the search settings below are changed, so it matches the installed version. To use your own parameter file instead, give it with `--engine_params` (its database setting is replaced by the PEXMap search database). Comet chooses enzymes by number from its own list, so for enzymes other than trypsin, edit `comet.params` and pass it with `--engine_params`.

Engines identify different, partly overlapping sets of peptides, so report which engine and settings you used (they are saved in the output folder).

**What you need**

- Spectra in **mzML** format. Convert raw instrument files first, e.g. with ProteoWizard MSConvert (`msconvert sample.raw --mzML --filter "peakPicking true 1-"`).
- The chosen search engine installed: Sage or Comet on the PATH (or give its location with `--engine_path`), or `MSFragger.jar` given with `--engine_path` plus Java.
- The PEXMap database and the transcript sequence file (see [Step 3](#step-3--verify-each-assignment-recommended)).
- Optional but recommended: a FASTA of common contaminants (e.g. the cRAP list) for `--contaminants`.

**What it does**

1. Builds the search database from **PEXMap's own reference isoforms**, so every peptide the search can identify is also present in the PEXMap reference. Contaminants are added with the prefix `CON__`; decoys are reversed sequences with the prefix `rev_`.
2. Writes the engine's parameter file and searches the spectra.
3. Runs Step 0 (peptide-level FDR, default 1%), Step 1, Step 2 and Step 3 (failed assignments removed).

**Search settings** (defaults suit a standard tryptic human experiment; check them with whoever ran the mass spectrometer):

| Argument | Default | Meaning |
| -------- | ------- | ------- |
| `--cleave_at` / `--restrict` | `KR` / `P` | trypsin: cut after K or R, not before P |
| `--missed_cleavages` | 2 | |
| `--min_len` / `--max_len` | 7 / 50 | peptide lengths searched |
| `--static_mods` | `C:57.0215` | fixed modifications, `residue:mass` (carbamidomethyl cysteine) |
| `--variable_mods` | `M:15.9949` | variable modifications, `residue:mass` (oxidised methionine) |
| `--precursor_ppm` / `--fragment_ppm` | 10 / 20 | mass tolerances (± ppm) |
| `--fdr` | 0.01 | peptide-level FDR for Step 0 |
| `--min_coverage` | 0 | coverage threshold for Step 2 |

Experiments with other enzymes or labels (e.g. TMT) need the matching settings; wrong settings give few identifications without an error.

**Output folder**

| File | Contents |
| ---- | -------- |
| `summary.txt` | the main numbers from every step |
| `annotations_verified.tsv` | **main result**: verified gene / transcript / exon / junction assignments |
| `annotations.tsv`, `annotations.tsv.unmapped.txt` | Step 2 output and unmapped peptides |
| `peptides.txt`, `peptides.txt.table.tsv` | FDR-controlled peptides and per-peptide details |
| `<engine>/` | the search engine's results (`results.sage.tsv`, or `.pin` files combined into `combined.pin`) and its parameter file |
| `search_database.fasta` | the exact database searched, for reporting |
| `run_pexmap.log` | all messages |

Useful options: `--dry_run` prepares the database and parameters and prints every command without running the search; `--search_results` reruns the PEXMap steps on an existing search (`results.sage.tsv` for Sage, a `.pin` file for Comet or MSFragger) without searching again.

---

## Output

### Columns of the annotation table

| Column | Description |
| ------ | ----------- |
| `Experimental_MS_peptide` | input peptide |
| `Gene_id` | gene with the most distinct supporting k-mers; for `multi_gene`, all tied gene IDs separated by `;` |
| `Feature_type` | `exon`, `junction` (exon–exon junction), `exon+junction` (best exon and best junction equally supported), `multi_gene` (tie between genes, so no exon/transcript call is made) or `NA` (no exon/junction evidence) |
| `Features` | EUID(s) of the supporting exon(s), or junction(s) written as `EUID1,EUID2`; several features separated by `;` |
| `Transcripts` | transcript(s) of the selected gene with the most distinct supporting k-mers; separated by `;` |
| `Kmer_hits` | number of distinct k-mers supporting the selected (or tied) gene |
| `Total_unique_kmers` | number of unique k-mers in the peptide |
| `Matched_kmers` | number of those k-mers found in the database |
| `Coverage_percent` | `Matched_kmers / Total_unique_kmers × 100` |
| `Estimated_FDR_percent` | estimated FDR (%) of calls with the same or higher coverage; `NA` for `multi_gene` (see [Estimated FDR](#estimated-fdr-of-each-annotation)) |

### Example rows (from `example/example_output.tsv`)

| Experimental_MS_peptide | Gene_id | Feature_type | Features | Transcripts | Kmer_hits | Total_unique_kmers | Matched_kmers | Coverage_percent |
|---|---|---|---|---|---|---|---|---|
| AGSYGAQPVVQTQLNSYGAQA | 10432 | exon | T.1.A.2.0.0 | NP_006319.1 | 14 | 14 | 14 | 100.0 |
| CLGVHCDFHQGLLSFYNAR | 79187 | junction | T.1.F.11.0.0,T.1.G.12.0.0 | NP_077309.1 | 12 | 12 | 12 | 100.0 |
| INNPMFRFLFENQTPAHVYYR | 23350 | exon+junction | T.1.G.16.0.0;T.1.G.15.0.0,T.1.G.16.0.0;T.2.G.15.0.0,T.1.G.16.0.0 | NP_001073884.1;NP_001307148.1;NP_001307149.1;NP_001307151.1 | 14 | 14 | 14 | 100.0 |
| IGKAKTKENRQSIINPDWNFEKM | 474170;4905 | multi_gene | | | 16 | 16 | 16 | 100.0 |
| GQSEADSDKNATILELR | 1832 | exon | T.1.F.23.0.0 | NP_004406.2 | 8 | 10 | 8 | 80.0 |

The `Estimated_FDR_percent` column is not shown in these example rows.

### How to read the results

- **Coverage** tells you how many of the peptide's 8-mers are in the database. **100% coverage alone is not proof that the peptide occurs in the assigned isoform**: all 8-mers can be present without the full peptide being present uninterrupted. Treat an assignment as confirmed only after it passes Step 3 (`Exact_match = PASS`).
- **Coverage below 100%** (e.g. *GQSEADSDKNATILELR*, 80%) means some 8-mers are missing from the database. Possible reasons: the reference lacks that sequence, a sequence variant, or a contaminant. Use `--min_coverage` to exclude such peptides.
- **`junction`** (e.g. *CLGVHCDFHQGLLSFYNAR*): the peptide spans an exon–exon boundary, which can distinguish isoforms that share exons but join them differently. A junction call supported by only one or two k-mers rests on very few residues crossing the boundary; check `Kmer_hits` and Step 3 before relying on it.
- **`exon+junction`** (e.g. *INNPMFRFLFENQTPAHVYYR*): the best exon and the best junction are equally supported, so both are reported instead of choosing one arbitrarily.
- **`multi_gene`** (e.g. *IGKAKTKENRQSIINPDWNFEKM*): two or more genes are equally supported, so all are listed and no exon or transcript call is made.
- An exon-mapped peptide may be **specific to one transcript** or **shared by several isoforms** of the gene; the `Transcripts` column shows which.

### Summary printed at the end of Step 2

- **Input / QC summary:** input peptides and those excluded as too short (with `--peptides`), peptides processed, and how many were **annotated**, **below the coverage threshold** or **unmapped**. These always add up to the number processed, so no peptide disappears without being reported.
- **Coverage summary:** peptides with 100%, ≥ 80%, ≥ 50%, ≥ 30% and < 30% coverage.
- **Feature summary:** annotated peptides mapped to exons, to junctions, and tied between genes (`exon+junction` ties are counted under both exons and junctions).
- **FDR table:** where the per-coverage FDR table (`<output>.fdr_by_coverage.tsv`) was written.

### Estimated FDR of each annotation

The column `Estimated_FDR_percent` gives the estimated false discovery rate (in %) of PEXMap calls with the same or higher coverage as the peptide (coverage rounded down to 10% steps). Junction calls use the exonjunctionDB values; all other single-gene calls use the octamerDB values; `multi_gene` calls get `NA`.

The values come from shuffled-peptide decoys (100 runs; Table S4(B) of the paper) on the human ENACT databases with k = 8. For other databases or values of k they are only a rough guide.

| Coverage | octamerDB FDR (%) | exonjunctionDB FDR (%) |
|---|---|---|
| > 0% | 2.41 | 0.26 |
| ≥ 10% | 0.93 | 0.065 |
| ≥ 20% | 0.29 | 0.017 |
| ≥ 30% | 0.097 | 0.0065 |
| ≥ 40% | 0.044 | 0.0036 |
| ≥ 50% | 0.033 | 0.0039 |
| ≥ 60% | 0.0090 | 0.0011 |
| ≥ 70% | 0.0055 | 0.0010 |
| ≥ 80% | 0.0050 | 0.0014 |
| ≥ 90% | 0.0048 | 0.0018 |

PEXMap also writes `<output>.fdr_by_coverage.tsv`, a table with, for each coverage cut-off, the number of your octamerDB and exonjunctionDB calls at or above it, their estimated FDR and the expected number of false calls (calls × FDR). Use it to choose a coverage cut-off for your own data.

To keep only calls below a chosen FDR, either filter on this column or use `--min_coverage` (e.g. `--min_coverage 30` keeps calls with an estimated FDR below 0.1%).

### Contaminants and low-coverage mappings

Contaminant peptides (e.g. keratins, trypsin, BSA) can partly match human proteins and appear as low-coverage mappings, i.e. potential false positives. Remove contaminants before running PEXMap, and use `--min_coverage` and Step 3 to control the rest.

**Choosing `--min_coverage`:** 100 gives the most conservative annotation; 80 also keeps peptides with a few missing 8-mers. The default (0) keeps everything so that you can apply your own cut-off later.

---

## Example run with expected results

The `example/` folder contains:

| File | Description |
| ---- | ----------- |
| `example_tandem_MSpeptides.txt` | 1,000 human MS/MS peptides (input) |
| `example_kmers.txt` | the k-mers Step 1 produces from them (for comparison) |
| `example_output.tsv` | the expected Step 2 output |

**Step 1**

```
python scripts/generate_kmers.py --input example/example_tandem_MSpeptides.txt --output example/my_kmers.txt --kmer_length 8
```

Expected summary:

```
Input peptides: 1000
Excluded because shorter than 8 aa: 0
Processed unique peptides (k-mers generated): 1000
Total unique k-mers written: 9946
```

**Step 2**

```
python scripts/annotate_peptides.py --kmers example/my_kmers.txt --database data/octamerDB.pkl --organism human --peptides example/example_tandem_MSpeptides.txt --output example/my_annotations.tsv
```

Expected summary (compare `example/my_annotations.tsv` with `example/example_output.tsv`):

```
Total peptides processed: 1000
  Annotated: 1000
  Unmapped (no database match): 0

Coverage = 100% : 990
100% > Coverage > = 80% : 5
80% > Coverage > = 50% : 4
50% > Coverage > = 30% : 1
coverage < 30% : 0

Peptides mapped to exons: 884
Peptides mapped to junctions: 128
Peptides with tied (multi_gene) gene-level calls: 3
```

Feature types in the output: 869 `exon`, 113 `junction`, 15 `exon+junction`, 3 `multi_gene`. Small differences are expected between database versions.

---

## Building your own database

If you have ENACT-format transcript–exon annotation files for an organism (one file per gene, listing each transcript's exons with their EUIDs and amino-acid sequences), you can build your own database:

```
python scripts/build_database.py --input_folder organism_gene_files --kmer 8 --organism human --output kmerDB.pkl
```

The database indexes every k-mer from within exons and across consecutive exon–exon junctions, each with its gene ID, transcript IDs and exon or junction ID. Use it with `--database kmerDB.pkl` in Step 2, and build the matching sequence file for Step 3 with `extract_sequences.py` from the same folder.

---

## Benchmark and analysis scripts

These scripts reproduce the benchmarks reported in the manuscript. They are not needed for routine use.

| Script | Purpose |
| ------ | ------- |
| `substring_search.py` | maps peptides by direct exact substring search of every transcript sequence (no k-mers), as a reference method for accuracy and runtime comparison |
| `simulate_peptides.py` | creates synthetic tryptic peptides of known origin from the reference sequences, to measure gene- and transcript-level precision |
| `reference_composition.py` | reports what fraction of the database comes from curated RefSeq entries (`NP_`) versus computationally predicted models (`XP_`), and how many peptides involve predicted models |

Results included in `results/`:

- `k_sensitivity_summary.txt`: database size, coverage, feature calls and Step 3 failure rate for k = 6–12.
- `reference_composition.tsv`: curated vs predicted accessions in the database and their involvement in the example peptides.

---

## Limitations

Please keep these in mind when interpreting PEXMap results:

- **Annotated features only.** PEXMap can only report exons and junctions that exist in its reference. It does not discover novel exons, junctions or variant peptides; a peptide from an unannotated junction will be unmapped or mapped to the closest annotated feature.
- **Predicted models in the reference.** The reference includes computationally predicted RefSeq models (`XP_`) as well as curated ones (`NP_`). A peptide specific to one curated isoform can appear shared because a predicted model contains the same sequence (see `reference_composition.py`).
- **Isoleucine and leucine are treated as different amino acids**, although mass spectrometry generally cannot tell them apart. Claims that a peptide is unique to one exon or isoform should take this into account.
- **No modifications.** Post-translational modifications and N-terminal methionine removal are not modelled; input peptides must be plain sequences.
- **Very short exons.** Junction k-mers are built only between consecutive exons. Where an internal exon is shorter than k − 1 residues (≤ 6 aa for k = 8), k-mers spanning three exons are not built.
- **Use Step 3.** k-mer matching alone produces a small fraction (~0.9% on the benchmark) of assignments where the full peptide is not actually present in the assigned isoform.

---

## Runtime and resources

| Task | Approximate runtime |
| ---- | ------------------- |
| Example dataset (1,000 peptides), Steps 1–3 | ~2–3 min, mostly spent loading the database |
| Complete human PeptideAtlas build (Step 2) | ~30 min |

Runtime is dominated by loading the ~1 GB database into memory; the lookup itself scales linearly with the number of peptides. Full-scale runs need enough RAM to hold the database (several times its size on disk). Timings depend on hardware.

---

## Troubleshooting

| Problem | Cause / solution |
| ------- | ---------------- |
| `FileNotFoundError: data/octamerDB.pkl` | The database is not part of the repository. Download it (see [Reference database](#reference-database)) into `data/`, or give its full path to `--database`. |
| `MemoryError`, or the process is killed while loading the database | Not enough RAM. Use a machine with more memory, close other programs, or build a smaller organism-specific database with `build_database.py`. |
| `_pickle.UnpicklingError` / `EOFError` when loading | The download is incomplete or corrupted (Google Drive sometimes saves an HTML page instead). Download again and check the size (~1 GB). |
| `Total peptides processed: 0` | The k-mer file is empty or not in `peptide<TAB>k-mer` format. Check that Step 1 ran on a file with one peptide per line. |
| Many peptides excluded as shorter than 8 aa | Expected: they cannot form an 8-mer. Use `--excluded_output` to see them. |
| Many unmapped peptides | Check that the database matches your organism and `--organism`, that sequences are uppercase without modification symbols, and that `--kmer_length` matches the database. |
| Many low-coverage mappings | Often contaminants or sequence variants; remove contaminants beforehand and/or set `--min_coverage`. |
| Multi-line commands fail on Windows | The `\` line breaks are for Linux/macOS. On Windows, write the command on one line, or end lines with `^` (Command Prompt) or `` ` `` (PowerShell). |
| `python: command not found` | Use `python3`, or activate the environment created during installation. |

---

## Repository structure

```
PEXMap
├── scripts
│   ├── run_pexmap.py                 # spectra -> search (Sage/Comet/MSFragger) -> Steps 0-3
│   ├── prepare_peptides.py           # Step 0 (optional): PSM file -> FDR-controlled peptides
│   ├── generate_kmers.py             # Step 1: peptides -> k-mers
│   ├── annotate_peptides.py          # Step 2: k-mer annotation and QC summary
│   ├── extract_sequences.py          # builds transcript sequences for Step 3
│   ├── verify_mapping.py             # Step 3: exact-substring verification
│   ├── build_database.py             # build your own k-mer database
│   ├── substring_search.py           # benchmark: direct exact substring search
│   ├── simulate_peptides.py          # benchmark: synthetic peptides of known origin
│   └── reference_composition.py      # curated (NP_) vs predicted (XP_) composition
├── example
│   ├── example_tandem_MSpeptides.txt
│   ├── example_kmers.txt
│   └── example_output.tsv
├── results
│   ├── k_sensitivity_summary.txt
│   └── reference_composition.tsv
├── data                              # not in the repository; put octamerDB.pkl here
├── README.md
├── requirements.txt
├── LICENSE
└── .gitignore
```

---

## Additional features of PEXMap

### Step 0 — Prepare peptides from a PSM file (optional)

```
python scripts/prepare_peptides.py --input msms.txt --output input_peptides.txt --fdr 0.01
```

Reads peptide-spectrum matches (PSMs), controls the **peptide-level FDR**, removes decoys and contaminants, converts modified peptides to plain sequences (e.g. `_M(Oxidation (M))PEPTIDE_` or `K.PEPT[+79.97]IDE.R` → `MPEPTIDE`, `PEPTIDE`), and writes one peptide per line for Step 1.

| Input | Format name | How FDR is controlled |
| ----- | ----------- | --------------------- |
| Sage `results.sage.tsv` | `sage` | the peptide-level q-values (`peptide_q`) reported by Sage |
| MaxQuant `msms.txt` / `evidence.txt` | `maxquant` | target-decoy competition on `Score`, decoys from `Reverse` |
| Percolator input (`.pin`) | `pin` | target-decoy competition on the score given with `--score_col`, decoys from `Label` |
| Percolator or mokapot results | `percolator` | the q-values in the file |
| FragPipe `psm.tsv` / `peptide.tsv` | `fragpipe` | none: the file is already FDR-filtered by FragPipe; FDR is not re-estimated |
| Any other table (tab or comma) | `generic` | give `--peptide_col` and `--score_col` (target-decoy) or `--qvalue_col` |

The format is detected from the column names; use `--format` to set it explicitly.

**Starting from raw mass spectra?** Use [`run_pexmap.py`](#run-everything-from-spectra-in-one-command), which runs the search for you.

**How the FDR is estimated (target-decoy competition):** PSMs are grouped by their plain peptide sequence, and each peptide is represented by its best-scoring PSM. Peptides are ranked by score, and at each score threshold FDR = (decoy peptides + 1) / target peptides. Each peptide's q-value is the lowest FDR at which it would be accepted; peptides with q-value ≤ `--fdr` are kept. The search must have included decoy sequences (e.g. reversed proteins) for this to work.

Main options:

| Argument | Description |
| -------- | ----------- |
| `--input` / `--output` | PSM file / peptide list for Step 1 |
| `--format` | `auto` (default), `maxquant`, `pin`, `percolator`, `fragpipe` or `generic` |
| `--fdr` | peptide-level FDR threshold (default 0.01 = 1%) |
| `--peptide_col`, `--score_col`, `--qvalue_col`, `--protein_col`, `--decoy_col` | column names, for `generic` files or to override the defaults |
| `--lower_is_better` | lower scores are better (e.g. e-values) |
| `--decoy_prefix` | protein prefixes marking decoys (default `REV__,rev_,DECOY_,decoy_,XXX_`) |
| `--contaminant_prefix` | protein prefixes marking contaminants (default `CON__,contam_,Cont_,CONT_`) |
| `--assume_filtered` | accept a file that is already FDR-filtered and has no decoys or q-values |

Writes the peptide list, `<output>.table.tsv` (every target peptide with its q-value, number of PSMs, proteins and whether it was kept) and `<output>.summary.txt`. Contaminants are removed after FDR estimation, so they still count as targets when the FDR is calculated.

Notes:

- The FDR is controlled at the **peptide** level. It does not by itself give an error rate for exon-, junction- or isoform-level conclusions drawn later.
- For Percolator or mokapot, use the **peptide-level** results file (`--results-peptides`, `mokapot.peptides.txt`). If a PSM-level file is given, each peptide takes its best PSM q-value and the summary says so.
- Peptides containing non-standard residues (B, J, O, U, X, Z) are removed, because they cannot match the reference.

---

## Citation

If you use PEXMap, please cite:

Awasthi D, *et al.* PEXMap: A proteogenomic method for exon and isoform level mapping of mass spectrometry derived peptides. *bioRxiv* (2026). https://doi.org/10.64898/2026.04.29.721330

PEXMap uses the ENACT exon nomenclature: Verma P, *et al.* Exon Nomenclature And Classification of Transcripts (ENACT) provides a systematic framework to annotate exon attributes. *Genome Research* 35(6):1440–1455 (2025). https://doi.org/10.1101/gr.279878.124

## License

PEXMap is released under the MIT License; see [LICENSE](LICENSE).

## Author

Deepanshi Awasthi, Computational Biology Group, Indian Institute of Science Education and Research (IISER) Mohali, India
