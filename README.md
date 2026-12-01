# CjejuniTyper

**CjejuniTyper** is a bioinformatics pipeline for multi-layer genotypic characterisation of *Campylobacter jejuni* genome assemblies.

It performs in silico Penner HS capsular serotyping, LOS class typing, MLST typing, virulence factor detection, AMR detection, assembly QC, and GBS risk prediction from whole-genome sequencing assemblies.

---

## 🔬 Overview

CjejuniTyper first performs Mash-based species confirmation to distinguish *C. jejuni* from  *C. coli*, and then analyses confirmed *C. jejuni* assemblies using BLAST-based marker detection, full-locus HS typing, in silico PCR confirmation, and rule-based interpretation.

The pipeline is intended for reproducible genomic characterisation of *Campylobacter jejuni* from draft genome assemblies and can be integrated into surveillance workflows.

---

## ⚙️ Features

* Mash-based species confirmation of *C. jejuni* and *C. coli* before downstream typing
* Penner HS capsular serotyping
* Two-step HS typing:

  * specific marker BLAST
  * full-locus BLAST fallback
* Subtype bracketing for selected HS complexes
* LOS class typing using best-hit BLAST logic
* MLST typing using the 7-gene *Campylobacter* scheme
* Virulence factor detection
* `cstII` allele typing
* GBS risk prediction based on LOS/HS markers and ganglioside mimic status
* MEOP, T4SS, CDT, capsule and LOS-core status reporting
* AMR detection using AMRFinder Plus
* Assembly QC: genome size, GC content and contig count
* Resume mode
* Parallel processing
* Optional skip flags for species confirmation, HS, QC, MLST, LOS, VF and AMR modules

---

## ⚙️ Requirements

* Linux-based operating system
* Bash
* Conda or Mamba
* Python 3
* BLAST
* AMRFinder Plus
* Exonerate / ipcress
* SeqKit
* Mash
* CjejuniTyper requires Bash and should be executed using **`bash CjejuniTyper.sh`**. Execution with **`sh CjejuniTyper.sh`** is not supported**!**

The automatic installer creates a conda/mamba environment named:

```bash
cjejuni_typer
```

---

## 🚀 Installation and setup

Clone the repository:

```bash
git clone https://github.com/Gagi1993/CjejuniTyper
cd CjejuniTyper/
```

For private repositories, GitHub may ask for your username and a personal access token when cloning.

Check help:

```bash
bash CjejuniTyper.sh -h
```

Install the conda/mamba environment:

```bash
bash CjejuniTyper.sh -I
```

Activate the conda/mamba environment:

```bash
conda activate cjejuni_typer
```

After installation, update the AMRFinder database:

```bash
bash CjejuniTyper.sh -amrfinder_db
```

Run the pipeline on example data:

```bash
bash CjejuniTyper.sh -i example_data/ -o results/
```

### Update installed environment

```bash
bash CjejuniTyper.sh -U
```

---

## 🧬 Database setup

CjejuniTyper expects the required typing databases to be available in the `databases/` folder.

The installer command:

```bash
bash CjejuniTyper.sh -I
```

installs software dependencies only. It does **not** create the HS, LOS, VF or MLST typing databases. **But databases are currently setup with git clone command.**

Default database paths used by the script:

```text
databases/species/campylobacter_ref.msh
databases/new_hs_db/blast
databases/hs_specific_aa_per_hs/hs/hs_aa
databases/hs_blast_aa
databases/los_db_new
databases/los_db_specific_markers/LOS_B_windows/LOS_B_WINDOWS_DB
databases/vfdb_new
databases/vfdb/orf11/orf11_db
databases/mlst/
databases/primers.txt
```

The Mash reference sketch contains *C. jejuni* and *C. coli* reference genomes and is used for species confirmation before downstream typing.
No separate `HS2/`, `HS6/` or `HS53/` BLAST database folders are required. HS2, HS6/7 and HS53 are handled through the main HS full-locus database.

---

## 🔧 Building BLAST databases

If only FASTA files are provided, build BLAST databases before running the pipeline.
**Databases are currently setup with git clone command, execute this only if FASTA references are alone**

### HS full-locus database

```bash
makeblastdb \
  -in databases/new_hs_db/blast/new_with_more.fasta \
  -dbtype nucl \
  -out databases/new_hs_db/blast/hs_db_new
```

### HS specific marker database

```bash
makeblastdb \
  -in databases/hs_specific_aa_per_hs/hs/HS_aa.fasta \
  -dbtype nucl \
  -out databases/hs_specific_aa_per_hs/hs/hs_aa
```

### HS amino-acid databases for HS8/HS17 bracketing

```bash
makeblastdb \
  -in databases/hs_blast_aa/HS8/HS8.fasta \
  -dbtype prot \
  -out databases/hs_blast_aa/HS8/HS8

makeblastdb \
  -in databases/hs_blast_aa/HS17/HS17.fasta \
  -dbtype prot \
  -out databases/hs_blast_aa/HS17/HS17
```

### LOS database

```bash
makeblastdb \
  -in databases/los_db_new/los_class.fasta \
  -dbtype nucl \
  -out databases/los_db_new/LOS
```

### LOS B-window database

```bash
makeblastdb \
  -in databases/los_db_specific_markers/LOS_B_windows/LOS_B_windows.fasta \
  -dbtype nucl \
  -out databases/los_db_specific_markers/LOS_B_windows/LOS_B_WINDOWS_DB
```

### Virulence factor database

```bash
makeblastdb \
  -in databases/vfdb_new/vf/vf.fasta \
  -dbtype nucl \
  -out databases/vfdb_new/vf/vf
```

### cstII database

```bash
makeblastdb \
  -in databases/vfdb_new/cstII/cstII.fasta \
  -dbtype nucl \
  -out databases/vfdb_new/cstII/cstII
```

### ORF11 database

```bash
makeblastdb \
  -in databases/vfdb/orf11/orf11.fasta \
  -dbtype nucl \
  -out databases/vfdb/orf11/orf11_db
```

### MLST databases

```bash
makeblastdb -in databases/mlst/aspA.fasta -dbtype nucl -out databases/mlst/aspA
makeblastdb -in databases/mlst/glnA.fasta -dbtype nucl -out databases/mlst/glnA
makeblastdb -in databases/mlst/gltA.fasta -dbtype nucl -out databases/mlst/gltA
makeblastdb -in databases/mlst/glyA.fasta -dbtype nucl -out databases/mlst/glyA
makeblastdb -in databases/mlst/pgm.fasta  -dbtype nucl -out databases/mlst/pgm
makeblastdb -in databases/mlst/tkt.fasta  -dbtype nucl -out databases/mlst/tkt
makeblastdb -in databases/mlst/uncA.fasta -dbtype nucl -out databases/mlst/uncA
```

### T4SS database setup

Run once if using T4SS detection.

```bash
grep -A1 "virB\|virD4" campy_gene.fas > virB_virD4.fasta

mkdir -p databases/vfdb_new/T4SS
cp virB_virD4.fasta databases/vfdb_new/T4SS/T4SS.fasta

makeblastdb \
  -in databases/vfdb_new/T4SS/T4SS.fasta \
  -dbtype nucl \
  -out databases/vfdb_new/T4SS/T4SS.fasta
```

---

## ❓ Help

Display all available options:

```bash
bash CjejuniTyper.sh -h
```

---

## 🧪 Input

Input directory containing genome assemblies.

Accepted extensions:

```text
.fa
.fasta
.fna
```

---

## 📦 Output

Main output file:

```text
final_los_hs_gbs.tsv
```

Main output columns include:

* predicted species
* Mash identity and reference
* species confirmation status
* possible mixed *C. jejuni*/*C. coli* signal
* genome ID
* LOS class
* sialylation status
* HS type
* GBS risk
* genome size
* contig count
* GC percentage
* QC status and warnings
* MLST result
* `cstII` function
* ganglioside mimic prediction
* combined GBS score
* serum resistance status
* MEOP status
* T4SS status
* CDT status
* capsule and LOS-core markers
* AMR genes and mutations
* raw virulence factor gene calls

Intermediate output files include module-specific BLAST results, QC reports, MLST output, HS typing tables, LOS typing tables, VF results and AMRFinder outputs.
Species confirmation also produces:
* `species_report.tsv` — Mash species assignment and species-confirmation status for every input assembly
* `cjejuni_targets.txt` — assemblies confirmed as *C. jejuni* and passed to downstream CjejuniTyper analyses

---

## ▶️ Example usage

Run the full pipeline:

```bash
bash CjejuniTyper.sh -i assemblies/ -o results/
```

Run with 16 total threads and 4 parallel jobs:

```bash
bash CjejuniTyper.sh -i assemblies/ -o results/ -t 16 -j 4
```

Resume a previous run:

```bash
bash CjejuniTyper.sh -i assemblies/ -o results/ -r
```

Run LOS, VF and AMR only:

```bash
bash CjejuniTyper.sh -i assemblies/ -o results/ --skip_hs
```

---

## ▶️ Usage

```bash
bash CjejuniTyper.sh \
  -i assemblies/ \
  -o results/ \
  -t 16 \
  -j 4
```

### Required parameters

* `-i` : input directory containing `.fa`, `.fasta` or `.fna` assemblies
* `-o` : output directory

### Optional parameters

* `-hs` : HS full-locus BLAST database directory
* `-hs_aa` : HS specific marker gene BLAST database
* `-los` : LOS class BLAST database directory
* `-los_b_windows` : LOS class B window database directory
* `-vf` : virulence factor BLAST database directory
* `-orf11_db` : ORF11 BLAST database
* `-t` : total threads, default `32`
* `-j` : parallel jobs, default `1`
* `-r` : resume previous run and skip completed samples
* `--skip_species` : skip Mash species confirmation
* `--skip_hs` : skip HS Penner typing
* `--skip_qc` : skip assembly QC
* `--skip_mlst` : skip MLST typing
* `--skip_los` : skip LOS typing
* `--skip_vf` : skip virulence factor typing
* `--skip_amr` : skip AMRFinder detection
* `-I` : install conda environment
* `-U` : update conda environment
* `-amrfinder_db` : force-update AMRFinder database
* `-h` : show help

---

## 🧬 HS Penner typing

CjejuniTyper reports HS serotype complexes as complexes.

Examples:

```text
HS4c
HS8_17c
HS8_17c(HS8*)
```

The asterisk `*` means the subtype is predicted from genomic data and is not confirmed by serology.

### HS complexes

| Complex  | Member serotypes                                    | Subtype/bracket method     |
| -------- | --------------------------------------------------- | -------------------------- |
| HS4c     | HS4, HS13, HS16, HS43, HS50, HS62, HS63, HS64, HS65 | Mu_HS4B PCR / BLAST winner |
| HS6_7c   | HS6, HS7                                            | no subtype bracket         |
| HS8_17c  | HS8, HS17                                           | AA blastx                  |
| HS5_31c  | HS5, HS31                                           | Mu_HS5 in silico PCR       |
| HS23_36c | HS23, HS36                                          | poly-G/C tract             |
| HS1c     | HS1, HS44                                           | BLAST winner               |
| HS15c    | HS15, HS31, HS58                                    | Mu_HS58 in silico PCR      |
| HS45c    | HS45, HS32, HS60                                    | BLAST winner               |

Standalone HS types include:

```text
HS2, HS3, HS9, HS10, HS11, HS12, HS18, HS19, HS21, HS22, HS27,
HS29, HS33_35, HS37, HS38, HS40, HS41, HS42, HS52, HS53, HS55, HS57
```

---

## 🧫 LOS typing

LOS class typing is BLAST-based and uses best-hit selection.

The class W reference is the LOS locus of strain M1 (CP001900.1, positions 1,077,510-1,093,825; Richards et al. 2013, Infect Genet Evol 14:200-213).

The script uses strict, mid and loose thresholds based on identity, coverage and bitscore. True mosaic calls such as `I/J` and `I/S` are retained when both hits meet the required coverage.

---

## 💊 AMR detection

AMR detection is performed with AMRFinder Plus.

The pipeline detects acquired resistance genes and point mutations, including markers such as:

* `gyrA`
* 23S rRNA mutations
* `tet(O)`
* `blaOXA`

STRESS genes are excluded from the final output.

Before AMR analysis, update the AMRFinder database:

```bash
bash CjejuniTyper.sh -amrfinder_db
```

---

## 📁 Repository structure

```text
CjejuniTyper/
├── CjejuniTyper.sh
├── README.md
├── LICENSE
├── .gitignore
├── databases/
└── example_data/
```

The `results/` directory is generated when the pipeline is run and does not need to be included in the repository.

---

## 📊 Example

```bash
bash CjejuniTyper.sh -i example_data/ -o results/
```

---

---

## 🧫 Optional contamination screening

Kraken2 is not required for the core CjejuniTyper workflow. A standalone Kraken2 screening script can be used for broader taxonomic contamination assessment of genome assemblies. Kraken2 and a compatible Kraken2 database must be installed separately.

---

## 📖 Citation

If you use this tool, please cite:

Jurić D. et al.
*CjejuniTyper: integrated in silico typing of Campylobacter jejuni capsule and lipooligosaccharide loci with GBS-associated genomic profiling*
https://doi.org/10.3389/fmicb.2026.1943123

---

## 📜 License

This project is licensed under the MIT License.

---

## 👤 Author

Dragan Jurić
Croatian Institute of Public Health
Zagreb, Croatia

---

## ⚠️ Notes

* Designed for genomic characterisation of *Campylobacter jejuni* assemblies.
* HS subtype brackets are best-effort genomic predictions, not serological confirmation.
* HS23/36c subtype prediction depends on accurate poly-G/C tract counting and may be unreliable in short-read draft assemblies.
* AMR detection requires an updated AMRFinder database.
* Performance depends on genome quality, database completeness and assembly continuity.
