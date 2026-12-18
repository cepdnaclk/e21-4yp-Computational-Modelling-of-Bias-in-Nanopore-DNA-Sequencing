# Week 1: dataset inventory and pilot basecall (2026-12-06)

Written on 2026-12-18 from the files the work left behind. Environments were set up on 2026-11-25;
the inventory and pilot basecall ran on 2026-12-06 (timestamps in `logs/dorado.log`).
All files below are in `~/dna_data/FYP/week1_pilot/` unless a path is given.

## 1. Dataset inventory

Source: `inventory/inventory.csv` (one row per FAST5 file, read from the HDF5 metadata) and
`inventory/raw_reads.tsv.gz` (one row per read).

| Field | Value |
|---|---|
| Sample | `seaweed_green_jafna_A` (green seaweed, Jaffna; species not confirmed) |
| Device / flow cell | MinION `MN39200`, flow cell `FAX38735`, FLO-MIN106 (R9.4.1) |
| Kit | SQK-LSK110 (ligation, no barcodes, so no demultiplexing) |
| Experiment type | genomic_dna, 4,000 Hz sampling |
| Run | `50b67caa…`, started 2024-06-25 14:31 (+05:30) |
| Format | multi-read FAST5 (all 10 files) |

| MinKNOW class | Files | Reads | Size |
|---|---|---|---|
| pass | 6 | 22,890 | 268.0 MB |
| fail | 4 | 12,741 | 2,013.9 MB |
| **total** | **10** | **35,631** | **2.28 GB** |

`fail_2.fast5` alone is 1.24 GB: it holds most of the very long artefact reads (see section 4).

**No known input composition.** This is an environmental sample with no spike-in or mock community, so the
dataset has no ground truth. The plan's note ("flag a known composition as the primary validation set") does
not apply. Mock-community datasets for validation are listed separately in `docs/raw_signal_mock_datasets.pdf`.

**Open question: MinKNOW version.** The FAST5 files report version 5.8.6, `CLAUDE.md` says MinKNOW 23.11.4,
and the lab protocol (`Method (1).docx.pdf`) says 22.03.6. The numbers may refer to different components
(MinKNOW core vs the MinKNOW release); to be confirmed with the lab.

## 2. Environments

15 conda environments instead of the planned 5, because the pipeline compares several tools per stage and
they need separate dependency sets. `setup.sh` (repo root) rebuilds all of them from exact lock files in
`envs/lock/` and was checked to give an identical rebuild; `envs/*.yml` are the readable exports.
Dorado is a binary in `~/bin` (no conda package), Guppy 6.2.1 and 6.5.7 are in `~/tools`.

## 3. Pilot basecall

| Setting | Value |
|---|---|
| Input | 2 of the 10 FAST5 files: `FAX38735_pass_…_0.fast5` and `FAX38735_fail_…_0.fast5` (8,000 reads, 22% of the run; md5 in `fast5_in/md5.txt`) |
| Basecaller | Dorado 0.9.6+0949eb8d, model `dna_r9.4.1_e8_hac@v3.3`, 4 × NVIDIA A16 (driver 535.54.03) |
| Command | `dorado basecaller dna_r9.4.1_e8_hac@v3.3 fast5_in --device cuda:all --min-qscore 0 --no-trim --emit-fastq` |
| Output | `basecalled/pilot_dorado_hac.fastq.gz` |
| Runtime | 23 s after a ~60 s first-time GPU batch-size benchmark |
| QC tools | NanoPlot 1.48.0, NanoStat 1.6.0, seqkit v2.14.0, h5py 3.16.0 (`versions.txt`) |

The plan asked for about 5% of one dataset; one pass and one fail file were used instead, so that the pilot
already shows both read classes. `--min-qscore 0` keeps every read (no pre-filter) and `--no-trim` keeps
adapters so they can be measured.

**Result** (`nanoplot/NanoStats.txt`, `nanoplot/qthreshold_stats.tsv`):

| | Value |
|---|---|
| Reads out | 8,001 (from 8,000 input reads; Dorado split one read) |
| Total bases | 10.67 Mb |
| Median / mean length | 325 / 1,333 bp |
| Read length N50 | 37,461 bp (driven by artefact reads, see below) |
| Median / mean read Q | 9.4 / 8.1 |

| Mean-Q threshold | Reads kept | % of reads | Bases | Mean length |
|---|---|---|---|---|
| Q0 (none) | 8,001 | 100% | 10.67 Mb | 1,333 bp |
| Q7 | 5,642 | 70.5% | 3.70 Mb | 655 bp |
| Q8 | 4,979 | 62.2% | 3.24 Mb | 652 bp |
| Q9 | 4,263 | 53.3% | 2.82 Mb | 661 bp |
| Q10 | 3,547 | 44.3% | 2.46 Mb | 693 bp |

Even Q7 removes 65% of the bases: most bases sit in a few very long, very low-quality reads. The five longest
reads are 319–587 kb with mean Q 3.5–4.2. The distribution is as expected for this run (fragmented DNA, weak
flow cell), and Dorado reads the R9.4.1 FAST5 correctly, so the Guppy fallback was not needed for the pilot.

## 4. Data problems found during intake

Details and numbers are in `~/dna_data/FYP/CLAUDE.md` ("Known data issues").

1. **The lab's HAC basecall is incomplete.** Guppy 6.2.1 processed 7 of the 10 files (28,000 of 35,631 reads);
   `pass_5`, `fail_2` and `fail_3` are missing. Week 2 re-basecalls all 10 files.
2. **Adapters were not trimmed.** About 80% of the lab's HAC pass reads start with the LSK110 adapter.
3. **Artefact reads.** 188 fail reads are longer than 50 kb (up to 1.17 Mb) at Q≈3.4 and hold 74% of fail bases.
   The pipeline writes reads over 50 kb to a separate `artefact.fastq.gz` instead of counting them as failed.
4. **Weak flow cell.** 315 single pores at the start (warranty threshold 800), about 15 at the end; about 82% of
   reads arrived in the first 2 h.
5. **Fragmented DNA.** Pass median length about 330 bp, N50 736 bp.

## 5. Why POD5 was dropped

The plan converts FAST5 to POD5 before basecalling. `pod5 convert fast5` failed on this data with a VBZ
compression plugin error (the pip-installed plugin could not decompress the signal). Dorado 0.9.6 still reads
FAST5 directly, so the conversion was skipped rather than fixed. Consequences:

- Dorado warns that FAST5 loading is unoptimised and that FAST5 support will be removed in a later release.
  The project therefore stays on Dorado 0.9.x, which is also the last series with R9.4.1 models.
- Guppy and Bonito read FAST5 natively, so the other basecallers are unaffected.
- The original FAST5 files stay the only raw-signal copy; they are read-only and never modified.

## 6. Steps from the original Week 1 not done, and why

| Step | Why |
|---|---|
| Install mamba | not needed: conda 26.5.3 already uses the libmamba solver (`solver: libmamba`), which is mamba's solver |
| HPC GPU partition test | there is no HPC queue; work runs on one server with 4 GPUs |
| Full FAST5 → POD5 conversion | see section 5 |
| Commit to Git | not yet; the user decides when to commit |
