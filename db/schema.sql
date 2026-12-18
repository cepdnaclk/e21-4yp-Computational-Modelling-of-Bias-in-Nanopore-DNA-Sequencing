-- PostgreSQL schema for the Phase 1 bias datasets (inputs, pipeline results, compositions).
-- Load:   psql -d fyp -f db/schema.sql          (safe to re-run: creates only what is missing)
-- Fill:   bin/load_postgres.py --outdir ~/dna_data/FYP/outputs
-- Large files (FAST5, FASTQ, BAM) stay on disk; the database keeps their path, size and md5.

CREATE SCHEMA IF NOT EXISTS fyp;
SET search_path TO fyp;

-- ---------------------------------------------------------------- inputs
CREATE TABLE IF NOT EXISTS fast5_file (
    fast5_file      text PRIMARY KEY,          -- file name, e.g. FAX38735_pass_..._0.fast5
    minknow_class   text,                      -- pass | fail (MinKNOW live basecall)
    n_reads         integer,
    size_bytes      bigint,
    flow_cell_id    text,
    flow_cell_product_code text,
    sequencing_kit  text,
    sample_id       text,
    run_id          text,
    exp_start_time  text,
    minknow_version text,
    path            text
);

CREATE TABLE IF NOT EXISTS raw_read (           -- one row per read in the FAST5 files
    read_id         uuid PRIMARY KEY,
    fast5_file      text REFERENCES fast5_file,
    minknow_class   text,
    channel         integer,
    mux             integer,
    start_time_s    double precision,          -- seconds since the run started
    duration_s      double precision,
    end_reason      integer                    -- 5 = signal_positive (normal end)
);

CREATE TABLE IF NOT EXISTS reference_db (        -- levels of the refdb factor
    refdb           text PRIMARY KEY,
    kind            text,                      -- kraken2 prebuilt | genome set (all classifiers) | blast
    content         text,
    source          text,
    obtained        date,
    size_gb         real
);

-- ---------------------------------------------------------------- pipeline
CREATE TABLE IF NOT EXISTS run (                 -- one row per run_pipeline.sh invocation
    run_id          text PRIMARY KEY,
    started_utc     timestamptz,
    finished_utc    timestamptz,
    git_commit      text,
    git_dirty       text,
    nextflow        text,
    n_tasks         integer,
    n_failed        integer
);

CREATE TABLE IF NOT EXISTS node (                -- one row per folder of the outputs tree
    combo_id        text PRIMARY KEY,
    path            text UNIQUE NOT NULL,
    stage           text NOT NULL,             -- basecall | trim | qc | host_map | classify | blast
    parent_path     text,
    basecaller      text, model text, trim text,
    qfilter         text, minq real, keep real, minlen integer,
    analysis        text, aligner text, host_ref text,
    classifier      text, refdb text, confidence real, blast_tool text,
    factors         jsonb,                     -- all factors as written in metadata.json
    params          jsonb,
    tools           jsonb,                     -- tool versions
    command         text,
    outputs         jsonb,                     -- file -> {bytes, md5}
    created_utc     timestamptz
);
CREATE INDEX IF NOT EXISTS node_stage ON node (stage);
CREATE INDEX IF NOT EXISTS node_parent ON node (parent_path);

CREATE TABLE IF NOT EXISTS metric (              -- results.tsv of every node
    combo_id        text REFERENCES node ON DELETE CASCADE,
    read_set        text,                      -- all | passed | failed | ...
    metric          text,
    value_num       double precision,          -- numeric value, NULL if not a number
    value_text      text,
    PRIMARY KEY (combo_id, read_set, metric)
);

-- ---------------------------------------------------------------- per-read tables
CREATE TABLE IF NOT EXISTS basecall_read (       -- reads_table.tsv.gz of basecall nodes
    combo_id        text REFERENCES node ON DELETE CASCADE,
    read_id         uuid,
    length          integer,
    mean_q          real,
    gc              real,
    PRIMARY KEY (combo_id, read_id)
);

CREATE TABLE IF NOT EXISTS qc_read (             -- reads_table.tsv.gz of qc nodes (after trimming)
    combo_id        text REFERENCES node ON DELETE CASCADE,
    read_id         uuid,
    length          integer,
    mean_q          real,
    gc              real,
    qc_class        text,                      -- passed | failed | artefact
    PRIMARY KEY (combo_id, read_id)
);

CREATE TABLE IF NOT EXISTS host_read (           -- host_reads.tsv.gz of host_map leaves
    combo_id        text REFERENCES node ON DELETE CASCADE,
    read_set        text,
    read_id         uuid,
    length          integer,
    mapped          boolean,
    mapq            integer,
    ref             text,
    PRIMARY KEY (combo_id, read_id)
);

CREATE TABLE IF NOT EXISTS read_taxon (          -- Kraken2 per-read output (<read_set>.out.gz)
    combo_id        text REFERENCES node ON DELETE CASCADE,
    read_set        text,
    read_id         uuid,
    classified      boolean,
    taxid           integer,
    PRIMARY KEY (combo_id, read_id)
);

CREATE TABLE IF NOT EXISTS blast_hit (           -- best_hits.tsv of blast leaves (subsampled reads)
    combo_id        text REFERENCES node ON DELETE CASCADE,
    read_set        text,
    read_id         uuid,
    grp             text,                      -- host | algae | bacteria | fungi | ...
    subject         text,
    score           real,
    PRIMARY KEY (combo_id, read_id)
);

-- ---------------------------------------------------------------- compositions
CREATE TABLE IF NOT EXISTS composition (         -- same content as _summary/compositions_long.parquet
    combo_id        text REFERENCES node ON DELETE CASCADE,
    read_set        text,
    source          text,                      -- kraken | bracken_G | bracken_S | blast
    rank            text,                      -- U D K P C O F G S | group
    taxid           text,                      -- NCBI taxid, or the group name for blast
    name            text,
    reads           bigint,
    total_reads     bigint,                    -- all reads given to the classifier
    frac            double precision,          -- reads / total_reads
    frac_bracken    double precision,          -- Bracken's own share of assigned reads
    PRIMARY KEY (combo_id, read_set, source, rank, taxid)
);
CREATE INDEX IF NOT EXISTS composition_taxon ON composition (source, rank, name);

-- ---------------------------------------------------------------- views for modelling
-- Every read in every QC folder with its raw-signal metadata and the pipeline factors.
CREATE OR REPLACE VIEW v_read_features AS
SELECT n.combo_id, n.basecaller, n.model, n.trim, n.qfilter, n.minq, n.keep, n.minlen,
       q.read_id, q.qc_class, q.length, q.mean_q, q.gc,
       r.fast5_file, r.minknow_class, r.channel, r.mux, r.start_time_s, r.duration_s, r.end_reason
FROM qc_read q
JOIN node n USING (combo_id)
LEFT JOIN raw_read r USING (read_id);

-- Composition rows with the factors of the leaf and of its QC folder.
CREATE OR REPLACE VIEW v_composition AS
SELECT n.combo_id, n.basecaller, n.model, n.trim, n.qfilter, n.minq, n.keep, n.minlen,
       n.analysis, n.classifier, n.refdb, n.confidence, n.blast_tool,
       c.read_set, c.source, c.rank, c.taxid, c.name, c.reads, c.total_reads, c.frac, c.frac_bracken
FROM composition c
JOIN node n USING (combo_id);

-- ---------------------------------------------------------------- reference databases (from databases/README.md)
INSERT INTO reference_db VALUES
 ('standard_8gb',  'kraken2 prebuilt', 'Kraken2 Standard capped at 8 GB + Bracken k-mer files',
  'https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08_GB_20261022.tar.gz', '2026-11-25', 8.1),
 ('standard_16gb', 'kraken2 prebuilt', 'Kraken2 Standard capped at 16 GB',
  'https://genome-idx.s3.amazonaws.com/kraken/k2_standard_16_GB_20261022.tar.gz', '2026-11-25', NULL),
 ('pluspfp_16gb',  'kraken2 prebuilt', 'Kraken2 Standard + protozoa, fungi, plants, capped at 16 GB',
  'https://genome-idx.s3.amazonaws.com/kraken/k2_pluspfp_16_GB_20261022.tar.gz', '2026-11-25', NULL),
 ('refset',        'genome set', '530 genomes from bin/refset_taxa.tsv (Ulva literature), all classifiers + search',
  'NCBI datasets', '2026-11-29', 220),
 ('refset_nohost', 'genome set', 'refset without the 5 host genomes', 'NCBI datasets', '2026-11-29', 202),
 ('refset_v2',     'genome set', '1,493 genomes: refset + core_nt-confirmed bacteria + fungi; all classifiers + BLAST',
  'NCBI datasets', '2026-12-16', 362),
 ('refset_v2_nohost', 'genome set', 'refset_v2 without the 5 host genomes', 'NCBI datasets', '2026-12-16', 351),
 ('core_nt',       'blast', 'NCBI core_nt nucleotide BLAST database + taxdb', 'update_blastdb.pl', '2026-12-14', 305)
ON CONFLICT (refdb) DO NOTHING;
