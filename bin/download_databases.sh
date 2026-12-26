#!/usr/bin/env bash
# Download / build the reference databases (levels of the refdb factor) relevant to the seaweed sample.
#
#   $FYP_DB/refdb/<refdb>/<tool>/   one folder per classifier that can use that reference database
#   $FYP_DB/refdb/<refdb>/search/   labelled read-search databases (BLAST, LAST, MMseqs2, DIAMOND, FASTA for minimap2)
#
# Levels (config/experiment.yaml, resources.refdbs):
#   refset         host Ulva + other algae + seaweed-associated marine bacteria (bin/refset_taxa.tsv), NCBI
#                  reference genomes, built for EVERY classifier and search tool (fair comparison)
#   refset_nohost  the same without the host group: what classifiers do when the host is missing
#   standard_8gb   Kraken2 Standard (RefSeq archaea, bacteria, viral, plasmid, human) capped at 8 GB (prebuilt)
#   standard_16gb  Kraken2 Standard capped at 16 GB
#   pluspfp_16gb   Kraken2 PlusPFP capped at 16 GB (Standard + protozoa, fungi, plants incl. green algae)
#   core_nt        NCBI core_nt BLAST database (the lab protocol's "nucleotide database"; 263 GB, not in "all")
#   standard_greenalgae  Kraken2 Standard UNCAPPED + green-algal genomes and organelles (built here; not in "all")
#   refset_v2      data-driven reference set (docs/refset_v2_core_nt_check.pdf): refset + refset_taxa_extra.tsv
#                  bacteria + refset_taxa_fungi.tsv fungi, every classifier and search tool (not in "all")
#   refset_v2_nohost  the same without the host group
#   refset_v3      refset_v2 with the host corrected to Kappaphycus (2026-12-19, host_check): Solieriaceae genomes +
#                  organelles = host; Ulva relabelled algae; other red algae + Caulerpa = algae (bin/refset_v3_add.tsv).
#                  Kraken2 + search databases only (BUILD_TOOLS); refset_v3_nohost  the same without the host group
#   core_nt_host   BLAST alias: NCBI core_nt (unchanged) + a small database of the candidate host sequences
#                  (refset_v3_genomes/candidates.tsv: Solieriaceae, Ulva, Caulerpa; nuclear + organelles), local only
#   standard_host  Kraken2 standard_8gb_host, standard_16gb_host, pluspfp_16gb_host: the official recipes (RefSeq
#                  libraries, same size caps) rebuilt here + the refset_v3 host sequences, with Bracken 150-mer files
# plus host_ref ulva_refset: all Ulva genomes of the reference set as one host reference for host_map.
# Panels (docs/phase1_tool_refdb_gaps.pdf), in $FYP_DB/panels/ (not in "all"):
#   organelles     every Chlorophyta plastid + mitochondrial genome in GenBank, with CDS proteins (R1)
#   contaminants   human GRCh38, phiX174, lambda, E. coli K-12 MG1655, UniVec (R6)
#   extra_bacteria NCBI reference genomes for bin/refset_taxa_extra.tsv -> $FYP_DB/refset_genomes_extra (R2)
#   fungi          NCBI reference genomes for bin/refset_taxa_fungi.tsv -> $FYP_DB/refset_genomes_fungi
#   gaps           organelles + contaminants + extra_bacteria + standard_greenalgae, in that order
#
# Usage: bin/download_databases.sh <refset|refset_nohost|host_ref|kraken2|core_nt|all|organelles|contaminants|extra_bacteria|fungi|refset_v2|refset_v2_nohost|refset_v3|refset_v3_nohost|standard_host|core_nt_host|standard_greenalgae|gaps> [taxa.tsv]
#   Every step skips what is finished; rerun to resume. Each database gets SOURCE.txt.
#   To run it detached (keeps going after the SSH session closes):
#     setsid nohup bin/download_databases.sh all > ~/dna_data/FYP/databases/download.log 2>&1 < /dev/null &
#   Automatic restarts: if a run fails (network outage, NCBI errors), the script waits RESTART_WAIT seconds
#   (default 600) and runs the target again, which resumes, up to RESTARTS times (default 20; 0 = off).
#   One copy per target at a time: a second copy of the same target exits at once (lock $FYP_DB/.lock.<target>).
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DB="${FYP_DB:-$HOME/dna_data/FYP/databases}"
R="$DB/refdb"
BASE="${FYP_CONDA_BASE:-$HOME/anaconda3}"
A="$BASE/envs/env-analysis/bin"
export TMPDIR="${TMPDIR:-$HOME/tmp}"
THREADS="${THREADS:-16}"
mkdir -p "$R" "$TMPDIR"
log() { printf '[%(%F %H:%M:%S)T] %s\n' -1 "$*"; }

TARGETS='refset|refset_nohost|host_ref|kraken2|core_nt|all|organelles|contaminants|extra_bacteria|fungi|refset_v2|refset_v2_nohost|refset_v3|refset_v3_nohost|standard_host|core_nt_host|standard_greenalgae|gaps'
if [[ ! "${1:-}" =~ ^($TARGETS)$ ]]; then sed -n '2,38p' "$0"; exit 2; fi   # usage error: never retried

# Outer run: hold the per-target lock and restart the real run (FYP_INNER=1) until it succeeds.
if [[ -z "${FYP_INNER:-}" ]]; then
  exec 9> "$DB/.lock.$1"
  flock -n 9 || { log "another download_databases.sh $1 is already running (lock $DB/.lock.$1); exiting"; exit 3; }
  max="${RESTARTS:-20}" wait_s="${RESTART_WAIT:-600}" n=0
  while true; do
    if FYP_INNER=1 "$0" "$@" 9>&-; then exit 0; else rc=$?; fi
    if (( n >= max )); then log "$1 failed (exit $rc) after $n restarts; giving up"; exit "$rc"; fi
    n=$((n + 1))
    log "$1 failed (exit $rc); restart $n/$max in ${wait_s} s"
    sleep "$wait_s"
  done
fi
K2=https://genome-idx.s3.amazonaws.com/kraken

kraken2_db() {   # kraken2_db LEVEL FILE   (resumable download, then extract)
  local level="$1" file="$2" out="$R/$1/kraken2"
  [[ -s "$out/hash.k2d" ]] && { log "$level/kraken2 exists"; return; }
  log "$level/kraken2: downloading $file"
  curl -fL --retry 10 --retry-delay 30 -C - -o "$TMPDIR/$file" "$K2/$file"
  mkdir -p "$out" && tar -xzf "$TMPDIR/$file" -C "$out" && rm -f "$TMPDIR/$file"
  echo "$K2/$file downloaded $(date -u +%F)" > "$out/SOURCE.txt"
}

kraken2() {
  kraken2_db standard_8gb  k2_standard_08_GB_20261022.tar.gz
  kraken2_db standard_16gb k2_standard_16_GB_20261022.tar.gz
  kraken2_db pluspfp_16gb  k2_pluspfp_16_GB_20261022.tar.gz
}

core_nt() {
  mkdir -p "$R/core_nt/search" && cd "$R/core_nt/search"
  log "core_nt: update_blastdb.pl (263 GB compressed; rerun to resume)"
  "$A/update_blastdb.pl" --decompress --num_threads 4 core_nt taxdb
  echo "NCBI core_nt + taxdb via update_blastdb.pl, $(date -u +%F)" > SOURCE.txt
}

fetch_refset() {   # fetch_refset [TAXA.tsv] [OUTDIR]: NCBI reference genomes + proteins for every taxon in the list
  local taxa="${1:-$REPO/bin/refset_taxa.tsv}" S="${2:-$DB/refset_genomes}"
  [[ -s "$S/refset.tsv" ]] && { log "refset genomes exist ($(wc -l < "$S/refset.tsv"))"; return; }
  mkdir -p "$S/genomes" "$S/proteins" "$S/zips"
  : > "$S/refset.tsv.part"
  while IFS=$'\t' read -r group taxon; do
    [[ -z "$group" || "$group" == \#* ]] && continue
    local name; name="$(echo "$taxon" | tr ' ' '_')"
    local z="$S/zips/$name.dehydrated.zip" bag="$S/zips/$name" d acc tx try
    log "$group: $taxon"
    # Dehydrated package (small zip with a fetch list) + rehydrate (file-by-file, resumable). A single large
    # zip kept failing on NCBI (connection drops mid-download), so big genera never finished.
    if [[ ! -e "$bag/.rehydrated" ]]; then
      for try in 1 2 3 4 5; do
        [[ -s "$z" ]] && unzip -tq "$z" > /dev/null 2>&1 && break
        rm -f "$z"
        "$A/datasets" download genome taxon "$taxon" --reference --include genome,protein --dehydrated \
          --filename "$z" > /dev/null 2>&1 || true
        unzip -tq "$z" > /dev/null 2>&1 && break
        log "  dehydrated download of $taxon failed (try $try/5); retrying in 60 s"; sleep 60
      done
      unzip -tq "$z" > /dev/null 2>&1 || { log "  giving up on $taxon"; exit 1; }
      [[ -s "$bag/ncbi_dataset/fetch.txt" ]] || unzip -oq "$z" -d "$bag"
      log "  rehydrating $(wc -l < "$bag/ncbi_dataset/fetch.txt") files"
      for try in $(seq 1 10); do
        "$A/datasets" rehydrate --directory "$bag" --max-workers 10 --no-progressbar > "$bag/rehydrate.log" 2>&1 && break
        log "  rehydrate of $taxon failed (try $try/10); retrying in 60 s"; sleep 60
      done
      # rehydrate --list always lists every file, so check fetch.txt paths on disk instead
      local miss; miss="$(cut -f3 "$bag/ncbi_dataset/fetch.txt" | tr -d '\r' | while read -r f; do [[ -s "$bag/ncbi_dataset/$f" ]] || echo "$f"; done | wc -l)"
      (( miss == 0 )) || { log "  rehydrate of $taxon incomplete ($miss files missing); giving up"; exit 1; }
      touch "$bag/.rehydrated"
    fi
    for d in "$bag"/ncbi_dataset/data/GC*; do
      [[ -d "$d" ]] || continue
      acc="$(basename "$d")"
      cat "$d"/*.fna > "$S/genomes/$acc.fna"
      [[ -s "$d/protein.faa" ]] && cp "$d/protein.faa" "$S/proteins/$acc.faa"
      tx="$("$A/datasets" summary genome accession "$acc" --as-json-lines | "$A/dataformat" tsv genome --fields organism-tax-id | tail -1)"
      printf '%s\t%s\t%s\t%s\n' "$acc" "$group" "$tx" "$acc" >> "$S/refset.tsv.part"
    done
  done < "$taxa"
  mv "$S/refset.tsv.part" "$S/refset.tsv"
  echo "NCBI datasets reference genomes for $taxa, $(date -u +%F)" > "$S/SOURCE.txt"
}

build_refdb() {    # build_refdb LEVEL REFSET_TSV [GENOME_DIR]: every classifier + the labelled search databases
  local level="$1" tsv="$2" S="${3:-$DB/refset_genomes}" out="$R/$1" args=() g
  # refset.tsv is copied last, so it marks a finished build: skip it on a rerun (restart loop)
  [[ -s "$out/refset.tsv" ]] && cmp -s "$tsv" "$out/refset.tsv" && { log "$level exists"; return; }
  log "$level: $(wc -l < "$tsv") genomes -> every classifier"
  "$REPO/bin/build_classifier_dbs.sh" --refset "$tsv" --genomes "$S/genomes" --proteins "$S/proteins" \
    --taxonomy "$DB/taxonomy" --out "$out" --threads "$THREADS" ${BUILD_TOOLS:+--tools "$BUILD_TOOLS"}
  log "$level: search databases"
  for g in $(cut -f2 "$tsv" | sort -u); do
    mkdir -p "$out/_by_group/$g/g" "$out/_by_group/$g/p"
    awk -F'\t' -v g="$g" '$2 == g {print $1}' "$tsv" | while read -r acc; do
      ln -sf "$S/genomes/$acc.fna" "$out/_by_group/$g/g/"
      if [[ -s "$S/proteins/$acc.faa" ]]; then ln -sf "$S/proteins/$acc.faa" "$out/_by_group/$g/p/"; fi
    done
    args+=(--group "$g=$out/_by_group/$g/g/*.fna")
    ls "$out/_by_group/$g/p/"*.faa > /dev/null 2>&1 && args+=(--protein-group "$g=$out/_by_group/$g/p/*.faa")
  done
  mkdir -p "$out/search"
  PATH="$A:$PATH" "$A/python" "$REPO/bin/build_blast_db.py" --out "$out/search/refdb" --threads "$THREADS" "${args[@]}"
  cp "$tsv" "$out/refset.tsv"
  log "$level: done"
}

refset() { fetch_refset "${1:-}"; build_refdb refset "$DB/refset_genomes/refset.tsv"; }

refset_nohost() {
  fetch_refset "${1:-}"
  awk -F'\t' '$2 != "host"' "$DB/refset_genomes/refset.tsv" > "$DB/refset_genomes/refset_nohost.tsv"
  build_refdb refset_nohost "$DB/refset_genomes/refset_nohost.tsv"
}

host_ref() {
  fetch_refset "${1:-}"
  local out="$HOME/dna_data/FYP/references/ulva_refset"
  mkdir -p "$out"
  awk -F'\t' '$2 == "host" {print $1}' "$DB/refset_genomes/refset.tsv" | \
    while read -r acc; do cat "$DB/refset_genomes/genomes/$acc.fna"; done > "$out/ulva_refset.fa"
  awk -F'\t' '$2 == "host"' "$DB/refset_genomes/refset.tsv" > "$out/SOURCE.tsv"
  log "host_ref ulva_refset: $(grep -c '>' "$out/ulva_refset.fa") sequences"
}

E="$A"   # NCBI EDirect (esearch, efetch, xtract) lives in env-analysis
retry() { local i; for i in 1 2 3 4 5; do "$@" && return 0; log "  $1 failed (try $i/5); retrying in 60 s"; sleep 60; done; return 1; }
nrec() { grep -c '^>' "$1" || true; }

organelles() {   # every Chlorophyta (3041) plastid + mitochondrial genome in GenBank (RefSeq copies are duplicates)
  local out="$DB/panels/green_organelles"
  [[ -s "$out/green_organelles.fa" ]] && { log "green_organelles exists"; return; }
  mkdir -p "$out" && cd "$out"
  local q='txid3041[Organism:exp] AND (chloroplast[filter] OR plastid[filter] OR mitochondrion[filter]) AND 10000:3000000[SLEN] AND ("complete genome"[Title] OR "complete sequence"[Title]) NOT refseq[filter]'
  echo "$q" > query.txt
  _org_tsv() { "$E/esearch" -db nuccore -query "$q" | "$E/efetch" -format docsum | \
    "$E/xtract" -pattern DocumentSummary -element AccessionVersion TaxId Genome Slen Organism Title > table.part && [[ -s table.part ]]; }
  _org_fa()  { cut -f1 table.part | "$E/efetch" -db nuccore -format fasta > fa.part && [[ "$(nrec fa.part)" -eq "$(wc -l < table.part)" ]]; }
  _org_faa() { cut -f1 table.part | "$E/efetch" -db nuccore -format fasta_cds_aa > faa.part && [[ -s faa.part ]]; }
  log "green_organelles: listing"; retry _org_tsv
  log "green_organelles: $(wc -l < table.part) records; nucleotide";  retry _org_fa
  log "green_organelles: CDS proteins";  retry _org_faa
  # kraken2-ready copy: >ACC|kraken:taxid|TAXID ...
  awk -F'\t' 'NR==FNR {t[$1]=$2; next} /^>/ {split($0,w," "); a=substr(w[1],2); print ">" a "|kraken:taxid|" t[a] substr($0, length(w[1])+1); next} {print}' \
    table.part fa.part > green_organelles.kraken.fa
  mv faa.part green_organelles_proteins.faa; mv table.part green_organelles.tsv; mv fa.part green_organelles.fa
  { echo "NCBI nuccore via EDirect, $(date -u +%F); columns of green_organelles.tsv: accession taxid genome length organism title"
    echo "query: $q"; md5sum green_organelles.fa green_organelles_proteins.faa; } > SOURCE.txt
  log "green_organelles: $(nrec green_organelles.fa) genomes, $(nrec green_organelles_proteins.faa) proteins"
}

contaminants() {   # human, phiX, lambda, E. coli K-12, UniVec; table: accession/file <tab> taxid <tab> name
  local out="$DB/panels/contaminants" ftp=https://ftp.ncbi.nlm.nih.gov
  [[ -s "$out/contaminants.fa" ]] && { log "contaminants exists"; return; }
  mkdir -p "$out" && cd "$out"
  local hg=GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz
  log "contaminants: GRCh38 (no-alt analysis set)"
  curl -fL --retry 10 --retry-delay 30 -C - -o "$hg" "$ftp/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/$hg"
  gzip -t "$hg"
  log "contaminants: UniVec"
  curl -fL --retry 10 --retry-delay 30 -o UniVec.fa "$ftp/pub/UniVec/UniVec"
  _small() { "$E/efetch" -db nuccore -id NC_001422.1,NC_001416.1,NC_000913.3 -format fasta > small.fa && [[ "$(nrec small.fa)" -eq 3 ]]; }
  log "contaminants: phiX174, lambda, E. coli K-12 MG1655"; retry _small
  printf '%s\t%s\t%s\n' "$hg" 9606 "Homo sapiens GRCh38" NC_001422.1 10847 "phiX174" \
    NC_001416.1 10710 "Escherichia phage lambda" NC_000913.3 511145 "Escherichia coli K-12 MG1655" \
    UniVec.fa 32630 "UniVec vector/adapter/primer sequences" > contaminants.tsv
  { zcat "$hg"; cat small.fa UniVec.fa; } > contaminants.fa.part && mv contaminants.fa.part contaminants.fa
  { echo "Contaminant panel, $(date -u +%F): $ftp GRCh38 no-alt, $ftp/pub/UniVec/UniVec, nuccore NC_001422.1 NC_001416.1 NC_000913.3"
    md5sum "$hg" UniVec.fa small.fa; } > SOURCE.txt
  log "contaminants: $(nrec contaminants.fa) sequences"
}

extra_bacteria() { fetch_refset "${1:-$REPO/bin/refset_taxa_extra.tsv}" "$DB/refset_genomes_extra"; }
fungi() { fetch_refset "${1:-$REPO/bin/refset_taxa_fungi.tsv}" "$DB/refset_genomes_fungi"; }

# refset_v2 genome set: every taxon now listed in refset_taxa.tsv, refset_taxa_extra.tsv and refset_taxa_fungi.tsv,
# taken from the three download folders by symlink. A taxon commented out of a list (e.g. Streptomyces, dropped
# 2026-12-14) is left out even though its genomes are still on disk: membership comes from each taxon's zip.
# A taxon listed in refset_v2_keep.tsv keeps only the accessions given there (Fusarium, to limit RAM).
refset_v2_genomes() {
  local out="$DB/refset_v2_genomes" pair list src group taxon z
  [[ -s "$out/refset.tsv" ]] && { log "refset_v2 genome set exists ($(wc -l < "$out/refset.tsv"))"; return; }
  fetch_refset; extra_bacteria; fungi
  rm -rf "$out"; mkdir -p "$out/genomes" "$out/proteins"
  : > "$out/accessions.part"
  for pair in "$REPO/bin/refset_taxa.tsv:$DB/refset_genomes" "$REPO/bin/refset_taxa_extra.tsv:$DB/refset_genomes_extra" \
              "$REPO/bin/refset_taxa_fungi.tsv:$DB/refset_genomes_fungi"; do
    list="${pair%%:*}" src="${pair#*:}"
    while IFS=$'\t' read -r group taxon; do
      [[ -z "$group" || "$group" == \#* ]] && continue
      z="$src/zips/$(echo "$taxon" | tr ' ' '_')"
      # full zip (older downloads) or rehydrated folder (dehydrated downloads): list its accessions
      if [[ -s "$z.zip" ]]; then unzip -Z1 "$z.zip"
      elif [[ -e "$z/.rehydrated" ]]; then cut -f3 "$z/ncbi_dataset/fetch.txt" | sed 's|^|ncbi_dataset/|'
      else log "refset_v2: missing $z.zip or $z/.rehydrated"; exit 1; fi | \
        sed -n 's|^ncbi_dataset/data/\(GC[AF]_[0-9]*\.[0-9]*\)/.*|\1|p' | sort -u | \
        awk -F'\t' -v t="$taxon" 'NR == FNR { if ($1 == t) { lim = 1; ok[$2] = 1 } next } !lim || ($1 in ok)' \
          "$REPO/bin/refset_v2_keep.tsv" - | \
        awk -v s="$src" -v t="$taxon" '{print $1 "\t" s "\t" t}' >> "$out/accessions.part"
    done < "$list"
  done
  # refset.tsv rows (name group taxid accession) of the kept accessions, first source wins
  : > "$out/refset.tsv.part"
  for src in "$DB/refset_genomes" "$DB/refset_genomes_extra" "$DB/refset_genomes_fungi"; do
    awk -F'\t' -v s="$src" 'NR == FNR { if ($2 == s && !($1 in keep)) keep[$1] = 1; next } ($1 in keep)' \
      "$out/accessions.part" "$src/refset.tsv" >> "$out/refset.tsv.part"
  done
  awk -F'\t' '!seen[$1]++' "$out/refset.tsv.part" > "$out/refset.tsv.dedup"
  while IFS=$'\t' read -r acc _ _ _; do
    for src in "$DB/refset_genomes" "$DB/refset_genomes_extra" "$DB/refset_genomes_fungi"; do
      if [[ -s "$src/genomes/$acc.fna" ]]; then
        ln -sf "$src/genomes/$acc.fna" "$out/genomes/$acc.fna"
        if [[ -s "$src/proteins/$acc.faa" ]]; then ln -sf "$src/proteins/$acc.faa" "$out/proteins/$acc.faa"; fi
        break
      fi
    done
  done < "$out/refset.tsv.dedup"
  awk -F'\t' '$2 != "host"' "$out/refset.tsv.dedup" > "$out/refset_nohost.tsv"
  rm -f "$out/refset.tsv.part"; mv "$out/accessions.part" "$out/accessions.tsv"
  echo "refset_v2 = refset_taxa.tsv + refset_taxa_extra.tsv + refset_taxa_fungi.tsv (listed taxa only), merged $(date -u +%F); see docs/refset_v2_core_nt_check.pdf" > "$out/SOURCE.txt"
  mv "$out/refset.tsv.dedup" "$out/refset.tsv"
  log "refset_v2 genome set: $(wc -l < "$out/refset.tsv") genomes ($(cut -f2 "$out/refset.tsv" | sort | uniq -c | tr -s ' ' | paste -sd,))"
}
refset_v2() { refset_v2_genomes; build_refdb refset_v2 "$DB/refset_v2_genomes/refset.tsv" "$DB/refset_v2_genomes"; }
refset_v2_nohost() { refset_v2_genomes; build_refdb refset_v2_nohost "$DB/refset_v2_genomes/refset_nohost.tsv" "$DB/refset_v2_genomes"; }

# ---- refset_v3: host corrected to Kappaphycus --------------------------------------------------------------
# host_check (2026-12-19) found the sequenced host is Kappaphycus (red alga, Solieriaceae), not Ulva.
# refset_v3 = refset_v2 rows (Ulva "host" -> "algae") + bin/refset_v3_add.tsv nuclear genomes (from
# $DB/host_candidates, md5-verified by bin/host_check_rhodophyta.sh) + organelle panels split per taxid
# (panels/red_organelles, panels/green_organelles, panels/host_extra): Solieriaceae = host, all others = algae.
# One refset row per organelle taxid (ORG_<taxid>). Since 2026-12-20 green organelles are included, so every
# candidate host (Kappaphycus, Caulerpa, Ulva) has nuclear + plastid + mitochondrial references where NCBI has them.
# candidates.tsv: the rows of the candidate host genera (Solieriaceae, Ulva, Caulerpa), for standard_host.
refset_v3_genomes() {
  local out="$DB/refset_v3_genomes" H="$DB/host_candidates" P f acc group taxid name
  [[ -s "$out/refset.tsv" ]] && { log "refset_v3 genome set exists ($(wc -l < "$out/refset.tsv"))"; return; }
  refset_v2_genomes
  for P in red_organelles/red_organelles green_organelles/green_organelles host_extra/host_extra; do
    [[ -s "$DB/panels/$P.fa" && -s "$DB/panels/$P.tsv" ]] || { log "refset_v3: $DB/panels/$P.{fa,tsv} missing"; exit 1; }
  done
  rm -rf "$out"; mkdir -p "$out/genomes" "$out/proteins"
  awk -F'\t' 'BEGIN { OFS = "\t" } $2 == "host" { $2 = "algae" } 1' "$DB/refset_v2_genomes/refset.tsv" > "$out/refset.tsv.part"
  for f in "$DB/refset_v2_genomes/genomes/"*.fna; do ln -s "$(readlink -f "$f")" "$out/genomes/"; done
  for f in "$DB/refset_v2_genomes/proteins/"*.faa; do [[ -e "$f" ]] && ln -s "$(readlink -f "$f")" "$out/proteins/"; done
  while IFS=$'\t' read -r acc group taxid name; do
    [[ -z "$acc" || "$acc" == \#* ]] && continue
    [[ -e "$H/$acc.ok" ]] || { log "refset_v3: $H/$acc.ok missing (bin/host_check_rhodophyta.sh downloads it)"; exit 1; }
    zcat "$H/$acc.fna.gz" > "$out/genomes/$acc.fna"
    printf '%s\t%s\t%s\t%s\n' "$acc" "$group" "$taxid" "$acc" >> "$out/refset.tsv.part"
  done < "$REPO/bin/refset_v3_add.tsv"
  # organelles: taxid -> host if its lineage has Solieriaceae, else algae
  for P in red_organelles/red_organelles green_organelles/green_organelles host_extra/host_extra; do
    awk -v o="$out/genomes" 'NR == FNR { split($0, f, "\t"); t[f[1]] = f[2]; next }
      /^>/ { split(substr($0, 2), w, " "); if (cur != "") close(cur); cur = (w[1] in t) ? o "/ORG_" t[w[1]] ".fna" : "" }
      cur != "" { print >> cur }' "$DB/panels/$P.tsv" "$DB/panels/$P.fa"
    cut -f2 "$DB/panels/$P.tsv"
  done | sort -u | "$BASE/envs/env-taxa/bin/taxonkit" lineage --data-dir "$DB/taxonomy" | \
    awk -F'\t' 'BEGIN { OFS = "\t" } $2 != "" { g = ($2 ~ /;Solieriaceae;/) ? "host" : "algae"; print "ORG_" $1, g, $1, "ORG_" $1 }' > "$out/organelles.tsv"
  cat "$out/organelles.tsv" >> "$out/refset.tsv.part"
  for f in $(cut -f1 "$out/refset.tsv.part"); do [[ -s "$out/genomes/$f.fna" ]] || { log "refset_v3: no genome for $f"; exit 1; }; done
  awk -F'\t' '$2 != "host"' "$out/refset.tsv.part" > "$out/refset_nohost.tsv"
  # candidate host genera (all genome types): Solieriaceae, Ulva, Caulerpa
  awk -F'\t' '$2 == "host" || $2 == "algae" {print $3}' "$out/refset.tsv.part" | sort -u | \
    "$BASE/envs/env-taxa/bin/taxonkit" lineage --data-dir "$DB/taxonomy" | awk -F'\t' '$2 ~ /;(Solieriaceae|Ulva|Caulerpa);/ {print $1}' | \
    awk -F'\t' 'NR == FNR { c[$1] = 1; next } ($2 == "host" || $2 == "algae") && ($3 in c)' - "$out/refset.tsv.part" > "$out/candidates.tsv"
  echo "refset_v3 = refset_v2 (Ulva host -> algae) + bin/refset_v3_add.tsv + panels/{red_organelles,green_organelles,host_extra} per taxid (Solieriaceae = host), merged $(date -u +%F); host = Kappaphycus etc. per host_check 2026-12-19" > "$out/SOURCE.txt"
  mv "$out/refset.tsv.part" "$out/refset.tsv"
  log "refset_v3 genome set: $(wc -l < "$out/refset.tsv") rows ($(cut -f2 "$out/refset.tsv" | sort | uniq -c | tr -s ' ' | paste -sd,)); candidates.tsv $(wc -l < "$out/candidates.tsv") rows"
}
refset_v3() { refset_v3_genomes; BUILD_TOOLS="${BUILD_TOOLS:-kraken2}" build_refdb refset_v3 "$DB/refset_v3_genomes/refset.tsv" "$DB/refset_v3_genomes"; }
refset_v3_nohost() { refset_v3_genomes; BUILD_TOOLS="${BUILD_TOOLS:-kraken2}" build_refdb refset_v3_nohost "$DB/refset_v3_genomes/refset_nohost.tsv" "$DB/refset_v3_genomes"; }

# ---- core_nt_host: core_nt + candidate host sequences, as a BLAST alias -----------------------------------
# core_nt is not changed (263 GB, prebuilt): a small database "candidates" (sequence IDs cand_<accession>, NCBI taxid
# per sequence via -taxid_map, so hits carry staxids like core_nt's own) is searched together with it through the
# alias core_nt_host.nal. taxdb files are linked in, because main.nf sets BLASTDB to the alias folder.
core_nt_host() {
  local out="$R/core_nt_host/search" C="$DB/refset_v3_genomes/candidates.tsv" G="$DB/refset_v3_genomes/genomes"
  local X="$BASE/envs/env-analysis/bin" name group taxid acc f
  [[ -s "$out/core_nt_host.nal" ]] && { log "core_nt_host exists"; return; }
  [[ -s "$R/core_nt/search/core_nt.nal" ]] || { log "core_nt_host: $R/core_nt/search/core_nt.nal missing"; exit 1; }
  refset_v3_genomes
  rm -rf "$out"; mkdir -p "$out"; : > "$out/candidates.taxid_map"     # appended per genome below (>>)
  log "core_nt_host: candidate host sequences ($(wc -l < "$C") sets from $C)"
  while IFS=$'\t' read -r name group taxid acc; do
    awk -v t="$taxid" -v map="$out/candidates.taxid_map" '
      /^>/ { split(substr($0, 2), w, " "); id = "cand_" w[1]; keep = !(id in seen); seen[id] = 1
             if (keep) { print ">" id " " substr($0, 2); print id "\t" t >> map } next }
      keep' "$G/$name.fna"
  done < "$C" > "$out/candidates.fa"
  log "core_nt_host: $(grep -c '>' "$out/candidates.fa") sequences, $(grep -v '>' "$out/candidates.fa" | tr -d '\n' | wc -c) bp"
  "$X/makeblastdb" -in "$out/candidates.fa" -dbtype nucl -parse_seqids -taxid_map "$out/candidates.taxid_map" \
    -blastdb_version 5 -title "FYP candidate host sequences (Solieriaceae, Ulva, Caulerpa; nuclear + organelles)" \
    -out "$out/candidates" || { log "core_nt_host: makeblastdb failed"; exit 1; }
  [[ "$(grep -c '>' "$out/candidates.fa")" == "$(wc -l < "$out/candidates.taxid_map")" ]] || { log "core_nt_host: taxid map does not cover every sequence"; exit 1; }
  for f in taxdb.btd taxdb.bti taxonomy4blast.sqlite3; do ln -sf "$R/core_nt/search/$f" "$out/$f"; done
  "$X/blastdb_aliastool" -dblist "$R/core_nt/search/core_nt $out/candidates" -dbtype nucl \
    -title "core_nt + FYP candidate host sequences" -out "$out/core_nt_host" || { log "core_nt_host: alias failed"; exit 1; }
  echo "core_nt_host = $R/core_nt/search/core_nt (unchanged) + candidates (refset_v3_genomes/candidates.tsv: $(wc -l < "$C") sets, Solieriaceae + Ulva + Caulerpa, nuclear + plastid + mitochondrial), built $(date -u +%F) with $("$X/makeblastdb" -version | head -1)" > "$out/SOURCE.txt"
  log "core_nt_host: done ($("$X/blastdbcmd" -db "$out/core_nt_host" -info | grep -m1 'sequences'))"
}

# ---- standard_host: official Kraken2 recipes rebuilt + the Kappaphycus host ---------------------------------
# The prebuilt standard_8gb / standard_16gb / pluspfp_16gb hold only the finished index, so a host cannot be added.
# Rebuilt here from one shared download ($R/_k2_refseq) with the official libraries and size caps (k2_*_20261022:
# table capacity 2e9 cells = 8e9 bytes), plus the refset_v3 "host" rows as library/added. Each database links the
# shared taxonomy + the libraries it needs, then k2 build + bracken-build -l 150 (main.nf params.bracken.read_len).
# k2 through bin/k2_resume.py: NCBI downloads resume from the last byte after a dropped connection (HTTPS byte
# ranges; FTP with K2_PROTOCOL=ftp, but FTP data arrives altered on this network, see the script), are written to
# .part and kept only after size + NCBI MD5 checks, and have a 300 s timeout per connection.
k2t() { "$BASE/envs/env-classify/bin/python" "$REPO/bin/k2_resume.py" "$@"; }
standard_host() {
  local L="$R/_k2_refseq" K=k2t lib spec name size libs d acc taxid
  export PATH="$BASE/envs/env-classify/bin:$PATH"
  refset_v3_genomes
  mkdir -p "$L"
  # --skip-maps: only the 39 MB taxonomy tree. The multi-GB accession2taxid maps are not needed (every library
  # prelim_map line is TAXID-type; checked before the build) and k2 cannot resume them after a dropped connection.
  # A step that fails 5 times stops the run (exit 1): the restart loop / watchdog retries it; nothing is skipped.
  if [[ ! -e "$L/.done_taxonomy" ]]; then
    log "standard_host: taxonomy (--skip-maps)"
    retry "$K" download-taxonomy --db "$L" --skip-maps || { log "standard_host: taxonomy failed"; exit 1; }
    touch "$L/.done_taxonomy"
  fi
  for lib in archaea bacteria viral plasmid human UniVec_Core protozoa fungi plant; do
    [[ -e "$L/.done_$lib" ]] && continue
    log "standard_host: library $lib"
    retry "$K" download-library --db "$L" --library "$lib" --threads 16 --resume || { log "standard_host: library $lib failed"; exit 1; }
    touch "$L/.done_$lib"
  done
  if [[ ! -e "$L/.done_candidates" ]]; then
    log "standard_host: candidate host sequences (refset_v3_genomes/candidates.tsv: Solieriaceae, Ulva, Caulerpa; nuclear + organelles)"
    rm -rf "$L/library/added"
    awk -F'\t' '{print $1 "\t" $3}' "$DB/refset_v3_genomes/candidates.tsv" | while IFS=$'\t' read -r acc taxid; do
      sed "s/^>/>kraken:taxid|$taxid|/" "$DB/refset_v3_genomes/genomes/$acc.fna"; done > "$L/host_additions.fa"
    "$K" add-to-library --db "$L" --files "$L/host_additions.fa" --threads 16 || { log "standard_host: add-to-library failed"; exit 1; }
    touch "$L/.done_candidates"
  fi
  for lib in taxonomy archaea bacteria viral plasmid human UniVec_Core protozoa fungi plant candidates; do
    [[ -e "$L/.done_$lib" ]] || { log "standard_host: $lib not finished; not building"; exit 1; }
  done
  if grep -qs '^ACCNUM' "$L"/library/*/prelim_map*.txt; then
    log "standard_host: some library sequences need accession2taxid maps (ACCNUM lines); not building"; exit 1
  fi
  for spec in "standard_8gb_host:8000000000:archaea bacteria viral plasmid human UniVec_Core added" \
              "standard_16gb_host:16000000000:archaea bacteria viral plasmid human UniVec_Core added" \
              "pluspfp_16gb_host:16000000000:archaea bacteria viral plasmid human UniVec_Core protozoa fungi plant added"; do
    IFS=: read -r name size libs <<< "$spec"; d="$R/$name/kraken2"
    if [[ ! -s "$d/hash.k2d" || ! -e "$d/.done_build" ]]; then
      log "$name: build (--max-db-size $size; $libs)"
      rm -rf "$d"; mkdir -p "$d/library"; ln -s "$L/taxonomy" "$d/taxonomy"
      for lib in $libs; do ln -s "$L/library/$lib" "$d/library/$lib"; done
      "$K" build --db "$d" --threads 48 --max-db-size "$size" || { log "$name: build failed"; exit 1; }
      touch "$d/.done_build"
    fi
    if [[ ! -s "$d/database150mers.kmer_distrib" ]]; then
      log "$name: bracken-build -l 150"
      bracken-build -d "$d" -t 48 -k 35 -l 150 || { log "$name: bracken-build failed"; exit 1; }
      rm -f "$d/database.kraken"
    fi
    echo "Kraken2 $name: official recipe ($libs; --max-db-size $size) from $L downloaded by k2 $(kraken2 --version | head -1 | awk '{print $NF}'), + candidate host rows (refset_v3_genomes/candidates.tsv: Solieriaceae, Ulva, Caulerpa; nuclear + plastid + mitochondrial), built $(date -u +%F). Downloaded: $(cd "$L" && for f in .done_*; do printf '%s %s; ' "${f#.done_}" "$(date -u -r "$f" +%F)"; done)" > "$d/SOURCE.txt"
    log "$name: done ($(du -sh "$d/hash.k2d" | cut -f1))"
  done
}

standard_greenalgae() {   # Kraken2 Standard, no size cap, + Chlorophyta genomes (all GenBank/RefSeq levels) + organelles
  local d="$R/standard_greenalgae/kraken2" K="$BASE/envs/env-classify/bin/k2" lib
  [[ -s "$d/hash.k2d" ]] && { log "standard_greenalgae/kraken2 exists"; return; }
  organelles
  mkdir -p "$d"
  export PATH="$BASE/envs/env-classify/bin:$PATH"
  [[ -s "$d/taxonomy/nodes.dmp" ]] || { log "standard_greenalgae: taxonomy"; retry "$K" download-taxonomy --db "$d"; }
  for lib in archaea bacteria viral plasmid human UniVec_Core; do
    [[ -e "$d/.done_$lib" ]] && continue
    log "standard_greenalgae: library $lib"
    retry "$K" download-library --db "$d" --library "$lib" --threads 16 --resume && touch "$d/.done_$lib"
  done
  if [[ ! -e "$d/.done_chlorophyta" ]]; then
    log "standard_greenalgae: Chlorophyta (taxid 3041) genomes, RefSeq + GenBank, all assembly levels"
    retry "$K" download-library --db "$d" --taxid 3041 --assembly-source all \
      --assembly-levels chromosome complete_genome scaffold contig --threads 16 --resume && touch "$d/.done_chlorophyta"
  fi
  if [[ ! -e "$d/.done_organelles" ]]; then
    log "standard_greenalgae: green-algal organelles"
    "$K" add-to-library --db "$d" --files "$DB/panels/green_organelles/green_organelles.kraken.fa" --threads 16 && touch "$d/.done_organelles"
  fi
  log "standard_greenalgae: build (no --max-db-size)"
  "$K" build --db "$d" --threads 48
  echo "Kraken2 Standard (archaea bacteria viral plasmid human UniVec_Core) + Chlorophyta (3041, refseq+genbank, all levels) + panels/green_organelles, uncapped, built $(date -u +%F) with k2 $("$BASE/envs/env-classify/bin/kraken2" --version | head -1)" > "$d/SOURCE.txt"
  log "standard_greenalgae: done ($(du -sh "$d/hash.k2d" | cut -f1))"
}

case "${1:-}" in
  refset|refset_nohost|host_ref) "$1" "${2:-}" ;;
  kraken2) kraken2 ;;
  core_nt) core_nt ;;
  organelles|contaminants|standard_greenalgae) "$1" ;;
  extra_bacteria|fungi) "$1" "${2:-}" ;;
  refset_v2|refset_v2_nohost|refset_v3|refset_v3_nohost|standard_host|core_nt_host) "$1" ;;
  gaps) organelles; contaminants; extra_bacteria "${2:-}"; standard_greenalgae ;;
  all) kraken2; fetch_refset "${2:-}"; host_ref "${2:-}"; refset "${2:-}"; refset_nohost "${2:-}" ;;
  *) sed -n '2,38p' "$0"; exit 2 ;;
esac
log "finished: $1"
