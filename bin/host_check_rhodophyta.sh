#!/usr/bin/env bash
# Host check: is the "seaweed" host a red alga (Kappaphycus / Eucheuma, family Solieriaceae) rather than Ulva?
# Evidence that started this (2026-12-18): 250 core_nt best hits to Kappaphycus plastid genomes, zero Chlorophyta.
#
# 1) Downloads all Solieriaceae nuclear assemblies on NCBI + 2 other red algae + rice (contaminant control).
# 2) Builds one competitive minimap2 index with those + the 15 refset_v2 host (Ulva) / algae genomes,
#    so each read lands on its best-matching genome.
# 3) Maps Dorado SUP reads (trim=none): Q0 (all reads), Q9 passed vs failed, and the core_nt no-hit reads.
# 4) bin/host_check_summary.py -> per read set: share of reads / bases per genome and per group.
# Detached:  setsid nohup bin/host_check_rhodophyta.sh > ~/dna_data/FYP/host_check/run.log 2>&1 < /dev/null &
set -euo pipefail
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
FYP=/home/induwara/dna_data/FYP
W=$FYP/host_check
G=$FYP/databases/host_candidates
ENVS="${FYP_CONDA_BASE:-$HOME/anaconda3}/envs"
A=$ENVS/env-analysis/bin
MM=$ENVS/env-align/bin/minimap2
TK=$ENVS/env-taxa/bin/taxonkit
TAX=$FYP/databases/taxonomy
THREADS=32
export TMPDIR=$HOME/tmp
mkdir -p "$W" "$G" "$TMPDIR"
log() { echo "[$(date '+%F %T')] [host_check] $*"; }

# accession <tab> group <tab> label
cat > "$G/candidates.tsv" <<'EOF'
GCA_002205965.3	solieriaceae	Kappaphycus alvarezii
GCA_043790055.1	solieriaceae	Kappaphycus striatus
GCA_054131385.1	solieriaceae	Eucheuma denticulatum
GCA_982557675.1	solieriaceae	Meristiella gelidium
GCA_032355985.1	solieriaceae	Sarcodiotheca gaudichaudii
GCF_000350225.1	other_red_algae	Chondrus crispus
GCA_003194525.1	other_red_algae	Gracilariopsis chorda
GCF_034140825.1	land_plants	Oryza sativa Japonica
GCA_061099435.1	caulerpa	Caulerpa racemosa
GCA_046862455.1	caulerpa	Caulerpa lentillifera
EOF

# ---- 1) download: NCBI FTP genomic.fna.gz with curl resume, checked against NCBI's md5 and assembly length ----
# (2026-12-19) The first version used `datasets rehydrate`, whose single stream cannot resume: every file was
# cut off by an NCBI "unexpected EOF" (13-89% complete) and kept, because only non-emptiness was checked.
# Now a genome counts as done only when $acc.ok exists: md5 matches md5checksums.txt AND the summed sequence
# length is NCBI's totalSequenceLength (nuclear) up to +2% (organelles in the FTP file). Files without $acc.ok are deleted and fetched again.
FTP=https://ftp.ncbi.nlm.nih.gov/genomes/all
CURL=(curl -fsSL --retry 20 --retry-delay 30 --retry-all-errors --connect-timeout 60 --speed-limit 500 --speed-time 300)
expected_len() {   # NCBI totalSequenceLength, from the dehydrated zip's report or `datasets summary`
  local acc=$1 j
  j="$(find "$G/zips/$acc" -name assembly_data_report.jsonl 2>/dev/null | head -1)"
  if [[ -s "$j" ]]; then head -1 "$j"
  else "$A/datasets" summary genome accession "$acc" --as-json-lines 2>/dev/null | head -1; fi | \
    "$A/python" -c 'import json,sys; d=json.loads(sys.stdin.read()); s=d.get("assemblyStats") or d["assembly_stats"]; print(s.get("totalSequenceLength") or s["total_sequence_length"])'
}
ftp_dir() {        # list the accession's FTP folder; the assembly folder name is <acc>_<asm name>
  local acc=$1 n=${1:4:9} par
  par="$FTP/${acc:0:3}/${n:0:3}/${n:3:3}/${n:6:3}"
  echo "$par/$("${CURL[@]}" "$par/" | grep -o "href=\"${acc}_[^\"/]*" | head -1 | cut -d'"' -f2)"
}
fetch_genome() {   # acc label -> $G/$acc.fna.gz + $G/$acc.ok
  local acc=$1 label=$2 out="$G/$1.fna.gz" exp dir url md5 got len try
  [[ -s "$G/$acc.ok" && -s "$out" ]] && { log "have $acc ($label), verified"; return 0; }
  rm -f "$G/$acc.ok"
  for try in $(seq 1 30); do
    exp="$(expected_len "$acc" || true)"; dir="$(ftp_dir "$acc" || true)"
    if [[ -z "$exp" || "$dir" == */ ]]; then log "  $acc: NCBI lookup failed (try $try/30)"; sleep 60; continue; fi
    url="$dir/$(basename "$dir")_genomic.fna.gz"
    md5="$("${CURL[@]}" "$dir/md5checksums.txt" | awk -v f="$(basename "$dir")_genomic.fna.gz" '$2 ~ "/"f"$" {print $1}' || true)"
    [[ -z "$md5" ]] && { log "  $acc: md5 list failed (try $try/30)"; sleep 60; continue; }
    [[ -s "$out.part" ]] || { [[ -s "$out" ]] && mv "$out" "$out.part"; }   # resume an earlier attempt
    # no curl --retry here: a curl-internal retry rewinds the file to where that curl call started
    # (seen 2026-12-19: 18.5 MB fell back to 6 MB). Each new call resumes from the current file size.
    for i in $(seq 1 300); do
      curl -fsSL --connect-timeout 60 --speed-limit 500 --speed-time 300 -C - -o "$out.part" "$url" && break
      sleep 10
    done
    got="$(md5sum < "$out.part" | cut -d' ' -f1)"
    if [[ "$got" != "$md5" ]]; then
      log "  $acc: md5 mismatch after try $try/30 ($(du -h "$out.part" | cut -f1)); resuming"
      # a complete-size file with the wrong md5 is corrupt: start over
      [[ "$(stat -c %s "$out.part")" -ge "$("${CURL[@]}" -I "$url" | awk 'tolower($1)=="content-length:"{print $2+0}' | tail -1)" ]] 2>/dev/null && rm -f "$out.part"
      sleep 30; continue
    fi
    len="$(zcat "$out.part" | grep -v '^>' | tr -d '\n\r' | wc -c)"
    # md5 proves the file is complete; the length check guards against the wrong assembly. NCBI's
    # totalSequenceLength leaves out organelles, which the FTP file can include (Chondrus: +180,086 bp plastid).
    if (( len < exp || len > exp + exp / 50 )); then
      log "  $acc: length $len outside NCBI $exp .. +2%; refetching"; rm -f "$out.part"; continue
    fi
    mv "$out.part" "$out"
    printf 'url\t%s\nmd5\t%s\nlength\t%s\nverified_utc\t%s\n' "$url" "$md5" "$len" "$(date -u +%FT%TZ)" > "$G/$acc.ok"
    log "  done $acc ($label): $len bp, md5 ok"; return 0
  done
  log "  giving up on $acc ($label)"; return 1
}
# all genomes in parallel (each connection is slow; NCBI drops connections often)
pids=()
while IFS=$'\t' read -r acc group label; do
  [[ -s "$G/$acc.ok" ]] || log "download $acc ($label)"
  fetch_genome "$acc" "$label" & pids+=($!)
done < "$G/candidates.tsv"
fail=0; for p in "${pids[@]}"; do wait "$p" || fail=1; done
(( fail )) && { log "some genomes could not be verified; stopping (the watchdog will restart)"; exit 1; }

# ---- 1b) organelle panels: red algae (built here, same query as the green panel) + green (existing) ----
# Plastid / mitochondrial reads can only compete fairly if both lineages' organelles are in the index.
RP=$FYP/databases/panels/red_organelles
GP=$FYP/databases/panels/green_organelles
if [[ ! -s "$RP/red_organelles.fa" ]]; then
  mkdir -p "$RP"   # partial files go under $W, which the watchdog watches for progress
  q='txid2763[Organism:exp] AND (chloroplast[filter] OR plastid[filter] OR mitochondrion[filter]) AND 10000:3000000[SLEN] AND ("complete genome"[Title] OR "complete sequence"[Title]) NOT refseq[filter]'
  echo "$q" > "$RP/query.txt"
  for try in $(seq 1 20); do
    n="$("$A/esearch" -db nuccore -query "$q" 2>/dev/null | "$A/xtract" -pattern ENTREZ_DIRECT -element Count 2>/dev/null || true)"
    [[ "$n" =~ ^[0-9]+$ && "$n" -gt 0 ]] || { log "red_organelles: count failed (try $try/20)"; sleep 60; continue; }
    "$A/esearch" -db nuccore -query "$q" 2>/dev/null | "$A/efetch" -format docsum 2>/dev/null | \
      "$A/xtract" -pattern DocumentSummary -element AccessionVersion TaxId Genome Slen Organism Title > "$W/red_organelles.table.part" 2>/dev/null || true
    [[ "$(wc -l < "$W/red_organelles.table.part")" -eq "$n" ]] || { log "red_organelles: table $(wc -l < "$W/red_organelles.table.part")/$n (try $try/20)"; sleep 60; continue; }
    cut -f1 "$W/red_organelles.table.part" | "$A/efetch" -db nuccore -format fasta > "$W/red_organelles.fa.part" 2>/dev/null || true
    [[ "$(grep -c '^>' "$W/red_organelles.fa.part")" -eq "$n" ]] || { log "red_organelles: fasta $(grep -c '^>' "$W/red_organelles.fa.part")/$n (try $try/20)"; sleep 60; continue; }
    mv "$W/red_organelles.table.part" "$RP/red_organelles.tsv"; mv "$W/red_organelles.fa.part" "$RP/red_organelles.fa"
    { echo "NCBI nuccore via EDirect, $(date -u +%F); columns of red_organelles.tsv: accession taxid genome length organism title"
      echo "query: $q"; (cd "$RP" && md5sum red_organelles.fa); } > "$RP/SOURCE.txt"
    log "red_organelles: $n genomes"; break
  done
  [[ -s "$RP/red_organelles.fa" ]] || { log "red_organelles: giving up; stopping (the watchdog will restart)"; exit 1; }
fi

# ---- 2) combined, labelled reference: header = accession|group|label|original_id ----
REF=$W/ref/host_candidates.fa
IDX=$W/ref/host_candidates.mmi
mkdir -p "$W/ref"
if [[ ! -s "$IDX" ]]; then
  : > "$W/ref/genomes.tsv"
  while IFS=$'\t' read -r acc group label; do
    [[ -s "$G/$acc.fna.gz" ]] && printf '%s\t%s\t%s\t%s\n' "$acc" "$group" "$label" "$G/$acc.fna.gz" >> "$W/ref/genomes.tsv"
  done < "$G/candidates.tsv"
  # refset_v2 host (Ulva) + algae genomes already on disk; species names from the local taxonomy
  awk -F'\t' '$2=="host"||$2=="algae"' $FYP/databases/refset_v2_genomes/refset.tsv | while IFS=$'\t' read -r acc grp taxid _; do
    f="$FYP/databases/refdb/refset_v2/_prep/genomes/$acc.fna"
    [[ -s "$f" ]] || { log "missing local genome $f"; continue; }
    name="$(echo "$taxid" | "$TK" lineage --data-dir "$TAX" -n 2>/dev/null | cut -f3)"
    [[ "$grp" == host ]] && grp=ulva
    printf '%s\t%s\t%s\t%s\n' "$acc" "$grp" "$name" "$f" >> "$W/ref/genomes.tsv"
  done
  printf 'red_organelles\tred_organelles\tpanel\t%s\n' "$RP/red_organelles.fa" >> "$W/ref/genomes.tsv"
  printf 'green_organelles\tgreen_organelles\tpanel\t%s\n' "$GP/green_organelles.fa" >> "$W/ref/genomes.tsv"
  log "reference: $(wc -l < "$W/ref/genomes.tsv") genomes"
  : > "$REF"
  while IFS=$'\t' read -r acc group label f; do
    if [[ "$label" == panel ]]; then   # one label per organelle genome: <accession>|<panel>|<Organism>_<genome>
      awk -F'\t' -v g="$group" 'NR==FNR {l=$5"_"$3; gsub(/[ |]/,"_",l); lab[$1]=l; next}
        /^>/ {split($0, w, " "); a=substr(w[1], 2); print ">" a "|" g "|" lab[a] "|" a; next} {print}' "${f%.fa}.tsv" "$f" >> "$REF"
      continue
    fi
    lab="$(echo "$label" | tr ' |' '__')"
    { [[ "$f" == *.gz ]] && zcat "$f" || cat "$f"; } | awk -v p="$acc|$group|$lab|" '/^>/{sub(/^>/, ">" p)} {print}' >> "$REF"
  done < "$W/ref/genomes.tsv"
  log "indexing $(du -h "$REF" | cut -f1)"
  "$MM" -x map-ont -I 16G -t $THREADS -d "$IDX" "$REF" 2> "$W/ref/index.log"
fi

# ---- 3) reads ----
OUT=$FYP/outputs
SUP="$OUT/basecaller=dorado-0.9.6/model=sup/trim=none/qfilter=meanerr"
R=$W/reads; mkdir -p "$R"
cp -f "$SUP/minq=0/minlen=0/passed.fastq.gz" "$R/q0_all.fastq.gz"
cp -f "$SUP/minq=9/minlen=0/passed.fastq.gz" "$R/q9_passed.fastq.gz"
cp -f "$SUP/minq=9/minlen=0/failed.fastq.gz" "$R/q9_failed.fastq.gz"
# core_nt no-hit reads (the 2,000-read BLAST subsamples at Q9 that matched nothing in core_nt)
BL="$SUP/minq=9/minlen=0/analysis=blast/blast_tool=megablast/refdb=core_nt"
for rs in passed failed; do
  awk -F'\t' -v rs=$rs 'NR>1 && $1==rs {print $2}' "$BL/best_hits.tsv" > "$R/corent_hit_ids_$rs.txt"
  "$ENVS/env-qc/bin/seqkit" grep -v -f "$R/corent_hit_ids_$rs.txt" "$BL/$rs.sub.fa" > "$R/q9_${rs}_corent_nohit.fa"
done

M=$W/paf; mkdir -p "$M"
for f in "$R"/q0_all.fastq.gz "$R"/q9_passed.fastq.gz "$R"/q9_failed.fastq.gz "$R"/q9_*_corent_nohit.fa; do
  n="$(basename "$f")"; n="${n%%.*}"
  [[ -s "$M/$n.paf" ]] && continue
  log "map $n"
  "$MM" -x map-ont --secondary=no -t $THREADS "$IDX" "$f" > "$M/$n.paf.part" 2> "$M/$n.log" && mv "$M/$n.paf.part" "$M/$n.paf"
done

# ---- 4) summary ----
log "summary"
"$A/python" "$REPO/bin/host_check_summary.py" --paf-dir "$M" --reads-dir "$R" --genomes "$W/ref/genomes.tsv" --out "$W/summary"
{
  echo "host check: Solieriaceae + red algae + rice nuclear genomes (md5 + length verified, see databases/host_candidates/*.ok), red + green organelle panels, refset_v2 Ulva/algae; competitive minimap2 map-ont"
  echo "minimap2: $("$MM" --version); index $IDX"
  echo "reads: Dorado 0.9.6 SUP, trim none, meanerr Q0 (all) and Q9 passed/failed; core_nt no-hit subsamples"
  echo "filter: primary, block >= 200 bp, identity (matches/block) >= 0.80; best hit per read"
  echo "date: $(date -u +%FT%TZ)"
} > "$W/summary/SOURCE.txt"
touch "$W/HOST_CHECK_DONE"
log "done -> $W/summary"
