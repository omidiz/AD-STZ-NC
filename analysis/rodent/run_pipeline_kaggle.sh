#!/bin/bash
# Whole rodent-arm pipeline in one go, for a Kaggle "Save & Run All (Commit)" run (no browser needed; up to 12 h).
# Steps: environment -> C2b download -> C3b -> C4a / C4c / C4b / C4g -> C4e -> C5 (voom + camera) -> C5b (DESeq2 sensitivity) -> C7 -> C6 audit -> C8 -> C8b pathways -> C7/C8 with DESeq2
# -> C9 figures -> git push of the reports and figures.
# Every step writes its log to /kaggle/working/logs (saved with the notebook version) and the run goes on after a failed step.
# Usage (from a notebook cell, after cloning the repository into /kaggle/temp/AD-STZ-NC):
#   !bash /kaggle/temp/AD-STZ-NC/analysis/rodent/run_pipeline_kaggle.sh
set -u
cd "$(dirname "$0")/../.."
# What this run does is set in analysis/rodent/NEXT_RUN (committed with the code): 'pipeline' (this script) or
# 'fastq <priorities> <shard>' (FASTQ stage, run_fastq_kaggle.sh). The notebook cell stays the same.
read -r MODE PRI SHD < analysis/rodent/NEXT_RUN 2>/dev/null || MODE=pipeline
if [ "${MODE:-pipeline}" = "fastq" ]; then PRIORITY="${PRI:-1,2,3}" SHARD="${SHD:-}" exec bash analysis/rodent/run_fastq_kaggle.sh; fi
LOG=/kaggle/working/logs; mkdir -p "$LOG"
step() { echo; echo "=== $(date '+%H:%M') $1"; }

step "setup"
mkdir -p /kaggle/temp/ndad_data /kaggle/working/ndad_cells
ln -sfn /kaggle/temp/ndad_data ~/ndad_data
ln -sfn /kaggle/working/ndad_cells /kaggle/temp/ndad_data/cells
for d in meta meta_deseq2 overlap overlap_deseq2 meta_L2 meta_L3 overlap_L2 overlap_L3 pathways pathways_L2 pathways_L3 rrho rrho_L2 rrho_L3 network; do  # gene-level signature and overlap tables: kept in the version output too
  mkdir -p /kaggle/working/ndad_results/$d
  [ -L /kaggle/temp/ndad_data/$d ] || rm -rf /kaggle/temp/ndad_data/$d
  ln -sfn /kaggle/working/ndad_results/$d /kaggle/temp/ndad_data/$d
done
# No download may hold the run: on 2026-11-12 a run sat in this step for more than six hours and gave nothing.
#   curl (also the calls inside the Python and R steps): give up a connection after 30 s, and a transfer slower than 1 kB/s for 2 min
#   pip / micromamba: a time limit per attempt, a few attempts ('create -y' writes over what a stopped attempt left)
printf 'connect-timeout = 30\nspeed-limit = 1000\nspeed-time = 120\n' > ~/.curlrc
try() {  # try <attempts> <seconds> <command ...>
  local n=$1 t=$2 i; shift 2
  for i in $(seq 1 "$n"); do timeout "$t" "$@" && return 0; echo "   attempt $i of $n failed or ran out of time: $1 ${2:-} ${3:-}"; sleep 15; done
  return 1
}
MM=/kaggle/temp/bin/micromamba
get_mm() { cd /kaggle/temp && curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba; }
make_r() {
  $MM create -y -q -p /kaggle/temp/renv -c conda-forge -c bioconda r-base=4.3 \
    bioconductor-limma bioconductor-edger bioconductor-oligo bioconductor-experimenthub bioconductor-summarizedexperiment \
    r-data.table r-r.utils r-biocmanager > "$LOG/r_install.log" 2>&1
}
export -f get_mm make_r; export MM LOG
try 3 300 pip install -q xlrd python-calamine; echo "   $(date '+%H:%M') python packages done"
if [ ! -x /kaggle/temp/renv/bin/Rscript ]; then
  try 4 300 bash -c get_mm; echo "   $(date '+%H:%M') micromamba $([ -x $MM ] && echo ready || echo MISSING)"
  try 3 2400 bash -c make_r; echo "   $(date '+%H:%M') R environment $([ -x /kaggle/temp/renv/bin/Rscript ] && echo ready || echo MISSING)"
fi
if [ ! -x /kaggle/temp/renv/bin/Rscript ]; then  # nothing after this step can run without R: stop at once, with the reason in the log
  echo "R could not be installed (see r_install.log in the notebook output): run stopped. Start the notebook again."; tail -5 "$LOG/r_install.log"; exit 1
fi
for pd in pd.mouse430.2 pd.mogene.1.0.st.v1 pd.mogene.2.0.st pd.clariom.s.mouse pd.moex.1.0.st.v1 pd.mg.u74av2 pd.mouse430a.2 \
          pd.ragene.1.0.st.v1 pd.rat230.2 pd.mogene.1.1.st.v1; do  # Affymetrix design packages (missing ones are skipped)
  timeout 600 $MM install -y -q -p /kaggle/temp/renv -c conda-forge -c bioconda "bioconductor-$pd" >> "$LOG/r_install.log" 2>&1 \
    || echo "no conda package for $pd (or no answer in 10 min)" >> "$LOG/r_install.log"
done
echo "   $(date '+%H:%M') array design packages done"
$MM list -p /kaggle/temp/renv 2>/dev/null | grep -q "r-wgcna" || \
  timeout 1200 $MM install -y -q -p /kaggle/temp/renv -c conda-forge -c bioconda r-wgcna >> "$LOG/r_install.log" 2>&1
echo "   $(date '+%H:%M') WGCNA $(/kaggle/temp/renv/bin/Rscript -e 'cat(requireNamespace("WGCNA", quietly = TRUE))' 2>/dev/null)"
RS=/kaggle/temp/renv/bin/Rscript
for i in 1 2; do  # the run of 2026-11-15/16 had no DESeq2 (install not finished in 15 min): two tries of 30 min
  $RS -e 'quit(status = !requireNamespace("DESeq2", quietly = TRUE))' 2>/dev/null && break
  timeout 1800 $MM install -y -q -p /kaggle/temp/renv -c conda-forge -c bioconda bioconductor-deseq2 >> "$LOG/r_install.log" 2>&1
done
echo "   $(date '+%H:%M') DESeq2 $($RS -e 'cat(requireNamespace("DESeq2", quietly = TRUE))' 2>/dev/null)"
# preprocessCore (used by RMA) built with threads fails in this container ('pthread_create() is 22'): rebuild it without threads
# (the env's conda compiler cannot link here, 2026-11-08 run: build with the system gcc through a user Makevars file)
if [ ! -f /kaggle/temp/renv/.pc_nothreads ]; then
  printf 'CC=gcc\nCXX=g++\nCXX11=g++\nCXX14=g++\nCXX17=g++\nFC=gfortran\nF77=gfortran\n' > /kaggle/temp/Makevars.sysgcc
  R_MAKEVARS_USER=/kaggle/temp/Makevars.sysgcc timeout 1200 $RS -e 'BiocManager::install("preprocessCore", configure.args = "--disable-threading", force = TRUE, update = FALSE, ask = FALSE, type = "source")' \
    >> "$LOG/r_install.log" 2>&1 && grep -q "DONE (preprocessCore)" "$LOG/r_install.log" && touch /kaggle/temp/renv/.pc_nothreads
fi
[ -f /kaggle/temp/renv/.pc_nothreads ] && echo "preprocessCore rebuilt without threads" || echo "preprocessCore rebuild FAILED (RMA falls back to series matrix)"
$RS -e 'x <- preprocessCore::normalize.quantiles(matrix(runif(20), 10)); cat("preprocessCore OK\n")' 2>&1 | tail -1
$RS -e 'library(limma); library(edgeR); library(oligo); library(DESeq2); cat("R OK\n")' 2>&1 | tail -1

step "C2b download (primary records)"
python analysis/rodent/C2b_download.py --roles Primary --go > "$LOG/c2b.log" 2>&1; tail -3 "$LOG/c2b.log"
mkdir -p ~/ndad_data/raw/GSE119408
curl -sS -L -C - --retry 5 -o ~/ndad_data/raw/GSE119408/GSE119408_genesERC_Rd2_GEO_Ntg.csv.gz \
  https://ftp.ncbi.nlm.nih.gov/geo/series/GSE119nnn/GSE119408/suppl/GSE119408_genesERC_Rd2_GEO_Ntg.csv.gz
du -sh ~/ndad_data/raw

step "C3b sample sheet"
python analysis/rodent/C3b_apply_rules.py > "$LOG/c3b.log" 2>&1; tail -8 "$LOG/c3b.log"

step "C4a RNA-seq count tables"
python analysis/rodent/C4a_assemble_counts.py --resume --skip GSE171095 > "$LOG/c4a.log" 2>&1; tail -8 "$LOG/c4a.log"

step "C4c nicotine cells outside GEO"
python analysis/rodent/C4c_extra_sources.py > "$LOG/c4c.log" 2>&1; tail -5 "$LOG/c4c.log"
$RS analysis/rodent/C4c_smokingMouse.R > "$LOG/c4c_smokingMouse.log" 2>&1; tail -4 "$LOG/c4c_smokingMouse.log"

step "C4f miRNA cells from the processed tables (miRNA layer B)"
python analysis/rodent/C4f_mirna_tables.py > "$LOG/c4f.log" 2>&1; tail -3 "$LOG/c4f.log"

step "C4d FASTQ cells (salmon gene counts from the FASTQ stage, in analysis/rodent/fastq)"
python analysis/rodent/F2_fastq_quant.py --assemble --no-push > "$LOG/f2_assemble.log" 2>&1; tail -2 "$LOG/f2_assemble.log"  # samples -> cells
python analysis/rodent/F3_fastq_cells.py 2>&1 | tail -1
for d in analysis/rodent/fastq/cells/*/; do
  [ -f "$d/counts.tsv.gz" ] || continue
  c=$(basename "$d"); mkdir -p ~/ndad_data/cells/"$c"; cp "$d/counts.tsv.gz" "$d/samples.tsv" ~/ndad_data/cells/"$c"/
done
python analysis/rodent/F4_label_check.py > "$LOG/f4.log" 2>&1; tail -6 "$LOG/f4.log"  # transgene / glia label check; GSE186140 rule

step "C4b arrays"
$RS analysis/rodent/C4b_arrays.R --resume > "$LOG/c4b.log" 2>&1; tail -10 "$LOG/c4b.log"

step "C4g ArrayExpress array cells (6 primary AD-model cells outside GEO; added 2026-11-15)"
python analysis/rodent/C4g_arrayexpress.py > "$LOG/c4g.log" 2>&1; tail -4 "$LOG/c4g.log"
for rec in E-MTAB-1937 E-MTAB-2121 E-MTAB-6772; do  # one R process per record: a crash (e.g. a bad CEL file) costs one record only
  $RS analysis/rodent/C4g_arrayexpress.R --resume --record $rec >> "$LOG/c4g.log" 2>&1; tail -3 "$LOG/c4g.log"
done
$RS analysis/rodent/C4h_gse35210.R >> "$LOG/c4g.log" 2>&1; tail -2 "$LOG/c4g.log"  # GSE35210, two-colour slides

step "C4e gene symbols of the table rows (for the gene-set tests in C5)"
python analysis/rodent/C4e_gene_symbols.py > "$LOG/c4e.log" 2>&1; tail -1 "$LOG/c4e.log"

step "C5 differential expression and camera gene-set tests"
$RS analysis/rodent/C5_de_counts.R --resume > "$LOG/c5.log" 2>&1; tail -10 "$LOG/c5.log"

step "C5b DESeq2 sensitivity (count cells)"
$RS analysis/rodent/C5b_deseq2.R --resume > "$LOG/c5b.log" 2>&1; tail -6 "$LOG/c5b.log"

step "C7 signatures"
python analysis/rodent/C7_signatures.py > "$LOG/c7.log" 2>&1; tail -3 "$LOG/c7.log"

step "C6 audit of the cells (labels, agreement between studies, gene mapping)"
python analysis/rodent/C6_audit.py > "$LOG/c6.log" 2>&1; tail -30 "$LOG/c6.log"

step "C8 overlap (F1)"
python analysis/rodent/C8_overlap.py > "$LOG/c8.log" 2>&1; tail -25 "$LOG/c8.log"

step "C8b pathways (F2 five axes; KEGG and hallmark sets, exploratory)"
python analysis/rodent/C8b_pathways.py > "$LOG/c8b.log" 2>&1; tail -40 "$LOG/c8b.log"

step "levels 2 and 3 (secondary): tissue families and whole brain, C7 -> C8 -> C8b"
for L in 2 3; do
  python analysis/rodent/C7_signatures.py --level $L > "$LOG/c7_L$L.log" 2>&1; tail -1 "$LOG/c7_L$L.log"
  python analysis/rodent/C8_overlap.py --level $L > "$LOG/c8_L$L.log" 2>&1; tail -1 "$LOG/c8_L$L.log"
  python analysis/rodent/C8b_pathways.py --level $L > "$LOG/c8b_L$L.log" 2>&1; tail -3 "$LOG/c8b_L$L.log"
done

step "H1: permutation of the nicotine labels (C5c) and rank-rank overlap (C8c), levels 1-3"
$RS analysis/rodent/C5c_permute.R --B 200 > "$LOG/c5c.log" 2>&1; tail -4 "$LOG/c5c.log"
python analysis/rodent/C8c_rrho.py > "$LOG/c8c.log" 2>&1; tail -2 "$LOG/c8c.log"
for L in 2 3; do python analysis/rodent/C8c_rrho.py --level $L > "$LOG/c8c_L$L.log" 2>&1; tail -1 "$LOG/c8c_L$L.log"; done
python analysis/rodent/C8d_replication.py > "$LOG/c8d.log" 2>&1; tail -6 "$LOG/c8d.log"  # replication cells (replication_cells.tsv)

step "C13 sensitivity analyses (protocol 9.14): signatures and pairs rebuilt with one change at a time"
python analysis/rodent/C13_sensitivity.py > "$LOG/c13.log" 2>&1; tail -45 "$LOG/c13.log" | cut -c1-260

step "C10 network: WGCNA modules and hubs in the large AD-model cohorts; C10b nicotine signatures in the modules"
$RS analysis/rodent/C10_network.R > "$LOG/c10.log" 2>&1; tail -4 "$LOG/c10.log"
python analysis/rodent/C10b_module_overlap.py > "$LOG/c10b.log" 2>&1; tail -9 "$LOG/c10b.log"

step "C11 miRNA layer A: supported miRNA targets (TarBase v9) in the modules of the AD-model networks"
mkdir -p analysis/rodent/network; cp ~/ndad_data/network/*_genes.tsv.gz analysis/rodent/network/ 2>/dev/null  # module membership, kept for later steps
python analysis/rodent/C11_mirna_targets.py > "$LOG/c11.log" 2>&1; tail -22 "$LOG/c11.log" | cut -c1-260

step "C12 miRNA layer B: miRNA expression signatures, nicotine x AD, link to the modules"
python analysis/rodent/C12_mirna_signatures.py > "$LOG/c12.log" 2>&1; tail -14 "$LOG/c12.log" | cut -c1-260

step "C7 + C8 with DESeq2 (sensitivity)"
python analysis/rodent/C7_signatures.py --de deseq2 > "$LOG/c7_deseq2.log" 2>&1; tail -2 "$LOG/c7_deseq2.log"
python analysis/rodent/C8_overlap.py --de deseq2 > "$LOG/c8_deseq2.log" 2>&1; tail -14 "$LOG/c8_deseq2.log"

step "C9 figures (report)"
python analysis/rodent/C9_report.py > "$LOG/c9.log" 2>&1; tail -3 "$LOG/c9.log"
rm -rf /kaggle/working/report; cp -r analysis/rodent/report /kaggle/working/report 2>/dev/null

step "push reports"
mkdir -p analysis/rodent/logs
for f in "$LOG"/*.log; do tail -n 300 "$f" > "analysis/rodent/logs/$(basename "$f")"; done  # last 300 lines of each log
git add analysis/rodent/logs
git add analysis/rodent/fastq 2>/dev/null
git add -A analysis/rodent/report 2>/dev/null
git checkout -- analysis/rodent/C2b_download_log.tsv 2>/dev/null
for f in C4d_fastq_cells.tsv C3_check.tsv C3_samples.tsv C4a_cells.tsv C4a_samples_qc.tsv C4b_cells.tsv C4c_cells.tsv C4g_cells.tsv F4_label_check.tsv C5_summary.tsv C7_signatures.tsv \
         C8_overlap.tsv C8_E1_genes.tsv C5b_deseq2_summary.tsv C7_signatures_deseq2.tsv C8_overlap_deseq2.tsv C8_E1_genes_deseq2.tsv \
         C7_cells.tsv C7_cells_deseq2.tsv C6_audit.tsv C8b_F2_axes.tsv C8b_axes_signatures.tsv C8b_pathway_pairs.tsv C8b_pathway_hits.tsv \
         C8b_pathway_signatures.tsv \
         C7_signatures_L2.tsv C7_cells_L2.tsv C8_overlap_L2.tsv C8_E1_genes_L2.tsv C8b_F2_axes_L2.tsv C8b_axes_signatures_L2.tsv \
         C8b_pathway_pairs_L2.tsv C8b_pathway_hits_L2.tsv C8b_pathway_signatures_L2.tsv \
         C7_signatures_L3.tsv C7_cells_L3.tsv C8_overlap_L3.tsv C8_E1_genes_L3.tsv C8b_F2_axes_L3.tsv C8b_axes_signatures_L3.tsv \
         C8b_pathway_pairs_L3.tsv C8b_pathway_hits_L3.tsv C8b_pathway_signatures_L3.tsv \
         C5c_permute_summary.tsv C8c_rrho.tsv C8c_rrho_L2.tsv C8c_rrho_L3.tsv C8c_reference.tsv C8c_reference_L2.tsv C8c_reference_L3.tsv \
         C8d_replication.tsv C10_modules.tsv C10_hubs.tsv C10_cohorts.tsv C10b_module_overlap.tsv C10b_module_annotation.tsv \
         C11_mirna_targets.tsv C11_mirna_calls.tsv C11_mirna_summary.tsv network C4f_mirna_cells.tsv \
         C13_sensitivity_pairs.tsv C13_sensitivity_summary.tsv C13_sensitivity_loso.tsv C13_sensitivity_cells.tsv \
         C12_mirna_cells.tsv C12_mirna_signatures.tsv C12_mirna_meta.tsv.gz C12_mirna_pairs.tsv C12_mirna_shared.tsv C12_mirna_module_link.tsv; do
  [ -e "analysis/rodent/$f" ] && git add "analysis/rodent/$f"  # one by one: a missing file must not stop the others
done
git commit -qm "Rodent pipeline run (Kaggle commit): C3b-C9, DESeq2 sensitivity, figures"
for i in 1 2 3 4 5 6 7 8; do  # FASTQ notebooks may push at the same moment: retry with a random wait
  git pull -q --rebase origin protocol-nd-ad-v1 && git push -q origin protocol-nd-ad-v1 && break
  git rebase --abort 2>/dev/null; sleep $((RANDOM % 20 + 10 * i))
done
git log --oneline -1
step "done"
