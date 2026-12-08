#!/bin/bash
# =============================================================================
# MCMC_runs.sh
#
# Two long, independent Metropolis-coupled MCMC runs (run1, run2) under the
# relaxed clock (Uexp) for every dataset used in the posterior predictive
# analysis: lek x alignment x historical record x sampling scheme, wherever an
# alignment and a taxa file exist. For assessing MCMC performance (convergence
# between runs) and estimating diversification parameters.
#
# The model is the same as in PPS.sh (pps_model_Uexp.Rev); the MCMC settings
# are those of MCMC.Rev (mcmcmc, 4 heated chains, burn-in 100,000, run
# 300,000), with one run per RevBayes call (mcmc_runs.Rev).
#
# OUTPUT, one folder per dataset: $OUT_DIR/<dataset>/
#   <dataset>_run1.log, <dataset>_run1.trees    (and the same for run2)
#   <dataset>_run1.state                        checkpoint
#   logs/run1.log, logs/run2.log                RevBayes output, command at top
# and across datasets:
#   $OUT_DIR/mcmc_runs_timing.tsv   wall time and status of every run
#   $OUT_DIR/missing.txt            combinations skipped, with the reason
#
# USAGE (from anywhere; the script finds the project root itself):
#   bash MCMC_runs.sh                       # all datasets, both runs
#   ONLY="SUR_prank" bash MCMC_runs.sh      # only datasets whose name contains this
#   RUNS="run2" bash MCMC_runs.sh           # only one of the runs
#   PARALLEL=0 bash MCMC_runs.sh            # run1 and run2 one after the other
#   FORCE=1 bash MCMC_runs.sh               # redo runs that already finished
# Finished runs are skipped, so rerunning after an interruption picks up where
# it stopped (an unfinished run starts again from the beginning).
# =============================================================================

set -uo pipefail

# Run from the project root (the first folder above this script that contains
# both data/ and scripts/), wherever the script is launched from
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"     # where the Rev scripts are
PROJECT_DIR="$SCRIPT_DIR"
while [[ "$PROJECT_DIR" != "/" && ! ( -d "$PROJECT_DIR/data" && -d "$PROJECT_DIR/scripts" ) ]]; do
  PROJECT_DIR="$(dirname "$PROJECT_DIR")"
done
[[ "$PROJECT_DIR" != "/" ]] || { echo "ERROR: project root (with data/ and scripts/) not found" >&2; exit 1; }
cd "$PROJECT_DIR"
SCRIPT_DIR=".${SCRIPT_DIR#"$PROJECT_DIR"}"     # relative to the project root

# ----------------------------- configuration --------------------------------
RB_DIR="${RB_DIR:-/programs/revbayes-v1.4.2}"
RB_EXE="${RB_DIR}/rb-mpi"
N_CHAINS=4                                   # heated chains per run (mcmcmc)
NPROC=$N_CHAINS                              # MPI processes per run: one per chain
ALIGN_DIR="./data/processed/nexus"
TAXA_DIR="./data/processed/taxa"
OUT_DIR="./output/revbayes/mcmc_runs"
ONLY="${ONLY:-}"
FORCE="${FORCE:-0}"
PARALLEL="${PARALLEL:-1}"                    # 1 = run1 and run2 at the same time
RUNS="${RUNS:-run1 run2}"

leks=("BR1" "CCE" "HC1" "SUR" "TR1")
aligns=("agnostic" "optimal" "prank")
historical=("recent" "full" "none")
times=("all" "bounds" "extant")
CLOCK="Uexp"

# One seed per run, different from the PPS seed, so the runs are independent
declare -A RUN_SEED=( ["run1"]=11011 ["run2"]=22022 ["run3"]=33033 ["run4"]=44044 )   # run3, run4: extra runs for models that did not converge

BURNIN_GENS=100000
RUN_GENS=300000
PRINTGEN=100

# Input file names (sampling times before historical record)
align_name () { echo "${lek}_${aln}_${tim}_${hist}_alignment.nex"; }
taxa_name ()  { echo "${lek}_${tim}_${hist}_taxa.tsv"; }

# ------------------------------- helpers ------------------------------------
fmt_time () { printf "%02d:%02d:%02d" $(( $1/3600 )) $(( $1%3600/60 )) $(( $1%60 )); }

# Extant taxa = taxa sampled in the last year (last 4 digits of the name)
extant_taxa () {
  awk -F'\t' '
    NR == 1 { next }
    { gsub(/\r/, ""); name = $1
      if (match(name, /[0-9][0-9][0-9][0-9]$/)) {
        yr = substr(name, RSTART, 4) + 0; taxon[NR] = name; year[NR] = yr
        if (yr > maxyr) maxyr = yr } }
    END { sep = ""
          for (i = 2; i <= NR; i++)
            if ((i in year) && year[i] == maxyr) { printf "%s\"%s\"", sep, taxon[i]; sep = ", " } }
  ' "$1"
}

# Run one MCMC run: run_one <run>. Uses dataset, ddir, align_file, taxa_file, extant.
run_one () {
  local run=$1
  local base="${ddir}/${dataset}_${run}" log="${ddir}/logs/${run}.log" t0=$SECONDS
  local cmd="seed(${RUN_SEED[$run]});
alignment = \"${align_file}\"; fossils = \"${taxa_file}\";
base_str = \"${base}\"; output_file_name = base_str; state_name = base_str + \".state\";
clade_extant = clade(${extant});
printgen = ${PRINTGEN}; burnin_gens = ${BURNIN_GENS}; run_gens = ${RUN_GENS}; n_chains = ${N_CHAINS};
source(\"${SCRIPT_DIR}/pps_model_Uexp.Rev\");
source(\"${SCRIPT_DIR}/mcmc_runs.Rev\");"
  rm -f "${base}.done"
  { echo "# COMMAND: ${cmd}"; echo; } > "$log"
  { echo "$cmd"; echo "q()"; } | mpirun -np "$NPROC" "$RB_EXE" >> "$log" 2>&1
  local rb_exit=${PIPESTATUS[1]} secs=$(( SECONDS - t0 )) status
  if [[ -f "${base}.done" ]] && ! grep -q "Error:" "$log"; then status="ok"; else status="failed"; fi
  printf "%s\t%s\t%s\t%s\t%s\n" "$dataset" "$run" "$secs" "$rb_exit" "$status" >> "$TIMING"
  echo "    ${dataset} ${run}: ${status} after $(fmt_time $secs)"
  [[ "$status" == "ok" ]]
}

# ------------------------------- setup --------------------------------------
[[ -x "$RB_EXE" ]] || { echo "ERROR: RevBayes not found at $RB_EXE" >&2; exit 1; }
for f in pps_model_Uexp.Rev mcmc_runs.Rev; do
  [[ -f "${SCRIPT_DIR}/$f" ]] || { echo "ERROR: ${SCRIPT_DIR}/$f not found" >&2; exit 1; }
done
mkdir -p "$OUT_DIR"
MISSING="${OUT_DIR}/missing.txt"; : > "$MISSING"
TIMING="${OUT_DIR}/mcmc_runs_timing.tsv"
[[ -s "$TIMING" ]] || printf "dataset\trun\tseconds\texit\tstatus\n" > "$TIMING"

total_start=$SECONDS
n_ok=0; n_skip=0; n_fail=0
echo "Started: $(date)   project: ${PROJECT_DIR}   runs: ${RUNS}   parallel: ${PARALLEL}"

# ------------------------------- main loop ----------------------------------
for lek in "${leks[@]}"; do
 for aln in "${aligns[@]}"; do
  for hist in "${historical[@]}"; do
   for tim in "${times[@]}"; do

    dataset="${lek}_${aln}_${hist}_${tim}_${CLOCK}"
    [[ -z "$ONLY" || "$dataset" == *"$ONLY"* ]] || continue

    align_file="${ALIGN_DIR}/$(align_name)"
    taxa_file="${TAXA_DIR}/$(taxa_name)"
    if [[ ! -f "$align_file" ]]; then echo -e "${dataset}\tno alignment: ${align_file}" >> "$MISSING"; continue; fi
    if [[ ! -f "$taxa_file"  ]]; then echo -e "${dataset}\tno taxa file: ${taxa_file}"  >> "$MISSING"; continue; fi
    extant=$(extant_taxa "$taxa_file")
    if [[ -z "$extant" ]]; then echo -e "${dataset}\tno extant taxa in ${taxa_file}" >> "$MISSING"; continue; fi

    ddir="${OUT_DIR}/${dataset}"
    mkdir -p "${ddir}/logs"

    # which runs still need doing?
    todo=()
    for run in $RUNS; do
      [[ -n "${RUN_SEED[$run]+x}" ]] || { echo "ERROR: unknown run '$run' (use run1 to run4)" >&2; exit 1; }
      if [[ -f "${ddir}/${dataset}_${run}.done" && "$FORCE" != "1" ]]; then
        echo "[skip] ${dataset} ${run}: already finished"; n_skip=$(( n_skip + 1 ))
      else
        todo+=("$run")
      fi
    done
    [[ ${#todo[@]} -gt 0 ]] || continue

    echo "[$(date +%H:%M:%S)] ${dataset}: ${todo[*]}"
    if [[ "$PARALLEL" == "1" && ${#todo[@]} -gt 1 ]]; then
      pids=()
      for run in "${todo[@]}"; do run_one "$run" & pids+=($!); done
      for pid in "${pids[@]}"; do
        if wait "$pid"; then n_ok=$(( n_ok + 1 )); else n_fail=$(( n_fail + 1 )); fi
      done
    else
      for run in "${todo[@]}"; do
        if run_one "$run"; then n_ok=$(( n_ok + 1 )); else n_fail=$(( n_fail + 1 )); fi
      done
    fi

   done
  done
 done
done

# ------------------------------- summary ------------------------------------
echo "Finished: $(date)   total time $(fmt_time $(( SECONDS - total_start )))"
echo "Runs finished: ${n_ok} | skipped (done): ${n_skip} | failed: ${n_fail}"
echo "Combinations skipped for missing inputs: $(wc -l < "$MISSING") (see $MISSING)"
awk -F'\t' 'NR>1 && $5=="ok" { n++; s+=$3 } END { if (n) printf "Mean time per run: %s s over %d runs\n", int(s/n), n }' "$TIMING"
echo "Timing per run: ${TIMING}"
