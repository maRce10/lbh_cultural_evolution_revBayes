#!/bin/bash
# =============================================================================
# MAP.sh
#
# Summary trees (MAP and/or MCC) for every lek x alignment, using the most
# complete historical record available for the lek ("full" if it exists,
# "recent" otherwise) and all historical samples (times = "all"), relaxed
# clock (Uexp). The posterior trees come from the MCMC stage of PPS.sh:
#     output/revbayes/pps/<dataset>/<dataset>.trees
#
# MAP = the most frequently sampled topology.
# MCC = the sampled tree whose clades have the highest product of posteriors.
# Node support (clade posteriors) is computed from all trees in both.
#
# OUTPUT (in $OUT_DIR):
#   <dataset>_MAP.tre, <dataset>_MCC.tre   annotated summary trees (NEXUS)
#   logs/<dataset>.log                     RevBayes output, command at the top
#   tree_summaries.tsv   one row per lek x alignment: dataset used, number of
#                        trees, number of distinct topologies, and how often
#                        the MAP and MCC topologies were sampled
#
# USAGE (from anywhere; the script finds the project root itself):
#   bash MAP.sh                    # MAP and MCC trees
#   SUMMARY=mcc bash MAP.sh        # only MCC (or SUMMARY=map)
#   FORCE=1 bash MAP.sh            # redo summaries that already exist
#   ONLY="SUR_prank" bash MAP.sh   # only datasets whose name contains this
# =============================================================================

set -uo pipefail

# Run from the project root (the first folder above this script that contains
# both data/ and scripts/), wherever the script is launched from and wherever
# it lives within scripts/
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"     # where summarize_trees.Rev is
PROJECT_DIR="$SCRIPT_DIR"
while [[ "$PROJECT_DIR" != "/" && ! ( -d "$PROJECT_DIR/data" && -d "$PROJECT_DIR/scripts" ) ]]; do
  PROJECT_DIR="$(dirname "$PROJECT_DIR")"
done
[[ "$PROJECT_DIR" != "/" ]] || { echo "ERROR: project root (with data/ and scripts/) not found" >&2; exit 1; }
cd "$PROJECT_DIR"
SCRIPT_DIR=".${SCRIPT_DIR#"$PROJECT_DIR"}"     # relative to the project root, for the logs

# ----------------------------- configuration --------------------------------
RB_DIR="${RB_DIR:-/programs/revbayes-v1.4.2}"
RB_EXE="${RB_DIR}/rb"                      # tree summaries don't need MPI
PPS_DIR="./output/revbayes/mcmc_runs"            # dataset folders with the .trees files
OUT_DIR="./output/revbayes/tree_summaries"
BURNIN=0.25                                # fraction of trees discarded
SUMMARY="${SUMMARY:-both}"                 # map, mcc or both
FORCE="${FORCE:-0}"
ONLY="${ONLY:-}"

leks=("BR1" "CCE" "HC1" "SUR" "TR1")
aligns=("agnostic" "optimal" "prank")
TIMES="all"
CLOCK="Uexp"

case "$SUMMARY" in
  map)  do_map=TRUE;  do_mcc=FALSE ;;
  mcc)  do_map=FALSE; do_mcc=TRUE  ;;
  both) do_map=TRUE;  do_mcc=TRUE  ;;
  *) echo "ERROR: SUMMARY must be map, mcc or both" >&2; exit 1 ;;
esac

# ------------------------------- setup --------------------------------------
[[ -x "$RB_EXE" ]] || { echo "ERROR: RevBayes not found at $RB_EXE" >&2; exit 1; }
[[ -f "${SCRIPT_DIR}/summarize_trees.Rev" ]] || { echo "ERROR: summarize_trees.Rev not found next to MAP.sh" >&2; exit 1; }
mkdir -p "${OUT_DIR}/logs"
OVERVIEW="${OUT_DIR}/tree_summaries.tsv"
printf "lek\talignment\thistorical\ttimes\tclock\tdataset\tn_trees\tn_unique_topologies\tmap_topology_freq\tmcc_topology_freq\tseconds\tstatus\n" > "$OVERVIEW"

fmt_time () { printf "%02d:%02d:%02d" $(( $1/3600 )) $(( $1%3600/60 )) $(( $1%60 )); }
# value printed by the Rev script on a labelled line; NA if absent
get_value () { local v; v=$(grep -E "^[[:space:]>]*$1" "$2" | tail -1 | awk '{print $NF}'); echo "${v:-NA}"; }

total_start=$SECONDS
n_done=0; n_skip=0; n_fail=0
echo "Started: $(date)   project: ${PROJECT_DIR}   summaries: ${SUMMARY}"

# ------------------------------- main loop ----------------------------------
for lek in "${leks[@]}"; do
  for aln in "${aligns[@]}"; do

    # most complete historical record available: full, else recent
    hist=""
    for h in full recent; do
      if [[ -f "${PPS_DIR}/${lek}_${aln}_${h}_${TIMES}_${CLOCK}/${lek}_${aln}_${h}_${TIMES}_${CLOCK}_run1.trees" ]]; then
        hist=$h; break
      fi
    done
    if [[ -z "$hist" ]]; then
      echo "[missing] ${lek}_${aln}: no .trees file for full or recent"
      printf "%s\t%s\tNA\t%s\t%s\tNA\tNA\tNA\tNA\tNA\tNA\tno trees file\n" "$lek" "$aln" "$TIMES" "$CLOCK" >> "$OVERVIEW"
      n_fail=$(( n_fail + 1 )); continue
    fi

    dataset="${lek}_${aln}_${hist}_${TIMES}_${CLOCK}"
    trees_file="${PPS_DIR}/${dataset}/${dataset}_run1.trees"
    map_file="${OUT_DIR}/${dataset}_MAP.tre"
    mcc_file="${OUT_DIR}/${dataset}_MCC.tre"
    log="${OUT_DIR}/logs/${dataset}.log"
    n_trees=$(( $(grep -cv '^[[:space:]]*$' "$trees_file") - 1 ))   # minus the header line

    # the summaries this run should produce already exist?
    have_all=1
    [[ $do_map == TRUE && ! -s "$map_file" ]] && have_all=0
    [[ $do_mcc == TRUE && ! -s "$mcc_file" ]] && have_all=0

    # Skip datasets not selected with ONLY, and finished ones unless FORCE=1;
    # they still get a row (values from the last log) so the overview is complete
    selected=1; [[ -n "$ONLY" && "$dataset" != *"$ONLY"* ]] && selected=0
    if [[ $selected == 0 || ( $have_all == 1 && "$FORCE" != "1" ) ]]; then
      if [[ $have_all == 1 ]]; then status="exists (not rerun)"; else status="not run"; fi
      [[ $selected == 1 ]] && echo "[skip] ${dataset}: summaries exist"
      nu=NA; fm=NA; fc=NA
      [[ -s "$log" ]] && { nu=$(get_value N_UNIQUE_TOPOLOGIES "$log"); fm=$(get_value MAP_TOPOLOGY_FREQUENCY "$log"); fc=$(get_value MCC_TOPOLOGY_FREQUENCY "$log"); }
      printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\tNA\t%s\n" "$lek" "$aln" "$hist" "$TIMES" "$CLOCK" "$dataset" "$n_trees" "$nu" "$fm" "$fc" "$status" >> "$OVERVIEW"
      n_skip=$(( n_skip + 1 )); continue
    fi

    echo "[$(date +%H:%M:%S)] ${dataset} (${n_trees} trees, burn-in ${BURNIN}, ${SUMMARY})"
    [[ $do_map == TRUE ]] && rm -f "$map_file"
    [[ $do_mcc == TRUE ]] && rm -f "$mcc_file"
    cmd="trees_file = \"${trees_file}\"; burnin_frac = ${BURNIN};
do_map = ${do_map}; map_file = \"${map_file}\";
do_mcc = ${do_mcc}; mcc_file = \"${mcc_file}\";
source(\"${SCRIPT_DIR}/summarize_trees.Rev\");"
    { echo "# COMMAND: ${cmd}"; echo; } > "$log"
    t0=$SECONDS
    { echo "$cmd"; echo "q()"; } | "$RB_EXE" >> "$log" 2>&1
    secs=$(( SECONDS - t0 ))

    ok=1
    [[ $do_map == TRUE && ! -s "$map_file" ]] && ok=0
    [[ $do_mcc == TRUE && ! -s "$mcc_file" ]] && ok=0
    grep -q "Error:" "$log" && ok=0
    nu=$(get_value N_UNIQUE_TOPOLOGIES "$log")
    fm=$(get_value MAP_TOPOLOGY_FREQUENCY "$log")
    fc=$(get_value MCC_TOPOLOGY_FREQUENCY "$log")

    if [[ $ok == 1 ]]; then
      status="ok"; n_done=$(( n_done + 1 ))
      echo "    done in $(fmt_time $secs): ${nu} distinct topologies; MAP topology freq ${fm}, MCC ${fc}"
    else
      status="failed"; n_fail=$(( n_fail + 1 ))
      echo "    WARNING: summary failed for ${dataset}; see ${log}" >&2
    fi
    printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" "$lek" "$aln" "$hist" "$TIMES" "$CLOCK" "$dataset" "$n_trees" "$nu" "$fm" "$fc" "$secs" "$status" >> "$OVERVIEW"

  done
done

# ------------------------------- summary ------------------------------------
echo "Finished: $(date)   total time $(fmt_time $(( SECONDS - total_start )))"
echo "Datasets summarized: ${n_done} | skipped (exist): ${n_skip} | failed or missing: ${n_fail}"
echo "Overview: ${OVERVIEW}"
