#!/bin/bash

# Run minimal example of pps for bug report with versions 1.2.1 and 1.4.2

RB_DIR="/programs/revbayes-v1.4.2"
#RB_DIR="/programs/revbayes-1.2.1"
RB_EXE="${RB_DIR}/rb"

[[ -x "$RB_EXE" ]] || { echo "ERROR: RevBayes not found at $RB_EXE" >&2; exit 1; }

"$RB_EXE" Minimal_example.Rev
