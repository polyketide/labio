#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
labio trace examples/demo/demo_hplc_ch1.txt > examples/demo/hplc_trace_output.json
labio melt --lo 35 --hi 75 examples/demo/demo_melt_curve.txt > examples/demo/melt_tm_output.json
