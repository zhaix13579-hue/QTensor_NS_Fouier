#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
./tools/run_qtensor_target.sh qtensor_defect_wors_diagonal
./tools/run_qtensor_target.sh qtensor_defect_radial_hedgehog
./tools/run_qtensor_target.sh qtensor_defect_double_half
