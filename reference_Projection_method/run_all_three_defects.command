#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
KEEP_OPEN=0 ./tools/run_qtensor_target.sh qtensor_defect_wors_diagonal
KEEP_OPEN=0 ./tools/run_qtensor_target.sh qtensor_defect_radial_hedgehog
KEEP_OPEN=0 ./tools/run_qtensor_target.sh qtensor_defect_double_half
echo
read -r -p "Finished all three defect runs. Press Enter to close this window..." _
