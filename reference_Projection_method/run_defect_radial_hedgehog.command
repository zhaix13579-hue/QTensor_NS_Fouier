#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
KEEP_OPEN=1 ./tools/run_qtensor_target.sh qtensor_defect_radial_hedgehog
