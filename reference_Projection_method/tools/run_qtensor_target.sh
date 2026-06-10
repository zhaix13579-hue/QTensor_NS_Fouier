#!/usr/bin/env bash
set -euo pipefail

TARGET="${1:-}"
if [[ -z "$TARGET" ]]; then
  echo "Usage: $0 <cmake-target>" >&2
  exit 2
fi

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_DIR="${BUILD_DIR:-$ROOT_DIR/build}"

cmake -S "$ROOT_DIR" -B "$BUILD_DIR" -DCMAKE_BUILD_TYPE=Release
cmake --build "$BUILD_DIR" --config Release --target "$TARGET"

BIN="$BUILD_DIR/$TARGET"
if [[ ! -x "$BIN" ]]; then
  BIN="$BUILD_DIR/Release/$TARGET"
fi
if [[ ! -x "$BIN" ]]; then
  echo "Cannot find built executable for target: $TARGET" >&2
  exit 1
fi

echo
echo "================ Running $TARGET ================"
"$BIN"

if [[ "${KEEP_OPEN:-0}" == "1" ]]; then
  echo
  read -r -p "Finished. Press Enter to close this window..." _
fi
