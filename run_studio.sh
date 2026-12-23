#!/usr/bin/env bash
# run_studio.sh -- Build and launch the 60-FPS WebGPU Hot-Spots Homotopy Studio
set -euo pipefail

PROJECT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CARP_FORK_DIR="${CARP_FORK_DIR:-$PROJECT_DIR/../Carp-fork}"

if [ ! -d "$CARP_FORK_DIR" ]; then
    echo "Error: Carp-fork directory not found at $CARP_FORK_DIR"
    echo "Set CARP_FORK_DIR=/path/to/Carp-fork or place Carp-fork next to carp-hotspots."
    exit 1
fi

cd "$CARP_FORK_DIR"
./scripts/carp.sh -x "$PROJECT_DIR/studio.carp"
