#!/usr/bin/env bash
# run_studio.sh -- Build and launch the 60-FPS WebGPU Hot-Spots Homotopy Studio
set -euo pipefail

CARP_FORK_DIR="/home/sqrew/Desktop/Carp-fork"
PROJECT_DIR="/home/sqrew/Desktop/carp-hotspots"

if [ ! -d "$CARP_FORK_DIR" ]; then
    echo "Error: Carp-fork directory not found at $CARP_FORK_DIR"
    exit 1
fi

cd "$CARP_FORK_DIR"
./scripts/carp.sh -x "$PROJECT_DIR/studio.carp"
