#!/usr/bin/env bash
set -e

ROOT="$(cd -- "$(dirname -- "$0")/.." && pwd)"

ACTIVATION="$(pixi shell-hook \
    --manifest-path "$ROOT/pixi.toml" \
    -e eda-and-dev \
    --shell bash)"

eval "$ACTIVATION"

export ARF_R_HOME="$ROOT/.pixi/envs/eda-and-dev/lib/R"

exec "$ROOT/.pixi/envs/eda-and-dev/bin/arf" "$@"
