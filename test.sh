#!/usr/bin/env bash
# Hoppaku self-test: extract the game's <script> and run it under node.
# (The script's self-test runs when `document` is undefined.)
set -e
dir="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
awk '/^<script>$/{f=1;next} /^<\/script>$/{if(f)f=0} f' "$dir/index.html" > "$tmp/game.js"
node "$tmp/game.js"
