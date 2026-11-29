#!/bin/sh
# Determinism check for the vibration-trend classifier.
#
# Runs main.py twice over the kit's 8 practice inputs, each time in a
# fresh input/output directory, and requires the two runs to produce
# byte-identical .out files.  The grader runs each entry twice and
# requires identical bytes, so this is the same bar it will clear.
#
# Usage: sh test_determinism.sh   (or ./test_determinism.sh)
# Exit 0 when all outputs are byte-identical, 1 otherwise.
set -eu

cd "$(dirname "$0")"

KIT="../u-quick-pika-95-7579-vibration-trend-classification-8b5c2a08-kit"
INPUTS="$KIT/examples/input"

if [ ! -d "$INPUTS" ]; then
    echo "practice inputs not found: $INPUTS" >&2
    exit 1
fi

RUN1=$(mktemp -d)
RUN2=$(mktemp -d)
trap 'rm -rf "$RUN1" "$RUN2"' EXIT

mkdir -p "$RUN1/in" "$RUN1/out" "$RUN2/in" "$RUN2/out"
cp "$INPUTS"/*.in "$RUN1/in/"
cp "$INPUTS"/*.in "$RUN2/in/"

MAKEFUN_INPUT_DIR="$RUN1/in" MAKEFUN_OUTPUT_DIR="$RUN1/out" \
    python3 -P -s main.py
MAKEFUN_INPUT_DIR="$RUN2/in" MAKEFUN_OUTPUT_DIR="$RUN2/out" \
    python3 -P -s main.py

count=0
for f in "$RUN1/out"/*.out; do
    name=$(basename "$f")
    cmp -s "$f" "$RUN2/out/$name" || {
        echo "NON-DETERMINISTIC: $name differs between runs" >&2
        exit 1
    }
    count=$((count + 1))
done

if [ "$count" -eq 0 ]; then
    echo "no outputs produced" >&2
    exit 1
fi

echo "determinism OK: $count outputs byte-identical across two runs"
