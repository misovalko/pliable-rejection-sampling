#!/bin/sh
# consvg.sh - convert every .svg in the current directory to PDF + EPS
# using inkscape. Assumes inkscape is on PATH; if not, set INKSCAPE.

INKSCAPE="${INKSCAPE:-inkscape}"

for file in *.svg
do
    "$INKSCAPE" -z -D --file="$PWD/${file}" --export-pdf="$PWD/${file%.*}.pdf"
    "$INKSCAPE" -z -D --file="$PWD/${file}" --export-eps="$PWD/${file%.*}.eps"
done
