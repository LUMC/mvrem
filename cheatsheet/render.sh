#!/usr/bin/env bash
# Renders the one-page cheatsheet cheatsheet/mvrem-cheatsheet.pdf (run from the package root;
# refresh at every release, before `release.sh prepare`):
#  1. cheatsheet/check.R checks every function, formula and term on the sheet against the package
#     and draws cheatsheet/plotModel.png (the sheet's example model);
#  2. typst (https://typst.app; `conda install typst` or `brew install typst`) compiles the sheet with
#     the version of DESCRIPTION and today's date.
# Fonts: Helvetica Neue and Source Code Pro (DejaVu fallbacks); RSCRIPT overrides the Rscript used.
set -euo pipefail
cd "$(dirname "$0")/.."
RSCRIPT=${RSCRIPT:-Rscript}
version=$(sed -n 's/^Version: *//p' DESCRIPTION)
LANGUAGE=en LC_ALL=en_US.UTF-8 "$RSCRIPT" cheatsheet/check.R
typst compile --input version="$version" --input date="$(date +%Y-%m-%d)" \
  cheatsheet/mvrem-cheatsheet.typ cheatsheet/mvrem-cheatsheet.pdf
pages=$(grep -a -c -E '/Type ?/Page([^s]|$)' cheatsheet/mvrem-cheatsheet.pdf || true)
[ "$pages" = 1 ] || { echo "the cheatsheet has $pages pages, not 1: shorten it" >&2; exit 1; }
echo "cheatsheet/mvrem-cheatsheet.pdf: mvrem $version, one page"
