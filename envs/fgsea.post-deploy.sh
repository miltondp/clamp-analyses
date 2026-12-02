#!/usr/bin/env bash
# Install the pinned fgsea into the environment Snakemake just created.
# RELEASE_3_24 (1.40.0): >= 1.37.1 fixes tied gene sets in the multilevel algorithm and p-values near ES = 1.
set -euo pipefail
FGSEA_REPO="https://git.bioconductor.org/packages/fgsea"
FGSEA_REF="a32f8144cce639416bd5e3e99dca19a8f4bbc74e"
src="$(mktemp -d)"
trap 'rm -rf "$src"' EXIT
git -C "$src" init -q
git -C "$src" fetch -q --depth 1 "$FGSEA_REPO" "$FGSEA_REF" || git clone -q "$FGSEA_REPO" "$src/full"
if [[ -d "$src/full" ]]; then git -C "$src/full" checkout -q "$FGSEA_REF"; pkg="$src/full"; else git -C "$src" checkout -q FETCH_HEAD; pkg="$src"; fi
[[ "$(git -C "$pkg" rev-parse HEAD)" == "$FGSEA_REF" ]]
R CMD INSTALL --no-docs --no-test-load "$pkg"
Rscript -e 'stopifnot(packageVersion("fgsea") == "1.40.0")'
