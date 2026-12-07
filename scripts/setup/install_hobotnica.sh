#!/usr/bin/env bash
# =============================================================================
# install_hobotnica.sh — fetch and install the published Hobotnica package
# =============================================================================
# Stage 5 scores every signature with the UNMODIFIED published implementation:
#
#   repository : https://github.com/lab-medvedeva/Hobotnica-main
#   reference  : Hobotnica, F1000Research 2022, doi:10.12688/f1000research.74846.2
#   pinned at  : 6e2941ec7225a390c3985c40b7a3fb5b47279f18
#                (authored 2021-11-06; the repository has had no commit since,
#                 which is consistent with the stale internal helpers documented
#                 in docs/stage5_hobotnica_report.md)
#   sha256 R/Hobotnica.R : 178e781bdb25579defe9aa528917936009ca36f712d7688a916457ec59a749ac
#   sha256 R/utils.R     : c1f1e9a4bff02791eb04d148d85aac3844a4632fdb586447a1e8e9e1beb772ac
#
# LICENCE INCONSISTENCY, recorded rather than resolved: the package's
# DESCRIPTION declares "License: MIT" while the repository's LICENSE file is the
# GNU General Public License v2. Nothing is redistributed here - the source is
# fetched from upstream at install time and is NOT vendored into this repository
# (.gitignore excludes the clone) - so this project takes no position on which
# licence governs. Anyone intending to redistribute it should resolve this with
# the authors first.
#
# The clone is deliberately not committed: pinning the commit plus the two file
# checksums above is sufficient provenance, and vendoring third-party code with
# an unresolved licence would not be.
#
# Usage (from the project root, inside WSL):
#   bash scripts/setup/install_hobotnica.sh
# =============================================================================
set -euo pipefail

PIN=6e2941ec7225a390c3985c40b7a3fb5b47279f18
URL=https://github.com/lab-medvedeva/Hobotnica-main.git
DEST=.hobotnica_src

if ! Rscript -e 'quit(status = !requireNamespace("doParallel", quietly=TRUE))'; then
  echo "installing doParallel / ggplot2 (Hobotnica dependencies) ..."
  Rscript -e 'install.packages(c("doParallel","ggplot2"), repos="https://packagemanager.posit.co/cran/__linux__/jammy/latest")'
fi

if [ ! -d "$DEST/.git" ]; then
  echo "cloning $URL ..."
  rm -rf "$DEST"
  git clone "$URL" "$DEST"
fi

cd "$DEST"
git fetch --all --tags --quiet || true
git checkout --quiet "$PIN"
echo "checked out pinned commit: $(git rev-parse HEAD)"

echo "verifying source checksums ..."
echo "178e781bdb25579defe9aa528917936009ca36f712d7688a916457ec59a749ac  R/Hobotnica.R" | sha256sum -c -
echo "c1f1e9a4bff02791eb04d148d85aac3844a4632fdb586447a1e8e9e1beb772ac  R/utils.R" | sha256sum -c -

R CMD INSTALL --no-multiarch --with-keep.source .
cd ..

Rscript -e 'cat("Hobotnica", as.character(packageVersion("Hobotnica")), "installed\n")'
echo
echo "Now validate it before using it on data:"
echo "  Rscript tests/test_hobotnica_reference.R"
