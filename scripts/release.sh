#!/usr/bin/env bash
# =============================================================================
# scripts/release.sh  --  release a new version of the DNA methylation (WGBS) code bank (and hand it to the website)
# =============================================================================
# Usage, from the code bank folder ($COPILOT_HOME/wgbs-codebank), after committing your changes:
#   scripts/release.sh 0.1.2                 check, test, tag v0.1.2, start the website's release check
#   scripts/release.sh 0.1.2 --no-site       only tag; do not start the website's release check
#
# Before tagging it checks that:
#   - everything is committed
#   - CODE_BANK_VERSION in R/utils.R, `version:` in manifest/tools.yaml and a "## v0.1.2" CHANGELOG entry agree
#   - tests/run_tests.R passes (synthetic reads through Bismark; about 3 minutes), with the code bank's tools
#     first on the PATH ($COPILOT_HOME/envs/wgbs, install/install_wgbs.sh; or set WGBS_ENV)
# The tag records who released it ("released-by: $USER"). That person approves the website change: the website
# ($COPILOT_HOME/copilot) checks itself against the release in a staging copy, runs its DNA methylation tests with
# it (the example analysis included), lets its release agent fix the site if needed, and writes a review; then
#   $COPILOT_HOME/copilot/ops/release approve v0.1.2 --bank wgbs
# The site keeps using the version it had until then ($COPILOT_HOME/wgbs-codebank-live).
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
BANK=wgbs
LABEL="DNA methylation code bank"
VERSION="${1:?usage: scripts/release.sh <version, e.g. 0.1.2> [--no-site]}"
VERSION="${VERSION#v}"
TAG="v$VERSION"
SITE=1
for a in "${@:2}"; do
  case "$a" in --no-site) SITE=0 ;; --quick) ;; *) echo "Unknown option $a"; exit 1 ;; esac
done
fail() { echo "RELEASE STOPPED: $*" >&2; exit 1; }
export COPILOT_HOME="${COPILOT_HOME:-$(cd .. && pwd)}"
ENV_DIR="${WGBS_ENV:-$COPILOT_HOME/envs/wgbs}"
[ -x "$ENV_DIR/bin/Rscript" ] || fail "no WGBS tools at $ENV_DIR: run install/install_wgbs.sh (or set WGBS_ENV)."

[ -z "$(git status --porcelain --untracked-files=no)" ] || fail "commit your changes first (git status shows uncommitted changes)."
git rev-parse -q --verify "refs/tags/$TAG" >/dev/null && fail "$TAG already exists. Use a new version number."
grep -q "CODE_BANK_VERSION <- \"$VERSION\"" R/utils.R || fail "R/utils.R must say CODE_BANK_VERSION <- \"$VERSION\"."
grep -q "^version: $VERSION\b" manifest/tools.yaml || fail "manifest/tools.yaml must say version: $VERSION."
grep -Eq "^## v?$VERSION\b" CHANGELOG.md || fail "CHANGELOG.md needs a '## v$VERSION' section saying what changed."

echo "== Tests (synthetic bisulfite reads end to end; about 3 minutes)"
PATH="$ENV_DIR/bin:$PATH" "$ENV_DIR/bin/Rscript" tests/run_tests.R
rm -rf tests/output

git tag -a "$TAG" -m "$LABEL $TAG
released-by: ${USER:-$(id -un)}"
echo "Tagged $TAG (released by ${USER:-$(id -un)})."

if [ "$SITE" = 1 ]; then
  COPILOT_HOME="${COPILOT_HOME:-$(cd .. && pwd)}"
  SITE_DIR="$COPILOT_HOME/copilot"
  if [ -x "$SITE_DIR/ops/release" ]; then
    echo "== Website release check ($SITE_DIR)"
    export RELEASE_BANK="$BANK" COPILOT_CODEBANK_REPO="$(pwd)" COPILOT_HOME
    if [ "${RELEASE_WITH_SLURM:-1}" = 1 ] && command -v sbatch >/dev/null && [ -f "$SITE_DIR/containers/ada/release.slurm" ]; then
      (cd "$COPILOT_HOME" && sbatch --export=ALL,TAG="$TAG" "$SITE_DIR/containers/ada/release.slurm")
      echo "Submitted (log: $COPILOT_HOME/rnaseq-release-<job>.log). When it finishes, read"
      echo "$COPILOT_HOME/staging/$BANK-$TAG/RELEASE_REVIEW.md and approve with: $SITE_DIR/ops/release approve $TAG --bank $BANK"
    elif [ -f "$SITE_DIR/containers/ada/release.slurm" ] && [ -f "$COPILOT_HOME/rnaseq-copilot.sif" ]; then
      # no SLURM (e.g. fuji): the same job, here and now (starts or reuses the model server on the GPU)
      TAG="$TAG" bash "$SITE_DIR/containers/ada/release.slurm" || true
    else
      "$SITE_DIR/ops/release" integrate "$TAG" --bank "$BANK" || true
    fi
  else
    echo "No website found at $SITE_DIR (set COPILOT_HOME); the release is tagged only."
  fi
fi
