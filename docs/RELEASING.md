# Releasing a new version

The website runs an **approved release** of this code bank, never the folder you work in. A new version reaches
the site in three steps, the same for every code bank of the lab (RNA-seq, spatial lipidomics, DNA methylation).

On the server, in `$COPILOT_HOME/wgbs-codebank` (where you commit your changes):

```bash
# 1. bump the version in R/utils.R (`CODE_BANK_VERSION`) and manifest/tools.yaml (`version:`), and add a "## v0.1.3" section to CHANGELOG.md
git commit -am "0.1.3: what changed"
# 2. check, test, tag and hand the release to the website
scripts/release.sh 0.1.3
# 3. read the review it names, then make it live (only the person who released it)
less $COPILOT_HOME/staging/wgbs-v0.1.3/RELEASE_REVIEW.md
$COPILOT_HOME/copilot/ops/release approve v0.1.3 --bank wgbs
```

What `scripts/release.sh` does:

- **Before tagging**, it stops if anything is uncommitted, if the version numbers disagree, if the CHANGELOG has no
  entry for this version, or if a test fails (`tests/run_tests.R` with the tools in `$COPILOT_HOME/envs/wgbs`, about 3 minutes).
- **Tags** `v0.1.3` with who released it.
- **Starts the website's release check.** The site makes a staging copy of itself and runs its tests for this data
  type against the new version (including a real example analysis when the code bank's tools are installed). Its
  release agent fixes the site if needed, and it reads what changed in the code. The result is a review with
  READY or NEEDS ATTENTION. Nothing changes on the live site until the approval.

Where things are:

| | |
|---|---|
| `$COPILOT_HOME/wgbs-codebank` | your working copy (git); releases are its tags |
| `$COPILOT_HOME/wgbs-codebank-releases/vX.Y.Z` | each released version, checked out at its tag |
| `$COPILOT_HOME/wgbs-codebank-live` | the approved release the site runs |
| `$COPILOT_HOME/staging/wgbs-vX.Y.Z/` | the review and the site's staging copy |

Other commands, from `$COPILOT_HOME/copilot`:

- `ops/release status`: the live and pending release of every code bank.
- `ops/release preview v0.1.3 --bank wgbs`: run the staging site on port 8001 to look at it first.
- `ops/release rollback --yes --bank wgbs`: back to the previous release.

Before the first approved release, the site uses `$COPILOT_HOME/wgbs-codebank` as it is.
