# Publishing `cellucid` (R package)

A beginner-friendly guide to publishing the R package `cellucid` to CRAN and beyond.

**Everything is automated via GitHub Actions** — you don't need R installed locally.

---

## Table of Contents

1. [Quick Start](#quick-start)
2. [One-Time Setup](#one-time-setup)
3. [Releasing a New Version](#releasing-a-new-version)
4. [Publishing to CRAN](#publishing-to-cran)
5. [Publishing to r-universe](#publishing-to-r-universe)
6. [Publishing to conda](#publishing-to-conda)
7. [Troubleshooting](#troubleshooting)
8. [Reference](#reference)

---

## Quick Start

**To release the R package, publish a GitHub Release `vX.Y.Z` in
`theislab/cellucid-r`; the workflow `release.yaml` ("Publish to CRAN")
submits it to CRAN.** Nothing else publishes: pushing a tag does nothing.

1. **Bump version**: Update `DESCRIPTION`, `CITATION.cff`, `NEWS.md` and the other sites below
2. **Merge to main**: wait for CI to be green on `main`
3. **Publish the release**: Releases → "Draft a new release" → tag `vX.Y.Z` on `main` → "Publish release"
4. **Wait for the workflow**: "Publish to CRAN" builds, runs `R CMD check --as-cran`, attaches the tarball to the release and submits it to CRAN
5. **Confirm the CRAN email**: click the link CRAN sends the maintainer

The order across the Python, R and npm packages and the shared checklist are in
[Releasing Cellucid](https://docs.cellucid.com/en/latest/contributing/releasing.html).
Keep reading for detailed explanations.

---

## One-Time Setup

Do these steps once when setting up the repo.

### 1. Enable GitHub Actions

Go to: **Settings → Actions → General**

- Ensure "Allow all actions" is selected
- Under "Workflow permissions", select "Read and write permissions"

### 2. Enable GitHub Pages (for documentation website)

Go to: **Settings → Pages**

- Source: **GitHub Actions**

Your documentation will appear at: `https://theislab.github.io/cellucid-r/`

### 3. Verify workflows exist

Check that `.github/workflows/` contains:

| File | Purpose |
|------|---------|
| `R-CMD-check.yaml` | Runs every test on every push/PR and once a night (Windows, macOS, Linux; a push leaves out macOS at R 4.1), and one job that checks the package as CRAN does |
| `release.yaml` | "Publish to CRAN": runs only when you publish a GitHub Release; runs every test, builds the tarball, checks it as CRAN does, attaches it and submits it to CRAN |
| `pkgdown.yaml` | Builds and deploys the documentation website |

---

## Releasing a New Version

### Step 1: Bump the version

`DESCRIPTION` holds the version this repository is released at. Every other
site below repeats it, and `tests/testthat/test-current-contract.R` reads
`DESCRIPTION` and fails unless all of them agree, so a partial bump cannot
reach `main`.

Update these files with the new version number:

| File | What to change |
|------|----------------|
| `DESCRIPTION` | `Version:` field (e.g., `Version: 0.9.6`) |
| `CITATION.cff` | `version:` field (e.g., `version: 0.9.6`) |
| `NEWS.md` | Add a new section header (e.g., `# cellucid 0.9.6`); headers carry no date (CRAN records the publication day) |
| `README.md` | The "Active package version" block |
| `vignettes/installation.Rmd` | Every version mention, including the `packageVersion()` output |

Every one of those, apart from `DESCRIPTION` itself, is tagged with a
`CELLUCID_VERSION` marker comment; `grep -rn CELLUCID_VERSION` lists them.
`DESCRIPTION` is DCF and cannot carry a comment, so its marker is the
`Config/cellucid/version-marker` field on the line directly after `Version:`.

#### The version sites outside this repository

The R user guide lives in the `cellucid-python` repository, under
`docs/user_guide/r_package/`, and quotes this package's version on
`installation.md` and `index.md`. Those pages are validated by
`cellucid-python/scripts/validate_release.py` against the **Python** package
version in `cellucid-python/pyproject.toml`, not against `DESCRIPTION`.

The two repositories have separate CI and neither can read the other's tree, so
no automated check compares `cellucid-r/DESCRIPTION` to the R user guide. The
lockstep is real but manual:

- Bump `cellucid-python/pyproject.toml` and `cellucid-r/DESCRIPTION` to the same
  version, or the R user guide will state a version this package never shipped.
- After bumping here, sweep `cellucid-python/docs/user_guide/r_package/` for the
  old version and run `python scripts/validate_release.py` in that repository.

### Step 2: Create a PR and merge

1. Create a branch with your version bump
2. Push and create a PR
3. Wait for CI checks to pass (green checkmark)
4. Merge to `main`

### Step 3: Publish a GitHub Release

1. Go to **Releases** → **"Draft a new release"**
2. Click **"Choose a tag"** → type `vX.Y.Z` (e.g., `v0.9.6`) → **"Create new tag"**
3. Target: `main`
4. Title: `Cellucid X.Y.Z`
5. Description: copy from `NEWS.md`
6. Leave **"Set as a pre-release"** unticked, then click **"Publish release"**

Publishing it starts the "Publish to CRAN" workflow (`release.yaml`), which
runs on `release: published` and on nothing else. It refuses, before building
anything, a draft, a release marked pre-release, a `DESCRIPTION` version that
is not `X.Y.Z`, a tag other than `v` plus the `DESCRIPTION` version, and a
tagged commit that is not on `main`. It then runs every test, builds the
tarball, checks it as CRAN does (`tools/check-cran.R`), attaches it to the
release and, when the check reports no WARNING and no ERROR and CRAN's tests
end within their bound, submits it to CRAN (see
[Publishing to CRAN](#publishing-to-cran)).

**A failed run** (a runner, network or CRAN-form failure): open the run under
**Actions** and click **"Re-run jobs"** (or "Re-run failed jobs"). It runs the
same release again. Do not re-run a run whose submission step already succeeded:
that submits to CRAN a second time. If the source itself must change, delete the
release and its tag, fix `main`, and publish the release again.

### Step 4: Download the tarball

1. Go to **Actions** → find the **"Publish to CRAN"** run
2. Scroll down to **"Artifacts"**
3. Download **`r-source-tarball`**
4. Unzip it — you'll get `cellucid_X.Y.Z.tar.gz` and its `.sha256` checksum

The tarball is also attached directly to your GitHub Release.

### Step 5: Next steps

- **For CRAN submission**: See [Publishing to CRAN](#publishing-to-cran) below
- **For r-universe**: It auto-updates from GitHub (after one-time setup)
- **For users**: They can install immediately:
  ```r
  remotes::install_github("theislab/cellucid-r")
  library(cellucid)
  ```

---

## Publishing to CRAN

CRAN is the main R package repository. Once accepted, users can install with just `install.packages("cellucid")`.

### Before Your First Submission

**Read these (they're short but important):**
- [CRAN policies](https://cran.r-project.org/web/packages/policies.html)
- [Submission checklist](https://cran.r-project.org/web/packages/submission_checklist.html)

**Your package must have:**
- 0 errors, 0 warnings on `R CMD check --as-cran`
- Working examples for all exported functions
- All URLs must work (no 404s, no redirects)

**The CI already checks most of this** — if GitHub Actions is green, you're likely ready.

**Nothing may be written in your home folder.** CRAN archived 0.9.7 because
its check created `~/.cache/cellucid` (CRAN Repository Policy: a package
writes nothing in the user's home filespace without the user's consent).
`tests/testthat/test-user-filespace.R` guards the examples and vignettes
(CI runs it on every system); before submitting, also run the whole build and
check with an empty home folder and confirm it stays empty:

```sh
mkdir -p /tmp/cran-home /tmp/cran-check && cd /tmp/cran-check
CLEAN="env -u XDG_CACHE_HOME -u XDG_DATA_HOME -u XDG_CONFIG_HOME -u R_USER_CACHE_DIR -u R_USER_DATA_DIR -u R_USER_CONFIG_DIR -u CELLUCID_AGENTS_DIR HOME=/tmp/cran-home R_LIBS=$(Rscript -e 'cat(.libPaths(), sep = ":")')"
$CLEAN R CMD build /path/to/cellucid-r
$CLEAN R CMD check --as-cran cellucid_*.tar.gz
find /tmp/cran-home -mindepth 1   # prints nothing
```

**The whole check may take ten minutes.** CRAN sent 0.9.8 back because its
check took 19 minutes on CRAN's Windows machine, 14 of them in the tests.
`R CMD check` therefore runs a short set of test files (`cran_set` in
`tests/testthat/sets.R`) unless `NOT_CRAN` is `true`. Before submitting, check
the package as CRAN does, from an empty folder; it fails on a WARNING, an ERROR
or when the tests take longer than their bound:

```sh
mkdir -p /tmp/cran-check && cd /tmp/cran-check
Rscript /path/to/cellucid-r/tools/check-cran.R
```

### How to Submit

Publishing the GitHub release submits the package: the "Publish to CRAN"
workflow uploads the checked tarball with `cran-comments.md` as the
comment (`devtools:::upload_cran()`, the form `devtools::submit_cran()` posts),
and refuses to when `R CMD check --as-cran` reported a WARNING or an ERROR, or
when the tests CRAN runs took longer than their bound.
Keep `cran-comments.md` current before you publish. If the upload fails (CRAN's
form down), re-run the run's jobs; there is no submission by hand.

#### 1. Confirm via email

1. **Check the maintainer's email** (within minutes)
2. **Click the confirmation link** — this is required!

#### 2. Wait for results

- **Automatic checks**: 30 minutes to a few hours
- **Manual review** (first submission): A few days to 2 weeks
- **Track your submission**: [CRAN incoming dashboard](https://r-hub.github.io/cransays/articles/dashboard.html)

You'll receive an email when accepted or if changes are needed.

### If CRAN Asks for Changes

Don't panic — most first submissions get feedback.

1. **Fix the issues** in your code
2. **Bump the version** (e.g., `0.9.0` → `0.9.1`)
3. **Update `cran-comments.md`** with a "Resubmission" section:
   ```markdown
   ## Resubmission

   This is a resubmission. Changes made:
   - Fixed the URL that was returning 404
   - Reduced example runtime to under 5 seconds

   ## R CMD check results
   ...
   ```
4. **Publish a new GitHub Release** for the new version; the workflow resubmits

### CRAN Tips

| Rule | Details |
|------|---------|
| Submission frequency | Max once per month (unless responding to feedback) |
| Example runtime | Total < 5 seconds |
| Check runtime | Whole `R CMD check` under 10 minutes on CRAN's Windows machine (`tools/check-cran.R` bounds the tests) |
| Documentation | Every exported function's help page needs a `\value{}` section (there is no roxygen: the pages under `man/` are written by hand, but the actions' pages, which are generated) |
| Title | < 65 characters, no period at end |
| Description | Must end with a period |

---

## Publishing to r-universe

[r-universe](https://r-universe.dev) builds your package automatically from GitHub and provides pre-built binaries (no compilation needed for users).

### Option A: Manual Setup (recommended — works before CRAN)

1. **Create a new GitHub repo** named exactly: `theislab.r-universe.dev`
   - Go to: https://github.com/new
   - Make it **public**

2. **Add `packages.json`** to the repo root: copy
   `.github/r-universe/packages.json` from this repository, the registry entry
   for `cellucid` (its GitHub repository and the `main` branch). r-universe
   installs the Bioconductor packages in `Suggests` (SingleCellExperiment,
   SummarizedExperiment, S4Vectors, DelayedArray, anndataR, Rarr, rhdf5)
   itself.

3. **Install the r-universe GitHub App**:
   - Go to: https://github.com/apps/r-universe/installations/new
   - Select `theislab`
   - Grant access to all repositories

4. **Wait ~1 hour** for the first build

Your packages will appear at: https://theislab.r-universe.dev

### Option B: Auto-detection (after CRAN only)

Once your package is on CRAN with a GitHub URL in DESCRIPTION, r-universe can auto-detect it:

1. Just install the r-universe GitHub App (same link as above)
2. Wait up to 24 hours for auto-detection

### How Users Install from r-universe

```r
install.packages("cellucid", repos = "https://theislab.r-universe.dev")
```

---

## Publishing to conda

Goal: `mamba install -c conda-forge r-cellucid`

### Recommended: Get on CRAN first

conda-forge prefers to build R packages from CRAN tarballs. Once on CRAN:

1. Fork https://github.com/conda-forge/staged-recipes
2. Add a recipe under `recipes/r-cellucid/`
3. Submit a PR

conda-forge reviewers will help with the recipe format.

The conda-forge package name is `r-cellucid`, following conda-forge's
required `r-` prefix for R packages.

---

## Troubleshooting

### Where are the workflow artifacts?

1. Go to **Actions**
2. Click on the workflow run
3. Scroll to the bottom — **Artifacts** section
4. Download `r-source-tarball`

### CI fails with "pdflatex not available"

The release workflow installs TinyTeX and the declared LaTeX packages before building the vignette.

### CRAN rejected my package

Common issues and fixes:

| Issue | Fix |
|-------|-----|
| Examples take too long | Wrap slow examples in `\donttest{}` |
| Missing `\value` | Add a `\value{}` section to the `man/*.Rd` page of every exported function (an action's page is generated: change its source) |
| URLs don't work | Run `urlchecker::url_check()` locally and fix broken URLs |
| Title too long | Keep under 65 characters |
| Description doesn't end with period | Add a period |

### Need to update just the citation?

How Cellucid is cited is not edited here. It is written once, in the
`preferred-citation` block of `theislab/cellucid`'s `CITATION.cff`; from the
workspace, the citation sync script copies that block
into this repository's `CITATION.cff` and regenerates the citation in
`README.md` and `inst/CITATION`, and `--check` verifies every repository.
`tests/testthat/test-citation-contract.R` fails if a copy here drifts.

This repository's own software metadata in `CITATION.cff` (title, `version:`,
URLs) stays here: edit it directly and push. For changes that need a new
version, follow the full release process.

---

## Reference

### Package Naming

| Context | Name |
|---------|------|
| R package name | `cellucid` |
| GitHub repo | `cellucid-r` |
| What users type in R | `library(cellucid)` |
| CRAN | `cellucid` |
| conda-forge | `r-cellucid` |

R package names cannot contain `-`, so the package itself must stay `cellucid`.

### Files to Update for Each Release

| File | What changes |
|------|--------------|
| `DESCRIPTION` | `Version:` field (the source every other site is checked against) |
| `CITATION.cff` | `version:` field |
| `NEWS.md` | New section header added |
| `README.md` | "Active package version" block |
| `vignettes/installation.Rmd` | Every version mention |
| `cellucid-python/docs/user_guide/r_package/` | Manual: separate repository, no automated cross-check |

### GitHub Actions Workflows

| Workflow | Trigger | Purpose |
|----------|---------|---------|
| R-CMD-check | Push, PR, nightly, manual | Tests on Windows/macOS/Linux (a push: one Mac) |
| Publish to CRAN (`release.yaml`) | Published GitHub Release only | Runs every test, builds and checks the `.tar.gz`, attaches it to the release and submits it to CRAN |
| pkgdown | Push to main, manual | Deploys documentation website |

### Useful Links

| Resource | URL |
|----------|-----|
| Submit to CRAN | https://cran.r-project.org/submit.html |
| CRAN policies | https://cran.r-project.org/web/packages/policies.html |
| CRAN submission checklist | https://cran.r-project.org/web/packages/submission_checklist.html |
| Track CRAN submission | https://r-hub.github.io/cransays/articles/dashboard.html |
| r-universe setup | https://docs.r-universe.dev/publish/set-up.html |
| R Packages book | https://r-pkgs.org/ |
