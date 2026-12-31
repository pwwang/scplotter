# Using scplotter with Conda and Docker

## Overview

`scplotter` is distributed both as a Conda package and as a Docker
image. Use the Conda package when you want a prebuilt R environment in
your own Conda environment without compiling system libraries from
source or running a container. Use the Docker image when you want a
self-contained environment with `scplotter`, its dependencies, and
Jupyter Notebook/Lab with an R kernel ready to run.

## Conda package

- **Package identifier:** `pwwang::r-scplotter` (`conda/meta.yaml`: name
  `r-scplotter`, version `0.11.0`, build `1`, license `GPL-3`).
- **Channels:** `conda-forge`, `bioconda`, and `pwwang`.
  `conda/meta.yaml` has no `channels:` section; it pulls
  `pwwang::bioconductor-screpertoire=2.9`, `pwwang::r-plotthis`, and
  `pwwang::r-tidyprompt` from `pwwang`.
- **Supported environment:** `conda/meta.yaml` defines no OS or
  architecture selectors and no `noarch` flag, and leaves `r-base`
  unpinned; `DESCRIPTION` requires `R (>= 4.5.0)`. `conda/build.sh` sets
  `DISABLE_AUTOBREW=1` so the build uses Conda shared libraries instead
  of Homebrew bottles.
- **Prerequisites:** Conda (or micromamba) with access to the
  `conda-forge`, `bioconda`, and `pwwang` channels.

``` bash
conda install -c conda-forge -c bioconda -c pwwang pwwang::r-scplotter
```

``` r
library(scplotter)
```

`conda/meta.yaml` lists the following packages in both `host` and `run`:
`r-base`, `r-callr`, `r-seuratobject`,
`pwwang::bioconductor-screpertoire=2.9`, `pwwang::r-plotthis`,
`r-gridgraphics`, `r-metap >=1.12`, `r-seurat`, and
`pwwang::r-tidyprompt`. The recipe test runs
`$R -e "library('scplotter')"`.

Install optional packages with compiled or Bioconductor dependencies
from `conda-forge` or `bioconda` (for example `hdf5r`, `multtest`, and
`ComplexHeatmap`) to avoid missing system-library issues.

To build the package locally from the recipe (it strips any line
starting with `Priority:` from `DESCRIPTION` and runs
`${R} CMD INSTALL --build . ${R_ARGS} --no-staged-install`):

``` bash
conda build conda -c conda-forge -c bioconda -c pwwang
```

### Conda limitations

- Only 3 of the 34 `Suggests` packages in `DESCRIPTION` are listed in
  `conda/meta.yaml`: `metap`, `tidyprompt`, and `callr`. Install other
  optional packages separately when needed.
- `DESCRIPTION` requires `tidyprompt (>= 0.5.0)` for `SCPlotterChat`,
  while `docker/mamba-deps.sh` notes that the `pwwang` Conda build of
  `r-tidyprompt` is `0.0.1`. Install `KennispuntTwente/tidyprompt` from
  GitHub if you need `SCPlotterChat`.
- `conda/meta.yaml` pins `pwwang::bioconductor-screpertoire=2.9`, while
  `DESCRIPTION` requires `scRepertoire (>= 2.7.3)` and `Remotes` names
  `BorchLab/scRepertoire@v2.7.3` and `BorchLab/immApex@1.4.0`.
- Jupyter and the `ir` kernel are not included.
- No workflow in `.github/workflows/` publishes the Conda package.

## Docker image

- **Image identifier:** `justold/scplotter` (note:
  `.github/workflows/docker.yml` currently sets
  `IMAGE_NAME: pwwang/scplotter`, and the latest version is `0.11.0`).
- **Tags:** pushing a tag matching `[0-9]*` or `v[0-9]*` builds and
  pushes `<version>` (with a leading `v` stripped) and `latest`;
  repository tags are bare versions (latest: `0.11.0`). Pushes to
  `master`, pull requests touching `Dockerfile`, `.dockerignore`,
  `docker/**`, or `.github/workflows/docker.yml`, and non-tag
  `workflow_dispatch` runs build `:ci` with `push=false`.
- **Supported environment:** CI builds `linux/amd64` only with
  `provenance: false`. The base image is
  `mambaorg/micromamba:2-ubuntu24.04`, with the Conda environment at
  `/opt/conda/envs/scplotter` (`r-base=4.5`, channels `conda-forge`,
  `bioconda`, `pwwang`).
- **What it provides:**
  - `scplotter` installed from the repository source with all 49 non-R
    `DESCRIPTION` dependencies.
  - A two-stage build (`Dockerfile`): the `scplotter-deps` stage creates
    the Conda environment (`r-scplotter=0.11.0` for dependency closure,
    then removes `$PREFIX/lib/R/library/scplotter`), installs
    GitHub-only pure-R packages (`tidyprompt`, `GiottoUtils`,
    `GiottoClass`, `GiottoData`) from `HEAD.tar.gz`, registers the `ir`
    Jupyter kernel, and cleans caches; the `scplotter` stage copies
    `DESCRIPTION`, `NAMESPACE`, `R/`, `data/`, `inst/`, `man/`,
    `docker/entrypoint.sh`, `docker/example.ipynb`, and
    `docker/mamba-app.sh`, runs `R CMD INSTALL --no-multiarch`, writes
    Jupyter and R startup configuration, and runs smoke tests.
  - Interactive R preloads `scplotter` through
    `$(R RHOME)/etc/Rprofile.site`
    (`/opt/conda/envs/scplotter/lib/R/etc/Rprofile.site`), guarded by
    `if (interactive())`.
  - Jupyter Notebook and JupyterLab (`notebook`, `jupyterlab`,
    `r-irkernel`) with the `ir` kernel (display name `R`) and
    `/notebooks/example.ipynb` (first cell
    [`library(scplotter)`](https://github.com/pwwang/scplotter), second
    cell `CellDimPlot(pancreas_sub, group_by = "CellType")`).
- **Prerequisites:** Docker with BuildKit for local builds
  (`# syntax=docker/dockerfile:1`). For `SCPlotterChat`, pass an API key
  at runtime, for example `OPENAI_API_KEY`.

### Docker configuration

Key environment variables set in `Dockerfile`:

- `MAMBA_ROOT_PREFIX=/opt/conda` and
  `PATH=/opt/conda/envs/scplotter/bin:/opt/conda/bin:...`
- `LANG=C.UTF-8` and `LC_ALL=C.UTF-8`
- `PROJ_DATA=/opt/conda/envs/scplotter/share/proj`,
  `GDAL_DATA=/opt/conda/envs/scplotter/share/gdal`,
  `GDAL_DRIVER_PATH=/opt/conda/envs/scplotter/lib/gdalplugins`, and
  `CPL_ZIP_ENCODING=UTF-8`

Port `8888` is exposed. The entrypoint is
`/usr/local/bin/entrypoint.sh`: it passes arguments through `exec "$@"`,
or runs `R --quiet` when no arguments are given. `CMD` is `["R"]`.

Jupyter configuration is written to both
`/etc/jupyter/jupyter_server_config.py` and
`/opt/conda/envs/scplotter/etc/jupyter/jupyter_server_config.py` with:
`ServerApp.ip = "0.0.0.0"`, `ServerApp.port = 8888`,
`ServerApp.root_dir = "/notebooks"`, `ServerApp.open_browser = False`,
`ServerApp.allow_root = True`, `IdentityProvider.token = ""`, and
`JupyterNotebookApp.default_url = "/notebooks/example.ipynb"`.

### Docker usage

``` bash
# Pull a release image (replace VERSION with a published tag, e.g. 0.11.0)
docker pull justold/scplotter:latest

# Start interactive R (scplotter is preloaded)
docker run --rm -it justold/scplotter:latest

# Start Jupyter Notebook on port 8888 (opens /notebooks/example.ipynb)
docker run --rm -p 8888:8888 justold/scplotter:latest jupyter notebook --no-browser

# Pass an API key for SCPlotterChat
docker run --rm -it -e OPENAI_API_KEY="$OPENAI_API_KEY" justold/scplotter:latest

# Build the image locally
docker build -t justold/scplotter:latest .
```

Publishing through `.github/workflows/docker.yml` uses repository
secrets `DOCKERHUB_USERNAME` and `DOCKERHUB_PASSWORD` (login is skipped
on `pull_request`) and GitHub Actions buildx caching
(`type=gha,scope=scplotter`, `mode=max`).

### Docker limitations

- Jupyter runs as `root` on `0.0.0.0` with token authentication disabled
  (`IdentityProvider.token = ""`). Publish port `8888` only on trusted
  networks or override the Jupyter settings.
- CI builds `linux/amd64` only.
- `docker/mamba-deps.sh` fetches `tidyprompt`, `GiottoUtils`,
  `GiottoClass`, and `GiottoData` from `HEAD.tar.gz` rather than pinned
  tags or commits, and leaves most Conda package versions unpinned
  beyond `r-base=4.5`, `r-scplotter=0.11.0`, and `r-metap>=1.12`.
- `docker/mamba-deps.sh` pins `r-scplotter=0.11.0` to resolve the
  dependency closure; update it when releasing a new version whose
  dependencies change.
- `.dockerignore` and `Dockerfile` exclude `tests/`, `vignettes/`,
  `docs/`, `notebooks/`, `benchmarks/`, `conda/`, `tools/`, `pkgdown/`,
  `SKILL.md`, and `*.tar.gz` from the build context or installed image.
- `docker/build.sh` and `docker/install.R` remain in the repository from
  an earlier apt/source recipe and are unused by the current
  `Dockerfile`.
- Images are pushed only when a tag matching `[0-9]*` or `v[0-9]*` is
  pushed.

## Docker vs Conda

| Aspect | Conda (`pwwang::r-scplotter`) | Docker (`justold/scplotter`) |
|----|----|----|
| Primary use | Local R environment | Reproducible container or Jupyter |
| R version | `r-base` unpinned (`>= 4.5.0` in `DESCRIPTION`) | `r-base=4.5` on Ubuntu 24.04 |
| `Suggests` included | 3 of 34 (`metap`, `tidyprompt`, `callr`) | All 34 (49 non-R dependencies total) |
| `tidyprompt` | `pwwang::r-tidyprompt` (`0.0.1` per `mamba-deps.sh`) | GitHub `HEAD` (checked `>= 0.5.0`) |
| Giotto packages | Excluded | GitHub `HEAD` (`Utils`, `Class`, `Data`) |
| `scRepertoire` | Pinned `pwwang::bioconductor-screpertoire=2.9` | Resolved via Conda closure |
| Jupyter and `ir` kernel | Absent | Included with `/notebooks/example.ipynb` |
| Platform constraint | Unconstrained in `conda/meta.yaml` | `linux/amd64` only in CI |
| Automatic `scplotter` load | Standard [`library(scplotter)`](https://github.com/pwwang/scplotter) | Preloaded in interactive R |
| CI publishing | Absent from `.github/workflows/` | `.github/workflows/docker.yml` (tags only) |
