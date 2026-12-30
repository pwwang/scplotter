#!/usr/bin/env bash
set -euo pipefail

export MAMBA_ROOT_PREFIX=/opt/conda
ENV_NAME=scplotter
PREFIX="$MAMBA_ROOT_PREFIX/envs/$ENV_NAME"

# 1) Binary conda env: R 4.5 (ABI of the pwwang r-scplotter build) + r-scplotter
#    (used for its dependency closure) + all DESCRIPTION dependencies we ship
#    + Jupyter with the R kernel. Everything resolves as prebuilt packages from
#    conda-forge, bioconda and pwwang.
micromamba create -y -n "$ENV_NAME" --override-channels \
  -c conda-forge -c bioconda -c pwwang \
  r-base=4.5 r-scplotter=0.10.1 \
  r-callr r-seuratobject r-gridgraphics "r-metap>=1.12" r-seurat r-tidyprompt \
  bioconductor-complexheatmap r-testthat r-data.table r-matrix \
  r-ggalluvial r-ggforce r-ggpubr r-ggraph r-ggridges r-ggupset \
  r-ggwordcloud r-ggvenndiagram r-hexbin r-igraph r-clustree r-concaveman \
  r-scattermore r-inext r-tidygraph r-knitr r-rmarkdown r-terra r-hdf5r \
  r-proxyc r-metr r-plotly r-tidyseurat r-gglogger \
  r-dbscan r-deldir r-matrixstats r-checkmate r-gtools r-progressr r-r.utils \
  r-reticulate r-s7 r-httr2 r-glue r-cli r-magrittr r-lifecycle r-rprojroot \
  jupyterlab notebook r-irkernel

export PATH="$PREFIX/bin:$PATH"
export PROJ_DATA="$PREFIX/share/proj"
export GDAL_DATA="$PREFIX/share/gdal"
export GDAL_DRIVER_PATH="$PREFIX/lib/gdalplugins"
export CPL_ZIP_ENCODING=UTF-8

# This stage provides dependencies only. Remove the conda scplotter package;
# the application source is installed in the final stage.
rm -rf "$PREFIX/lib/R/library/scplotter"

# 2) GitHub-only pure-R packages: tidyprompt 0.5.0 (the pwwang conda build is
#    0.0.1) and the Giotto packages (Suggests for spatial support).
python3 - <<'PY'
import os, urllib.request

os.makedirs("/tmp/rpkgs", exist_ok=True)
urls = {
    "tidyprompt": "https://github.com/KennispuntTwente/tidyprompt/archive/HEAD.tar.gz",
    "GiottoUtils": "https://github.com/giotto-suite/GiottoUtils/archive/HEAD.tar.gz",
    "GiottoClass": "https://github.com/giotto-suite/GiottoClass/archive/HEAD.tar.gz",
    "GiottoData": "https://github.com/giotto-suite/GiottoData/archive/HEAD.tar.gz",
}
for name, url in urls.items():
    urllib.request.urlretrieve(url, f"/tmp/rpkgs/{name}.tar.gz")
    print("downloaded", name)
PY

for pkg in tidyprompt GiottoUtils GiottoClass GiottoData; do
  R CMD INSTALL "/tmp/rpkgs/$pkg.tar.gz"
done
rm -rf /tmp/rpkgs

# 3) Register the Jupyter R kernel.
Rscript -e 'exit <- IRkernel::installspec(name = "ir", displayname = "R", user = FALSE); if (exit != 0) stop("IRkernel::installspec failed")'

# 4) Clean caches and temporary files in the same layer.
micromamba clean -a -y >/dev/null
rm -rf /tmp/* /root/.cache /root/.conda/pkgs /opt/conda/pkgs

echo "deps stage OK"
