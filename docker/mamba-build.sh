#!/usr/bin/env bash
set -euo pipefail

export MAMBA_ROOT_PREFIX=/opt/conda
ENV_NAME=scplotter
PREFIX="$MAMBA_ROOT_PREFIX/envs/$ENV_NAME"

# 1) Binary conda env: R 4.5 (ABI of the pwwang r-scplotter build) + r-scplotter
#    + all DESCRIPTION dependencies we ship + Jupyter with the R kernel.
#    Everything resolves as prebuilt packages from conda-forge, bioconda and
#    pwwang; pwwang::r-scplotter also sets the core dependency closure.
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

# 2) Install the current scplotter source over the conda build (same 0.10.1
#    version, current master code).
cp -a /src /tmp/scplotter-src
R CMD INSTALL --no-multiarch /tmp/scplotter-src
rm -rf /tmp/scplotter-src

# 3) GitHub-only pure-R packages: tidyprompt 0.5.0 (the pwwang conda build is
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

# 4) Register the R kernel and configure Jupyter to serve /notebooks and open
#    the example notebook on launch.
Rscript -e 'exit <- IRkernel::installspec(name = "ir", displayname = "R", user = FALSE); if (exit != 0) stop("IRkernel::installspec failed")'

mkdir -p /etc/jupyter "$PREFIX/etc/jupyter" /notebooks
cat > /etc/jupyter/jupyter_server_config.py <<'EOF'
# Notebook 7 / JupyterLab read ServerApp settings: listen on all interfaces,
# accept root and disable the token so the server works from the container.
# The server serves /notebooks and opens the example notebook on launch.
c = get_config()
c.ServerApp.ip = "0.0.0.0"
c.ServerApp.port = 8888
c.ServerApp.root_dir = "/notebooks"
c.ServerApp.open_browser = False
c.ServerApp.allow_root = True
c.IdentityProvider.token = ""
c.JupyterNotebookApp.default_url = "/notebooks/example.ipynb"
EOF
cp /etc/jupyter/jupyter_server_config.py "$PREFIX/etc/jupyter/jupyter_server_config.py"
cp /src/docker/example.ipynb /notebooks/example.ipynb

# 5) Preload scplotter in interactive R sessions (the entrypoint starts R).
R_HOME_DIR="$(R RHOME)"
mkdir -p "$R_HOME_DIR/etc"
cat >> "$R_HOME_DIR/etc/Rprofile.site" <<'EOF'

## scplotter image: load scplotter in interactive sessions
if (interactive()) {
  suppressPackageStartupMessages(library(scplotter))
}
EOF

# 6) Clean caches and temporary files in the same layer.
micromamba clean -a -y >/dev/null
rm -rf /tmp/* /root/.cache /root/.conda/pkgs /opt/conda/pkgs

# 7) Smoke tests after cleanup.
Rscript - <<'EOF'
d <- read.dcf(file.path(find.package("scplotter"), "DESCRIPTION"))
fields <- intersect(c("Depends", "Imports", "Suggests"), colnames(d))
pkgs <- trimws(sub("\\s*\\(.*", "", unlist(strsplit(paste(d[1, fields], collapse = ","), ","))))
pkgs <- setdiff(pkgs, c("R", ""))
ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
if (any(!ok)) stop("missing: ", paste(pkgs[!ok], collapse = ", "))
if (package_version(as.character(packageVersion("tidyprompt"))) < package_version("0.5.0")) {
  stop("tidyprompt too old: ", packageVersion("tidyprompt"))
}
if (!grepl("4326", as.character(terra::crs("EPSG:4326")))) {
  stop("PROJ database is not readable")
}

library(scplotter)
stopifnot(is.data.frame(cellphonedb_res), nrow(cellphonedb_res) == 437)
p <- CellDimPlot(pancreas_sub, group_by = "CellType")
f <- tempfile(fileext = ".png")
ggplot2::ggsave(f, p, width = 5, height = 4, dpi = 72)
stopifnot(file.size(f) > 0)
cat("smoke test OK:", length(pkgs), "dependencies\n")
EOF

# Jupyter checks: R kernel registered and notebook imports.
kernelspecs="$(jupyter kernelspec list)"
case "$kernelspecs" in
  *" ir"*) ;;
  *) echo "R kernel missing from: $kernelspecs"; exit 1 ;;
esac
python3 -c "import notebook, jupyterlab; print('notebook', notebook.__version__, '| jupyterlab', jupyterlab.__version__)"

# Example notebook: valid JSON, R kernel selected, first cell loads scplotter.
python3 -c "import json; nb = json.load(open('/notebooks/example.ipynb')); assert nb['metadata']['kernelspec']['name'] == 'ir'; assert nb['cells'][0]['source'][0].strip() == 'library(scplotter)'; print('example notebook OK')"

# Starting `jupyter notebook` redirects to the example notebook.
(jupyter notebook --no-browser > /tmp/jupyter-smoke.log 2>&1 &)
python3 - <<'EOF'
import time, urllib.error, urllib.request


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None


opener = urllib.request.build_opener(NoRedirect)
loc = None
for _ in range(30):
    try:
        resp = opener.open("http://127.0.0.1:8888/", timeout=2)
        loc = f"status {resp.status}"
        break
    except urllib.error.HTTPError as err:
        loc = err.headers.get("Location", "")
        break
    except Exception:
        time.sleep(1)
assert loc is not None and loc.startswith("/notebooks/example.ipynb"), loc
print("jupyter default notebook OK")
EOF
pkill -f jupyter || true

# Default entrypoint preloads scplotter in interactive R sessions.
cat > /tmp/preload_check.R <<'EOF'
cat("scplotter_loaded:", "package:scplotter" %in% search(), "\n")
quit("no", status = 0)
EOF
preload_out=$(R --quiet --interactive < /tmp/preload_check.R)
rm -f /tmp/preload_check.R
case "$preload_out" in
  *"scplotter_loaded: TRUE"*) ;;
  *) echo "preload check failed: $preload_out"; exit 1 ;;
esac
echo "jupyter and preload checks OK"
