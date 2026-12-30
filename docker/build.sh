#!/usr/bin/env bash
set -euo pipefail

# Skip apt-installed docs/man/locales/etc. from this layer.
cat > /etc/apt/apt.conf.d/99-no-docs <<'EOF'
DPkg::Options {
  "--path-exclude=/usr/share/doc/*";
  "--path-exclude=/usr/share/man/*";
  "--path-exclude=/usr/share/info/*";
  "--path-exclude=/usr/share/locale/*";
  "--path-exclude=/usr/share/bash-completion/*";
  "--path-exclude=/usr/share/zsh/*";
  "--path-exclude=/usr/share/applications/*";
  "--path-exclude=/usr/share/icons/*";
  "--path-exclude=/usr/share/mime/*";
};
EOF

apt-get update

# Prebuilt r-cran-* for packages with heavy native deps (GDAL/GEOS/PROJ,
# libnode, HDF5, ICU, fontconfig, ...). Build-only headers are for textshaping.
# cmake is needed by nloptr; libuv1-dev by fs; libfftw3-dev by qqconf. The
# runtime libraries (libuv1, libfftw3-double3) are named explicitly so they
# survive the apt autoremove below.
apt-get install -y --no-install-recommends \
  ca-certificates \
  r-cran-terra r-cran-sf r-cran-v8 r-cran-igraph r-cran-hdf5r \
  r-cran-stringi r-cran-systemfonts r-cran-gsl r-cran-sparsem \
  r-cran-xml2 r-cran-openssl r-cran-rcpptoml \
  libfontconfig1-dev libfreetype-dev libfribidi-dev libharfbuzz-dev \
  cmake libuv1-dev libfftw3-dev libuv1 libfftw3-double3

Rscript /src/docker/install.R

cp -a /src /tmp/scplotter-src
R CMD INSTALL --no-multiarch /tmp/scplotter-src
rm -rf /tmp/scplotter-src

# Drop build-only libraries and everything apt considers orphaned. This must
# happen BEFORE the Jupyter stack is installed: with this apt (3.x) a
# `purge --auto-remove` here also removed manually installed jupyter-notebook,
# jupyterlab and python3-notebook (741 packages, 1.2 GB).
apt-get purge -y --auto-remove \
  libfontconfig1-dev libfreetype-dev libfribidi-dev libharfbuzz-dev \
  cmake libuv1-dev libfftw3-dev
apt-get clean
rm -rf /var/lib/apt/lists/* /var/cache/apt/*

# Jupyter Notebook / Lab (python3; jupyter-notebook pulls jupyterlab and
# jupyter-core) and the R kernel (r-cran-irkernel brings pbdZMQ, IRdisplay and
# repr). Installed after the purge so autoremove cannot remove them.
apt-get update
apt-get install -y --no-install-recommends \
  python3 jupyter-notebook jupyter-client r-cran-irkernel

# Register the Jupyter R kernel (system-wide) and set notebook defaults so it
# can run from the container and be reached through a published port.
Rscript -e 'exit <- IRkernel::installspec(name = "ir", displayname = "R", user = FALSE); if (exit != 0) stop("IRkernel::installspec failed")'

mkdir -p /etc/jupyter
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

# Example notebook: R kernel selected, first cell loads scplotter.
mkdir -p /notebooks
cat > /notebooks/example.ipynb <<'EOF'
{
 "cells": [
  {
   "cell_type": "code",
   "execution_count": null,
   "id": "00000000-0000-4000-8000-000000000001",
   "metadata": {},
   "outputs": [],
   "source": [
    "library(scplotter)\n"
   ]
  },
  {
   "cell_type": "code",
   "execution_count": null,
   "id": "00000000-0000-4000-8000-000000000002",
   "metadata": {},
   "outputs": [],
   "source": [
    "CellDimPlot(pancreas_sub, group_by = \"CellType\")\n"
   ]
  }
 ],
 "metadata": {
  "kernelspec": {
   "display_name": "R",
   "language": "R",
   "name": "ir"
  },
  "language_info": {
   "name": "R"
  }
 },
 "nbformat": 4,
 "nbformat_minor": 5
}
EOF

# Preload scplotter in interactive R sessions (the entrypoint starts R).
cat >> /usr/lib/R/etc/Rprofile.site <<'EOF'

## scplotter image: load scplotter in interactive sessions
if (interactive()) {
  suppressPackageStartupMessages(library(scplotter))
}
EOF

RLIBS="/usr/local/lib/R/site-library /usr/lib/R/site-library"

for lib in $RLIBS; do
  [ -d "$lib" ] || continue

  # Drop older apt copies shadowed by CRAN/GitHub installs in the first libPath
  if [ "$lib" = /usr/lib/R/site-library ]; then
    for d in /usr/local/lib/R/site-library/*; do
      rm -rf "$lib/$(basename "$d")"
    done
  fi

  # Package docs/tests/data. Kept data dirs are required at runtime.
  for pkg in "$lib"/*; do
    [ -d "$pkg" ] || continue
    for sub in help doc html vignettes demo Demo tests data extdata data-raw; do
      case "$pkg/$sub" in
        */SeuratObject/data|*/Seurat/data|*/plotthis/data|*/enrichit/data|*/enrichit/extdata|*/HGNChelper/data|*/scRepertoire/data|*/scplotter/data) ;;
        *) rm -rf "$pkg/$sub" ;;
      esac
    done
  done

  # Nested test dirs (package roots are depth 1, so the testthat pkg survives)
  find "$lib" -mindepth 2 -type d \( \
    -name testthat -o -name tinytest -o -name unitTests -o -name testme \
    -o -name testdata -o -name unittests -o -name paramtest \
    -o -name test-scripts -o -name testfiles -o -name examples \
    -o -name exampleData \
    \) -prune -exec rm -rf {} +

  find "$lib" \( -name '*.Rd' -o -name '*.a' -o -name '*.o' \) -delete
  rm -f "$lib"/*/README* "$lib"/*/NEWS* "$lib"/*/CHANGELOG* "$lib"/*/ChangeLog*

  # Compile-time only headers and build-only packages
  rm -rf "$lib"/{Rcpp,RcppEigen,RcppArmadillo,RcppParallel,RcppThread,RcppHNSW,RcppAnnoy}/include
  rm -rf "$lib"/{BH,BiocManager,assorthead,remotes}
done

apt-get clean
rm -rf /var/lib/apt/lists/* /var/cache/apt/* /var/log/apt /tmp/* /root/.cache \
  /etc/apt/apt.conf.d/99-no-docs

# Verify after cleanup so it also proves pruning didn't break anything.
Rscript - <<'EOF'
d <- read.dcf(file.path(find.package("scplotter"), "DESCRIPTION"))
fields <- intersect(c("Depends", "Imports", "Suggests"), colnames(d))
pkgs <- trimws(sub("\\s*\\(.*", "", unlist(strsplit(paste(d[1, fields], collapse = ","), ","))))
pkgs <- setdiff(pkgs, c("R", ""))
ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
if (any(!ok)) stop("missing: ", paste(pkgs[!ok], collapse = ", "))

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
