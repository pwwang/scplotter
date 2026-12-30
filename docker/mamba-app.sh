#!/usr/bin/env bash
set -euo pipefail

export MAMBA_ROOT_PREFIX=/opt/conda
PREFIX="$MAMBA_ROOT_PREFIX/envs/scplotter"
export PATH="$PREFIX/bin:$PATH"
export PROJ_DATA="$PREFIX/share/proj"
export GDAL_DATA="$PREFIX/share/gdal"
export GDAL_DRIVER_PATH="$PREFIX/lib/gdalplugins"
export CPL_ZIP_ENCODING=UTF-8

# 1) Install the application source on top of the dependency stage.
R CMD INSTALL --no-multiarch /tmp/scplotter-src
rm -rf /tmp/scplotter-src

# 2) Configure Jupyter to serve /notebooks and open the example notebook.
#    /notebooks/example.ipynb is copied by the Dockerfile.
mkdir -p /etc/jupyter "$PREFIX/etc/jupyter"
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

# 3) Preload scplotter in interactive R sessions (the entrypoint starts R).
R_HOME_DIR="$(R RHOME)"
mkdir -p "$R_HOME_DIR/etc"
cat >> "$R_HOME_DIR/etc/Rprofile.site" <<'EOF'

## scplotter image: load scplotter in interactive sessions
if (interactive()) {
  suppressPackageStartupMessages(library(scplotter))
}
EOF

# 4) Smoke tests after installing the application.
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
