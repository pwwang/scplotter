# syntax=docker/dockerfile:1

FROM mambaorg/micromamba:2-ubuntu24.04

USER root
ARG DEBIAN_FRONTEND=noninteractive

ENV MAMBA_ROOT_PREFIX=/opt/conda
ENV PATH=/opt/conda/envs/scplotter/bin:/opt/conda/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin
ENV LANG=C.UTF-8
ENV LC_ALL=C.UTF-8
ENV PROJ_DATA=/opt/conda/envs/scplotter/share/proj
ENV GDAL_DATA=/opt/conda/envs/scplotter/share/gdal
ENV GDAL_DRIVER_PATH=/opt/conda/envs/scplotter/lib/gdalplugins
ENV CPL_ZIP_ENCODING=UTF-8

# Single layer: micromamba env (R 4.5 + scplotter + DESCRIPTION deps + Jupyter
# + R kernel), current scplotter and pure-R GitHub packages, Jupyter config,
# example notebook, entrypoint preload, cleanup and smoke tests.
RUN --mount=type=bind,source=.,target=/src bash /src/docker/mamba-build.sh

# The entrypoint starts R by default (scplotter is preloaded in interactive
# sessions via Rprofile.site); pass a command to replace the default, e.g.
# `bash` or `jupyter notebook`.
COPY docker/entrypoint.sh /usr/local/bin/entrypoint.sh
RUN chmod 0755 /usr/local/bin/entrypoint.sh

# Jupyter Notebook / Lab port
EXPOSE 8888

ENTRYPOINT ["/usr/local/bin/entrypoint.sh"]
CMD ["R"]
