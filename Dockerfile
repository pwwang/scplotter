# syntax=docker/dockerfile:1

# Stage 1: dependencies only.
# It copies only docker/mamba-deps.sh, never the scplotter source files, so
# source changes keep this stage cached and are not rebuilt.
FROM mambaorg/micromamba:2-ubuntu24.04 AS scplotter-deps

USER root

ENV MAMBA_ROOT_PREFIX=/opt/conda
ENV PATH=/opt/conda/envs/scplotter/bin:/opt/conda/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin
ENV LANG=C.UTF-8
ENV LC_ALL=C.UTF-8
ENV PROJ_DATA=/opt/conda/envs/scplotter/share/proj
ENV GDAL_DATA=/opt/conda/envs/scplotter/share/gdal
ENV GDAL_DRIVER_PATH=/opt/conda/envs/scplotter/lib/gdalplugins
ENV CPL_ZIP_ENCODING=UTF-8

COPY docker/mamba-deps.sh /opt/scplotter/mamba-deps.sh
RUN bash /opt/scplotter/mamba-deps.sh

# Stage 2: the application, built on the cached dependency stage.
# Only source files and runtime assets are added here; R CMD INSTALL and the
# smoke tests rerun when these files change.
FROM scplotter-deps AS scplotter

USER root

COPY DESCRIPTION NAMESPACE /tmp/scplotter-src/
COPY R /tmp/scplotter-src/R
COPY data /tmp/scplotter-src/data
COPY inst /tmp/scplotter-src/inst
COPY man /tmp/scplotter-src/man

COPY docker/entrypoint.sh /usr/local/bin/entrypoint.sh
COPY docker/example.ipynb /notebooks/example.ipynb
COPY docker/mamba-app.sh /tmp/mamba-app.sh

RUN chmod 0755 /usr/local/bin/entrypoint.sh /tmp/mamba-app.sh \
    && bash /tmp/mamba-app.sh \
    && rm -f /tmp/mamba-app.sh

EXPOSE 8888

ENTRYPOINT ["/usr/local/bin/entrypoint.sh"]
CMD ["R"]
