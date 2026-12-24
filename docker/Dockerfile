# Map-preparation stage: the official QGIS image (qgis_process with the GRASS, GDAL and
# QGIS native providers, GDAL Python, numpy) plus this package and its QGIS plugin, so
# qgis_process also has the rffm provider and the model rffm:mappreparation.
#   docker build -f docker/Dockerfile -t rffm-data-pipeline .
#   docker run --rm -u "$(id -u):$(id -g)" -v "$PWD/examples/synthetic:/project" \
#       rffm-data-pipeline prepare /project -o /project/maps
ARG QGIS_IMAGE=qgis/qgis:4.4.1
FROM ${QGIS_IMAGE}

# Links the package on ghcr.io to the repository (.github/workflows/image.yml publishes it).
LABEL org.opencontainers.image.source=https://github.com/AliSafari-IT/rffm-data-pipeline

ENV QT_QPA_PLATFORM=offscreen \
    GDAL_PAM_ENABLED=NO \
    PYTHONDONTWRITEBYTECODE=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    PIP_BREAK_SYSTEM_PACKAGES=1 \
    HOME=/tmp/rffm-home

# numpy comes from the image (Debian/Ubuntu package); only add pytest for the test run.
RUN python3 -m pip install --no-cache-dir "pytest>=8" \
 && mkdir -p "$HOME" && chmod 1777 "$HOME"

COPY pyproject.toml README.md /opt/rffm-data-pipeline/
COPY src /opt/rffm-data-pipeline/src
COPY qgis-model /opt/rffm-data-pipeline/qgis-model
RUN python3 -m pip install --no-cache-dir --no-deps /opt/rffm-data-pipeline \
 && rffm-maps qgis-plugin >/dev/null \
 && for p in grassprovider gdalprovider qgisprovider rffm_maps; do qgis_process plugins enable "$p" >/dev/null; done \
 && chmod -R a+rwX "$HOME"

WORKDIR /work
ENTRYPOINT ["rffm-maps"]
CMD ["--help"]
