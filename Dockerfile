FROM rocker/shiny:4.4.3

LABEL org.opencontainers.image.title="ProteoScopeR"
LABEL org.opencontainers.image.version="1.0.0"
LABEL org.opencontainers.image.authors="Benbo Gao <gaobenbo@gmail.com>"

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
      libcurl4-openssl-dev \
      libfontconfig1-dev \
      libfreetype6-dev \
      libfribidi-dev \
      libharfbuzz-dev \
      libjpeg-dev \
      libpng-dev \
      libssl-dev \
      libtiff-dev \
      libxml2-dev \
      pandoc \
      zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

COPY install_dependencies.R /tmp/install_dependencies.R
RUN Rscript /tmp/install_dependencies.R

COPY . /tmp/ProteoScopeR
RUN R CMD INSTALL /tmp/ProteoScopeR

EXPOSE 3838

CMD ["R", "-e", "ProteoScopeR::run_app(host='0.0.0.0', port=3838, launch.browser=FALSE)"]
