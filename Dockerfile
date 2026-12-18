# syntax=docker/dockerfile:1.7
#
# ferx: R package + Rust (ferx-core) engine + RStudio Server
#
# Build (from this directory):
#   docker build -t ferx:latest .
#
# Run RStudio Server (on this machine only, with a password you choose; the
# image holds no password - rocker sets it from PASSWORD at start-up):
#   docker run --rm -p 127.0.0.1:8787:8787 -e PASSWORD='<your password>' ferx:latest
#   -> http://localhost:8787   user: rstudio
#
# Run the ferx CLI directly:
#   docker run --rm -v "$PWD:/work" -w /work ferx:latest ferx model.ferx --data data.csv
#
# ferx-core's gradients are pure stable Rust, so the image builds against the
# stock stable toolchain - no custom rustc/LLVM build is needed.

# ===========================================================================
# Final image based on rocker/tidyverse.
# ===========================================================================
# Pinned to a specific R release tag for reproducible builds (avoid :latest drift).
FROM rocker/tidyverse:4.6.2

# ferx's own code is MIT; the package and the CLI link ferx-search
# (LGPL-3.0-or-later) and NLopt (LGPL-2.1-or-later). Their texts and notices
# are installed under /usr/local/share/doc/ferx (#773). The non-commercial
# mbma_naproxen (#831) and mbma_canakinumab examples are kept out of the image
# by .dockerignore.
LABEL org.opencontainers.image.licenses="MIT AND LGPL-3.0-or-later AND LGPL-2.1-or-later"

# ---------------------------------------------------------------------------
# 1. System build + runtime deps.
# ---------------------------------------------------------------------------
RUN apt-get update && apt-get install -y --no-install-recommends \
        cmake ninja-build lld libssl-dev pkg-config \
        python3 build-essential curl git ca-certificates \
        libzstd-dev \
    && rm -rf /var/lib/apt/lists/*

# ---------------------------------------------------------------------------
# 2. rustup + stable toolchain. CARGO_HOME/RUSTUP_HOME under /opt so the
#    `rstudio` user can use the toolchain too.
# ---------------------------------------------------------------------------
ENV CARGO_HOME=/opt/cargo \
    RUSTUP_HOME=/opt/rustup \
    PATH=/opt/cargo/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin

RUN curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs \
        | sh -s -- -y --default-toolchain stable --profile minimal \
    && chmod -R a+rX /opt/cargo /opt/rustup

# ---------------------------------------------------------------------------
# 3. Build the `ferx` CLI at the ferx-core commit src/rust/Cargo.lock pins -
#    the same engine the R package builds below - with the package's feature
#    set (CARGO_FEATURES in src/Makevars). `+stable` because ferx-core's own
#    rust-toolchain.toml names nightly, which rustup would auto-install.
#    The source goes to /tmp/ferx-core and is deleted: a checkout at
#    /opt/ferx-core would sit exactly where src/Makevars looks for a sibling
#    (../../ferx-core from /opt/ferx/src) and be patched into the package build.
#    Same recipe as Dockerfile.slim.
# ---------------------------------------------------------------------------
COPY src/rust/Cargo.lock /tmp/ferx-Cargo.lock
RUN set -eux; \
    rev="$(sed -n 's|^source = "git+https://github.com/FeRx-NLME/ferx-core?branch=[^#]*#\([0-9a-f]\{40\}\)"$|\1|p' \
             /tmp/ferx-Cargo.lock | sort -u)"; \
    case "$rev" in \
        ''|*[!0-9a-f]*) \
            echo "Dockerfile: expected exactly one ferx-core revision in src/rust/Cargo.lock, got: '$rev'" >&2; \
            exit 1;; \
    esac; \
    git init -q /tmp/ferx-core; \
    cd /tmp/ferx-core; \
    git fetch -q --depth 1 https://github.com/FeRx-NLME/ferx-core "$rev"; \
    git checkout -q FETCH_HEAD; \
    cargo +stable build --release --locked -p ferx-cli \
        --features ferx-core/ci,ferx-core/nn,ferx-core/survival,ferx-core/markov; \
    install -m 0755 target/release/ferx /usr/local/bin/ferx; \
    mkdir -p /usr/local/share/doc/ferx; \
    /usr/local/bin/ferx --licenses > /usr/local/share/doc/ferx/ferx-cli-LICENSES.txt; \
    grep -q 'GNU LESSER GENERAL PUBLIC LICENSE' /usr/local/share/doc/ferx/ferx-cli-LICENSES.txt; \
    cd /; \
    rm -rf /tmp/ferx-core /tmp/ferx-Cargo.lock \
           /opt/cargo/registry/cache /opt/cargo/registry/src /opt/cargo/git

# ---------------------------------------------------------------------------
# 4. Copy the R package source and install it. With no sibling checkout, the
#    Rust staticlib builds from the ferx-core commit src/rust/Cargo.lock pins
#    (on stable: src/Makevars writes the toolchain file). Copy its license
#    notices (#773) beside the CLI's in /usr/local/share/doc/ferx, failing the
#    build if one is missing. Then clean all build/caching state.
#    vpc (Suggests) is pinned to VPC_VERSION and installed first, so
#    install_deps(upgrade = 'never') keeps it (#830): ferx_vpc(pred_corr = TRUE)
#    on censored data needs vpc >= 1.2.9. Keep VPC_VERSION equal to
#    Dockerfile.slim's; the docker workflow checks it.
# ---------------------------------------------------------------------------
ARG VPC_VERSION=1.3.11
COPY . /opt/ferx
RUN set -eux; \
    R -e "if (!requireNamespace('remotes', quietly=TRUE)) install.packages('remotes')"; \
    R -e "remotes::install_version('vpc', version = '${VPC_VERSION}', upgrade = 'never')"; \
    R -e "remotes::install_deps('/opt/ferx', dependencies=TRUE, upgrade='never')"; \
    Rscript -e "stopifnot(packageVersion('vpc') == '${VPC_VERSION}')"; \
    R CMD INSTALL --no-multiarch /opt/ferx; \
    pkg="$(Rscript -e 'cat(system.file(package = "ferx"))')"; \
    for f in LICENSE COPYRIGHTS THIRD-PARTY-NOTICES.txt licenses/LGPL-3.0.txt \
             licenses/GPL-3.0.txt licenses/LGPL-2.1.txt; do \
        test -s "$pkg/$f"; \
        mkdir -p "$(dirname /usr/local/share/doc/ferx/$f)"; \
        cp "$pkg/$f" "/usr/local/share/doc/ferx/$f"; \
    done; \
    rm -rf /opt/ferx/src/rust/target \
           /opt/cargo/registry/cache /opt/cargo/registry/src /opt/cargo/git \
           /tmp/Rtmp* /tmp/downloaded_packages

# ---------------------------------------------------------------------------
# 5. Make the toolchain visible to interactive R sessions inside RStudio.
# ---------------------------------------------------------------------------
RUN printf 'PATH=/opt/cargo/bin:${PATH}\n' \
        > /home/rstudio/.Renviron \
    && chown rstudio:rstudio /home/rstudio/.Renviron

# RStudio Server entrypoint, port 8787, default user `rstudio` are all
# inherited from rocker/tidyverse - nothing more to do here.
