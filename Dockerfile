# Multi-stage build for GATK-RS (release CLI binary).
FROM rust:1.100-bookworm AS builder

WORKDIR /app

# bindgen (hts-sys) needs libclang at compile time. It is not copied into the
# final image.
RUN apt-get update \
    && apt-get install -y --no-install-recommends libclang-dev \
    && rm -rf /var/lib/apt/lists/*

# Full context (see .dockerignore). Avoid the old Cargo.toml-only cache trick —
# [[bench]]/[[example]] entries require their source files to exist for cargo parse.
COPY . .

# hts-sys links curl, OpenSSL, zlib and lzma statically. bzip2-sys links the
# system library when pkg-config can see it, which this base image allows.
# Pointing pkg-config at nothing makes that crate compile its own static libbz2.
ENV CARGO_TERM_COLOR=always \
    CARGO_REGISTRIES_CRATES_IO_PROTOCOL=sparse \
    PKG_CONFIG=/bin/false

RUN cargo build --release -p gatk-cli --bin gatk-rs \
    && strip target/release/gatk-rs

# Upgraded bookworm, used only as the source of the dynamic loader closure
# and the CA bundle. The final image does not contain this root filesystem.
FROM debian:bookworm-slim AS runtime-root

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update \
    && apt-get upgrade -y \
    && apt-get install -y --no-install-recommends ca-certificates \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /app/target/release/gatk-rs /usr/local/bin/gatk-rs

# getaddrinfo loads the NSS modules with dlopen, so ldd does not list them.
# The glob follows whatever triplet this platform built (amd64 or arm64).
# ldd's interpreter path is often a symlink; copy_lib writes the file bytes
# there so the kernel can start the binary inside the scratch image.
RUN set -eu; \
    copy_lib() { \
      f="$1"; \
      mkdir -p "/out$(dirname "$f")"; \
      if [ -L "$f" ]; then \
        # The kernel opens the interpreter at the path stored in the ELF
        # header. Copy the file bytes there. A symlink into /usr/lib is
        # dangling once /lib is a real directory in the scratch image.
        cp -a "$(readlink -f "$f")" "/out$f"; \
      else \
        cp -a "$f" "/out$f"; \
      fi; \
    }; \
    mkdir -p /out/usr/local/bin /out/etc/ssl/certs /out/etc; \
    cp /usr/local/bin/gatk-rs /out/usr/local/bin/gatk-rs; \
    cp /etc/ssl/certs/ca-certificates.crt /out/etc/ssl/certs/ca-certificates.crt; \
    cp /etc/nsswitch.conf /out/etc/nsswitch.conf; \
    ldd /usr/local/bin/gatk-rs | awk '/^\t\// { print $1 } /=> \// { print $3 }' | sort -u \
      | while read -r f; do copy_lib "$f"; done; \
    for name in libnss_dns.so.2 libnss_files.so.2 libresolv.so.2; do \
      found=$(ls /lib/*/"$name"); \
      copy_lib "$found"; \
    done; \
    find /out -type f -o -type l | sort

FROM scratch

COPY --from=runtime-root /out/ /

ENV SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt \
    SSL_CERT_DIR=/etc/ssl/certs

USER 1000:1000

LABEL org.opencontainers.image.title="GATK-RS"
LABEL org.opencontainers.image.description="A native Rust implementation of the Genome Analysis Toolkit (GATK)"
LABEL org.opencontainers.image.source="https://github.com/SynapticFour/gatk-rs"
LABEL org.opencontainers.image.licenses="Apache-2.0"
LABEL org.opencontainers.image.version="0.1.0"

ENTRYPOINT ["/usr/local/bin/gatk-rs"]
CMD ["--help"]
