# Multi-stage portable Dockerfile for fast_optitype (image: fast-optitype)
# - Self-contained C++17 build (portable x86-64 + runtime CPUID AVX2/PCLMULQDQ dispatch)
# - 100% OptiType 1.3.1 CLI compatible ENTRYPOINT (plus OptiTypePipeline.py wrapper)
# - Automatically fetches official OptiType 1.3.1 reference data if not pre-populated in data/
# - Supports offline/custom base override via: docker build --build-arg BASE_IMAGE=...

ARG BASE_IMAGE=ubuntu:22.04

FROM ${BASE_IMAGE} AS builder
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
    ca-certificates \
    g++ \
    make \
    python3 \
    python3-h5py \
    zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /build
COPY Makefile config.ini OptiTypePipeline.py ./
COPY src ./src
COPY scripts ./scripts
COPY data ./data

RUN make -j"$(nproc)" all && \
    if [ ! -f data/dna_index.bin ] || [ ! -f data/rna_index.bin ]; then \
        python3 scripts/setup_reference.py --data-dir data --build-index-bin ./build_index; \
    fi

FROM ${BASE_IMAGE} AS runtime
ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
    zlib1g \
    libstdc++6 \
    python3 \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /build/fast_optitype /usr/local/bin/fast_optitype
COPY --from=builder /build/build_index /usr/local/bin/build_index
COPY --from=builder /build/config.ini /usr/local/share/fast_optitype/config.ini
COPY --from=builder /build/OptiTypePipeline.py /usr/local/share/fast_optitype/OptiTypePipeline.py
COPY --from=builder /build/data /usr/local/share/fast_optitype/data
COPY tests /usr/local/share/fast_optitype/tests

RUN ln -sf /usr/local/bin/fast_optitype /usr/local/share/fast_optitype/fast_optitype && \
    chmod a+rx /usr/local/bin/fast_optitype /usr/local/bin/build_index /usr/local/share/fast_optitype/OptiTypePipeline.py && \
    chmod -R a+rX /usr/local/share/fast_optitype

WORKDIR /work
ENTRYPOINT ["fast_optitype"]
CMD ["--help"]
