# Multi-stage build: compile the dependency-free C++17 solver + service with
# the official GCC image, then ship a statically linked binary on slim Debian.
FROM gcc:12-bookworm AS builder

WORKDIR /src

# Copy the whole source tree (see .dockerignore).
COPY . .

# Build the static service binary and all test binaries, then run both
# test suites so a broken image fails the build.  `make test` runs the
# 37-check batch suite and the 87-check thermal-correction suite.
RUN make clean && make static-app test \
    && ./build/test_solver \
    && ./build/test_correction

FROM debian:bookworm-slim AS runtime

# The service binary is statically linked (glibc + libstdc++), so no runtime
# package install is required.
COPY --from=builder /src/build/thermal-batch-static /usr/local/bin/thermal-batch
COPY test/example_request.json /usr/share/thermal-batch/example_request.json
COPY test/correction_canonical.json /usr/share/thermal-batch/correction_canonical.json
COPY test/correction_example.json /usr/share/thermal-batch/correction_example.json
COPY test/correction_conflict.json /usr/share/thermal-batch/correction_conflict.json

ENV TB_PORT=8080 \
    TB_HOST=0.0.0.0

EXPOSE 8080

# Health probe uses the binary's built-in `check` subcommand (no curl/wget
# needed in the slim image).
HEALTHCHECK --interval=5s --timeout=3s --start-period=2s --retries=10 \
    CMD ["/usr/local/bin/thermal-batch", "check", "http://127.0.0.1:8080/healthz"]

ENTRYPOINT ["/usr/local/bin/thermal-batch"]
CMD ["serve", "--host", "0.0.0.0", "--port", "8080"]
