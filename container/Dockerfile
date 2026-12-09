# plink_fast, built from source. docker build -f container/Dockerfile -t plink_fast .
FROM rust:1-bookworm AS build
WORKDIR /src
COPY Cargo.toml Cargo.lock ./
COPY crates ./crates
# selftest has cases of the bundled answer key compiled in
COPY tests/key ./tests/key
COPY tests/key2 ./tests/key2
RUN cargo build --release --locked

FROM debian:bookworm-slim
COPY --from=build /src/target/release/plink_fast /usr/local/bin/plink_fast
ENTRYPOINT ["plink_fast"]
