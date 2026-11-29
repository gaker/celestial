#!/bin/bash
# Build celestial-catalog binaries for Linux using Docker

set -e

echo "Building celestial-catalog for Linux (x86_64)..."

docker run --rm \
  -v "$(pwd):/workspace" \
  -w /workspace \
  rust:latest \
  bash -c "
    cargo build -p celestial-catalog --features cli --bin forge --release --target x86_64-unknown-linux-gnu
    cargo build -p celestial-catalog --features cli --bin query-catalog --release --target x86_64-unknown-linux-gnu
  "

echo " Build complete!"
echo "Binaries located at:"
echo "  target/x86_64-unknown-linux-gnu/release/forge"
echo "  target/x86_64-unknown-linux-gnu/release/query-catalog"
