#!/bin/sh
# Give each psql session its own working directory for client-side COPY.
set -eu

dir=$(mktemp -d)
trap 'rm -f "$dir/ddsketch.txt" "$dir/ddsketch.bin"; rmdir "$dir"' EXIT
trap 'exit 1' HUP INT TERM

(cd "$dir" && exec "$@")
