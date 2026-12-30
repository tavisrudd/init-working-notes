#!/usr/bin/env bash
# The pinned development shells depend only on the flake and its lock.
# Keep the build in the caller's directory and the checkout out of Nix's path input.
set -euo pipefail
shell=${1:?usage: with-toolchain.sh SHELL COMMAND [ARGS...]}
shift
: "${1:?missing command}"
root=$(cd -- "$(dirname -- "$0")" && pwd -P)
source_dir=$(mktemp -d "${TMPDIR:-/tmp}/working-notes.XXXXXXXX")
trap 'rm -rf -- "$source_dir"' EXIT
cp -- "$root/flake.nix" "$root/flake.lock" "$source_dir/"
nix develop "path:$source_dir#$shell" --command "$@"
