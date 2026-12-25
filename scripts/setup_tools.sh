#!/usr/bin/env bash
# Provision the virdec bioinformatics toolchain on macOS arm64. Idempotent.
#
#   scripts/setup_tools.sh                      # install whatever is missing
#   VIRDEC_RUN_CHECKS=1 scripts/setup_tools.sh  # also run Infernal's `make check` on build
#   VIRDEC_TOOLS_DIR=/some/dir scripts/setup_tools.sh   # build somewhere else
#
# Source builds (pinned by version and SHA-256) go to $VIRDEC_TOOLS_DIR (default .tools/):
#   ViennaRNA 2.8.0, Infernal 1.1.5 (+ Easel miniapps), R-scape 2.6.22
# Homebrew bottles (not version-pinned by brew): mafft, blast
# Python (pinned in uv.lock): viennarna
set -euo pipefail

VIENNA_VERSION=2.8.0
VIENNA_SHA=6343046cd551401fa893de42b64df194fcfc714625159aa7d18053d8d0c405d6
VIENNA_URL="https://github.com/ViennaRNA/ViennaRNA/releases/download/v${VIENNA_VERSION}/ViennaRNA-${VIENNA_VERSION}.tar.gz"
INFERNAL_VERSION=1.1.5
INFERNAL_SHA=ad4ddae02f924ca7c85bc8c4a79c9f875af8df96aeb726702fa985cbe752497f
INFERNAL_URL="http://eddylab.org/infernal/infernal-${INFERNAL_VERSION}.tar.gz"
RSCAPE_VERSION=2.6.22
RSCAPE_SHA=19997467ec2e0cd511929ca6e2c7206d915f1384f6d208b24e0b7f855480c772
RSCAPE_URL="https://github.com/EddyRivasLab/R-scape/releases/download/v${RSCAPE_VERSION}/rscape_v${RSCAPE_VERSION}.tar.gz"

REPO="$(cd "$(dirname "$0")/.." && pwd)"
TOOLS="${VIRDEC_TOOLS_DIR:-$REPO/.tools}"
JOBS="$(sysctl -n hw.ncpu 2>/dev/null || echo 4)"
mkdir -p "$TOOLS/bin" "$TOOLS/downloads" "$TOOLS/src" "$TOOLS/logs"
TOOLS="$(cd "$TOOLS" && pwd)"
case "$TOOLS" in *" "*) echo "tools dir must not contain spaces: $TOOLS" >&2; exit 1 ;; esac

say() { printf '==> %s\n' "$*"; }

# fetch URL SHA256 FILE: download once, always verify.
fetch() {
  local url=$1 sha=$2 file="$TOOLS/downloads/$3"
  if [ ! -f "$file" ]; then
    say "downloading $3"
    curl -fsSL -o "$file.part" "$url"
    mv "$file.part" "$file"
  fi
  echo "$sha  $file" | shasum -a 256 -c - >/dev/null \
    || { echo "checksum mismatch: $file" >&2; exit 1; }
}

# unpack FILE NAME: fresh extraction into its own directory; prints the source root.
unpack() {
  local dest="$TOOLS/src/$2"
  rm -rf "$dest"
  mkdir -p "$dest"
  tar -xzf "$TOOLS/downloads/$1" -C "$dest"
  find "$dest" -mindepth 1 -maxdepth 1 -type d | head -n 1
}

# Some Command Line Tools installs ship an incomplete libc++ header directory
# (`#include <optional>` fails). If so, point the C++ compiler at the SDK copy.
fix_cxx() {
  if ! printf '#include <optional>\nint main(){return 0;}\n' \
    | "${CXX:-c++}" -std=c++17 -x c++ -fsyntax-only - 2>/dev/null; then
    local sdk
    sdk="$(xcrun --show-sdk-path)"
    export CXX="clang++ -nostdinc++ -isystem $sdk/usr/include/c++/v1"
    say "default libc++ headers are broken; using CXX=$CXX"
  fi
}

build_viennarna() {
  fetch "$VIENNA_URL" "$VIENNA_SHA" "ViennaRNA-$VIENNA_VERSION.tar.gz"
  local src
  src="$(unpack "ViennaRNA-$VIENNA_VERSION.tar.gz" viennarna)"
  (
    cd "$src"
    fix_cxx
    ./configure --prefix="$TOOLS/viennarna" \
      --without-perl --without-python --without-swig --without-doc --without-cla \
      --without-check --without-kinfold --without-forester --without-rnalocmin \
      --without-rnaxplorer --without-gsl --without-mpfr \
      --disable-openmp --disable-lto --disable-unittests
    make -j"$JOBS"
    make install pkgpyexecdir="$TOOLS/viennarna/share/python"
  )
}

build_infernal() {
  fetch "$INFERNAL_URL" "$INFERNAL_SHA" "infernal-$INFERNAL_VERSION.tar.gz"
  local src
  src="$(unpack "infernal-$INFERNAL_VERSION.tar.gz" infernal)"
  (
    cd "$src"
    ./configure --prefix="$TOOLS/infernal" # selects the NEON implementation on arm64
    make -j"$JOBS"
    make install
    (cd easel && make install)
    if [ "${VIRDEC_RUN_CHECKS:-0}" = 1 ]; then make check; fi
  )
}

build_rscape() {
  fetch "$RSCAPE_URL" "$RSCAPE_SHA" "rscape_v$RSCAPE_VERSION.tar.gz"
  local src
  src="$(unpack "rscape_v$RSCAPE_VERSION.tar.gz" rscape)"
  (
    cd "$src"
    fix_cxx
    # The bundled R2R's timestamps make `make` try to re-run autotools; stub them out.
    local noauto=(ACLOCAL=true AUTOCONF=true AUTOMAKE=true AUTOHEADER=true)
    ./configure --prefix="$TOOLS/rscape"
    make -j"$JOBS" "${noauto[@]}"
    make install "${noauto[@]}"
    mkdir -p "$TOOLS/rscape/share/tutorial"
    cp tutorial/* "$TOOLS/rscape/share/tutorial/"
  )
}

# ensure NAME VERSION: build unless this exact version already installed successfully.
ensure() {
  local name=$1 version=$2 stamp="$TOOLS/$1/.installed-$2"
  if [ -f "$stamp" ]; then
    say "$name $version already installed"
    return
  fi
  say "building $name $version (log: $TOOLS/logs/$name.log)"
  rm -rf "${TOOLS:?}/$name"
  # A bare call (not `if`/`||`) keeps `set -e` active inside the build.
  "build_$name" >"$TOOLS/logs/$name.log" 2>&1
  touch "$stamp"
}

trap 'rc=$?; [ $rc -eq 0 ] || echo "setup failed (exit $rc); see $TOOLS/logs/" >&2' EXIT

ensure viennarna "$VIENNA_VERSION"
ensure infernal "$INFERNAL_VERSION"
ensure rscape "$RSCAPE_VERSION"

for f in "$TOOLS"/viennarna/bin/RNA* "$TOOLS"/infernal/bin/cm* "$TOOLS"/infernal/bin/esl-* \
  "$TOOLS"/rscape/bin/R-scape; do
  ln -sfn "$f" "$TOOLS/bin/$(basename "$f")"
done

for pair in mafft:mafft blastn:blast; do
  cmd=${pair%%:*} formula=${pair##*:}
  if command -v "$cmd" >/dev/null || [ -x "/opt/homebrew/bin/$cmd" ]; then
    say "$cmd already installed"
  else
    say "brew install $formula"
    HOMEBREW_NO_AUTO_UPDATE=1 HOMEBREW_NO_INSTALL_CLEANUP=1 brew install "$formula"
  fi
done

say "syncing Python environment"
(cd "$REPO" && uv sync --extra dev)

say "done. Verify with: uv run python scripts/verify_tools.py"
