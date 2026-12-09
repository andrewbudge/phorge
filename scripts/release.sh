#!/usr/bin/env bash
# Build a versioned, installable phorge tarball.
#
# Native build:
#   bash scripts/release.sh
#
# Cross build (requires a matching toolchain and zlib/minizip/zstd for the target):
#   TARGET_OS=windows TARGET_ARCH=x86_64 \
#   TARGET_CC=x86_64-w64-mingw32-gcc \
#   TARGET_CFLAGS="-std=c11 -O2 -D_POSIX_C_SOURCE=200809L" \
#   TARGET_LDLIBS="-lz -lminizip -lzstd" bash scripts/release.sh
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DIST="$ROOT/dist"
VERSION="$(sed -n 's/^#define PHORGE_VERSION "\([^"]*\)"$/\1/p' "$ROOT/src/version.h" | head -1)"
VERSION="${VERSION:-dev}"

OS="${TARGET_OS:-$(uname -s | tr '[:upper:]' '[:lower:]')}"
ARCH="${TARGET_ARCH:-$(uname -m)}"
NAME="phorge-${VERSION}-${OS}-${ARCH}"
BUILD="${TARGET_BUILD_DIR:-$ROOT/build/release-${OS}-${ARCH}}"
CC_BIN="${TARGET_CC:-${CC:-cc}}"
CFLAGS="${TARGET_CFLAGS:--std=c11 -O2 -Wall -Wextra -D_POSIX_C_SOURCE=200809L}"
LDLIBS="${TARGET_LDLIBS:--lm -lminizip -lz -lzstd}"
STATIC_MINIZIP="${STATIC_MINIZIP:-1}"
STATIC_ZSTD="${STATIC_ZSTD:-1}"
MINIZIP_PREFIX=""

# macOS ships libz but not libminizip/zstd headers; Homebrew provides them.
if [ "$(uname -s)" = "Darwin" ] && [ -z "${TARGET_CFLAGS:-}" ] && [ -z "${TARGET_LDLIBS:-}" ]; then
    for prefix in /opt/homebrew /usr/local; do
        if [ -f "$prefix/include/minizip/unzip.h" ] || [ -f "$prefix/include/zstd.h" ]; then
            CFLAGS="$CFLAGS -I$prefix/include"
            LDLIBS="$LDLIBS -L$prefix/lib"
            MINIZIP_PREFIX="$prefix"
            break
        fi
    done
fi

# Release binaries should be self-contained. Do not depend on a system
# libminizip: it is missing or packaged separately on many Linux systems.
# Link the static archive when the toolchain provides one. Set
# STATIC_MINIZIP=0 to force dynamic linking.
MINIZIP_A=""
if [ "$STATIC_MINIZIP" != "0" ] && [ -z "${TARGET_LDLIBS:-}" ]; then
    candidate="$("$CC_BIN" -print-file-name=libminizip.a 2>/dev/null || true)"
    if [ -n "$candidate" ] && [ -f "$candidate" ]; then
        MINIZIP_A="$candidate"
    elif [ -n "$MINIZIP_PREFIX" ] && [ -f "$MINIZIP_PREFIX/lib/libminizip.a" ]; then
        MINIZIP_A="$MINIZIP_PREFIX/lib/libminizip.a"
    fi
fi

# Same reasoning for zstd: prefer the static archive when available so the
# tarball does not depend on a system libzstd. Set STATIC_ZSTD=0 to force
# dynamic linking.
ZSTD_A=""
if [ "$STATIC_ZSTD" != "0" ] && [ -z "${TARGET_LDLIBS:-}" ]; then
    candidate="$("$CC_BIN" -print-file-name=libzstd.a 2>/dev/null || true)"
    if [ -n "$candidate" ] && [ -f "$candidate" ]; then
        ZSTD_A="$candidate"
    elif [ -n "$MINIZIP_PREFIX" ] && [ -f "$MINIZIP_PREFIX/lib/libzstd.a" ]; then
        ZSTD_A="$MINIZIP_PREFIX/lib/libzstd.a"
    fi
fi
LIBZSTD="${ZSTD_A:--lzstd}"

DEPS="Runtime dependencies: zlib (libz)"
if [ -z "$MINIZIP_A" ]; then
    DEPS="$DEPS, minizip (libminizip)"
fi
if [ -z "$ZSTD_A" ]; then
    DEPS="$DEPS, zstd (libzstd)"
fi
DEPS="$DEPS."
if [ -n "$MINIZIP_A" ]; then
    LDLIBS="-lm $MINIZIP_A -lz $LIBZSTD"
else
    if [ "$STATIC_MINIZIP" != "0" ] && [ -z "${TARGET_LDLIBS:-}" ]; then
        echo "warning: no static libminizip found; release binary will require libminizip at runtime" >&2
    fi
fi
if [ -z "$ZSTD_A" ] && [ "$STATIC_ZSTD" != "0" ] && [ -z "${TARGET_LDLIBS:-}" ]; then
    echo "warning: no static libzstd found; release binary will require libzstd at runtime" >&2
fi
if [ -n "$MINIZIP_PREFIX" ] && [ -z "${TARGET_LDLIBS:-}" ] && { [ -z "$MINIZIP_A" ] || [ -z "$ZSTD_A" ]; }; then
    LDLIBS="$LDLIBS -Wl,-rpath,$MINIZIP_PREFIX/lib"
fi
if [ "$OS" = "darwin" ]; then
    if [ -n "$MINIZIP_A" ]; then
        DEPS="$DEPS Minizip is statically linked."
    fi
    if [ -n "$ZSTD_A" ]; then
        DEPS="$DEPS Zstd is statically linked."
    fi
    if [ -z "$MINIZIP_A" ] || [ -z "$ZSTD_A" ]; then
        DEPS="$DEPS On macOS: brew install minizip zlib zstd."
    fi
fi

mkdir -p "$BUILD" "$DIST"
echo "Building $NAME with $CC_BIN"
# shellcheck disable=SC2086
"$CC_BIN" $CFLAGS -I"$ROOT/src" "$ROOT"/src/*.c $LDLIBS -o "$BUILD/phorge"

STAGE="$DIST/$NAME"
rm -rf "$STAGE"
mkdir -p "$STAGE/bin" "$STAGE/share/doc/phorge"
install -m 755 "$BUILD/phorge" "$STAGE/bin/phorge"
cp "$ROOT/README.md" "$STAGE/share/doc/phorge/README.md"

LICENSE_SRC=""
for candidate in "$ROOT/LICENSE" "$ROOT/rust-legacy/LICENSE" "$ROOT/../phorge/LICENSE"; do
    if [ -f "$candidate" ]; then LICENSE_SRC="$candidate"; break; fi
done
if [ -n "$LICENSE_SRC" ]; then
    cp "$LICENSE_SRC" "$STAGE/share/doc/phorge/LICENSE"
else
    echo "warning: no LICENSE found; tarball will not contain one" >&2
fi

cat > "$STAGE/share/doc/phorge/INSTALL.md" <<EOF
# Install phorge $VERSION

Extract the archive and copy the binary onto your PATH:

    tar -xzf $NAME.tar.gz
    cp $NAME/bin/phorge /usr/local/bin/

Or install to a user prefix:

    cp $NAME/bin/phorge ~/.local/bin/

${DEPS} The align and extract commands additionally need MAFFT/MUSCLE and
MMseqs2 on PATH.
EOF

TARBALL="$DIST/$NAME.tar.gz"
tar -czf "$TARBALL" -C "$DIST" "$NAME"
(cd "$DIST" && sha256sum "$(basename "$TARBALL")" > "$NAME.tar.gz.sha256")

echo "Wrote $TARBALL"
echo "Wrote $TARBALL.sha256"
