#!/bin/bash
# Build only native Darwin tools and the big-endian SH target runtime. No sudo.
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
dest="${TOOLS_DIR:-$root/toolchain/macos}"
plugins=--disable-plugins
if [[ "${QEMU_PLUGINS:-0}" == 1 ]]; then
    plugins=--enable-plugins
fi
[[ "$dest" == /* ]] || dest="$PWD/$dest"
if [[ -n "${ARCHIVES:-}" ]]; then
    ARCHIVES="$(cd "$ARCHIVES" && pwd)"
fi
if [[ "$(uname -s)" != Darwin ]]; then
    echo "This bootstrap is for macOS." >&2
    exit 1
fi
if [[ -x "$dest/bin/sh3eb-elf-g++" && -x "$dest/bin/mkg3a" && -x "$dest/bin/qemu-system-sh4eb" ]]; then
    if [[ "$plugins" == --enable-plugins && ! -f "$dest/include/qemu-plugin.h" ]]; then
        echo "For cache profiling, choose an empty TOOLS_DIR to build a plugin-enabled QEMU." >&2
        exit 1
    fi
    echo "Ready: $dest"
    exit 0
fi
if [[ -e "$dest" ]]; then
    echo "Refusing to overwrite $dest. Choose an empty TOOLS_DIR." >&2
    exit 1
fi
for tool in clang clang++ gmake pkg-config xcrun patch curl xz; do
    command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 1; }
done
pkg-config --exists gmp libpng glib-2.0 pixman-1 libfdt || {
    echo "Install the Homebrew build dependencies listed in README.md." >&2
    exit 1
}
python="${PYTHON:-$(command -v python3.12 || command -v python3)}"
"$python" -c 'import sys; assert sys.version_info >= (3, 11), "Python 3.11+ required"'
gmp=$(pkg-config --variable=prefix gmp)
fdt=$(pkg-config --variable=prefix libfdt)
export LC_ALL=C SDKROOT="$(xcrun --show-sdk-path)" PIP_DISABLE_PIP_VERSION_CHECK=1
jobs="${JOBS:-$(getconf _NPROCESSORS_ONLN)}"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/khicas-mac.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
mkdir -p "$tmp"/{src,binutils,gcc,qemu,prefix/bin}
prefix="$tmp/prefix"
export PATH="$prefix/bin:$PATH"
fetch() {
    local url=$1 hash=$2 name=${1##*/}
    if [[ -n "${ARCHIVES:-}" && -f "$ARCHIVES/$name" ]]; then
        ln -s "$ARCHIVES/$name" "$name"
    else
        curl -fsSL --retry 3 --max-time 900 -o "$name" "$url"
    fi
    echo "$hash  $name" | shasum -a 256 -c -
}
cd "$tmp/src"
gnu=https://ftp.gnu.org/gnu
upstream=https://www-fourier.univ-grenoble-alpes.fr/~parisse/casio
fetch "$gnu/binutils/binutils-2.43.1.tar.xz" 13f74202a3c4c51118b797a39ea4200d3f6cfbe224da6d1d95bb938480132dfd
fetch "$gnu/gcc/gcc-7.3.0/gcc-7.3.0.tar.xz" 832ca6ae04636adbb430e865a1451adf6979ab44ca1c8374f61fba65645ce15c
fetch "$gnu/mpfr/mpfr-4.2.1.tar.xz" 277807353a6726978996945af13e52829e3abd7a9a5b7fb2793894e18f1fcbb2
fetch "$gnu/mpc/mpc-1.3.1.tar.gz" ab642492f5cf882b74aa0cb730cd410a81edcdbec895183ce930e706c1c759b8
fetch "$upstream/casiolocal.tgz" 4f58af04b5244b277b1b436d0c02dff5c3d8ac58784987431a25ca72f22a166c
fetch "$upstream/mkg3a.tgz" 8d1e4344b7b280decee5a369e395d84ef5e7f68a6fbb457e8e4732fc130f6402
fetch https://download.qemu.org/qemu-11.1.3.tar.xz 5a8289c7940dc77d3873c81a6c29ba3afe1446fc9d36e77fa1658cdbecb84b22

tar xf binutils-2.43.1.tar.xz
tar xf gcc-7.3.0.tar.xz --exclude='*/gcc/testsuite/*' --exclude='*/libgo/*' --exclude='*/libstdc++-v3/testsuite/*'
tar xf gcc-7.3.0.tar.xz gcc-7.3.0/gcc/testsuite/selftests
tar xf mpfr-4.2.1.tar.xz
tar xf mpc-1.3.1.tar.gz
ln -s ../mpfr-4.2.1 gcc-7.3.0/mpfr
ln -s ../mpc-1.3.1 gcc-7.3.0/mpc
# The bundled zlibs otherwise select classic Mac OS's fdopen stub on recent SDKs.
sed -i '' 's/^#if defined(MACOS) || defined(TARGET_OS_MAC)/#if (defined(MACOS) || defined(TARGET_OS_MAC)) \&\& !defined(__APPLE__)/' \
    binutils-2.43.1/zlib/zutil.h gcc-7.3.0/zlib/zutil.h
# GCC 7 predates Apple Silicon. The generic host hooks work for this cross build.
sed -i '' 's/^    out_host_hook_obj=host-darwin.o$/    out_host_hook_obj=host-default.o/' gcc-7.3.0/gcc/config.host
export CC=clang CXX=clang++
(
    cd "$tmp/binutils"
    CFLAGS="-O2 -std=gnu11 -Wno-error=implicit-function-declaration" \
    ../src/binutils-2.43.1/configure --target=sh3eb-elf --prefix="$prefix" \
        --disable-werror --disable-nls --disable-sim --disable-gdb --disable-gprof \
        --disable-gprofng --without-zstd --enable-deterministic-archives --disable-dependency-tracking
    gmake MAKEINFO=true -j"$jobs" all-binutils all-gas all-ld
    gmake MAKEINFO=true -j"$jobs" install-binutils install-gas install-ld
)
(
    cd "$tmp/gcc"
    export CFLAGS="-O1 -g0 -std=gnu11 -Wno-error=implicit-function-declaration -Wno-error=incompatible-function-pointer-types"
    export CXXFLAGS="-O1 -g0 -std=gnu++11 -Wno-register -Wno-narrowing -Wno-deprecated-declarations -Wno-c++11-narrowing"
    ../src/gcc-7.3.0/configure --prefix="$prefix" --target=sh3eb-elf --with-gmp="$gmp" \
        --disable-werror --disable-nls --disable-libssp --disable-libquadmath --disable-libgomp \
        --disable-libsanitizer --disable-libstdcxx --disable-libatomic --enable-languages=c,c++ \
        --without-headers --disable-multilib --disable-bootstrap --disable-shared --disable-threads \
        --disable-lto --disable-plugin --disable-checking
    gmake -j"$jobs" MAKEINFO=true all-gcc
    gmake -j"$jobs" MAKEINFO=true install-gcc
)

# Keep the same SH headers and static libraries as the original project.
tar xf casiolocal.tgz opt/sh3eb-elf/libfxcg/include opt/sh3eb-elf/libfxcg/lib
cp -R opt/sh3eb-elf/libfxcg/include "$prefix/sh3eb-elf/"
cp opt/sh3eb-elf/libfxcg/lib/*.a "$prefix/sh3eb-elf/lib/"
tar xf mkg3a.tgz
(
    cd mkg3a/src
    sed -e 's/@mkg3a_VERSION_TAG@/0.3.0/' -e 's/@IS_BIG_ENDIAN@/0/' \
        -e 's/#cmakedefine HAVE_UNISTD_H/#define HAVE_UNISTD_H 1/' \
        -e 's/@USE_PNG@/1/' config.h.in >config.h
    clang -O2 -I. mkg3a.c g3a.c util.c images.c -o "$prefix/bin/mkg3a" \
        $(pkg-config --cflags --libs libpng) -lz
)

tar xf qemu-11.1.3.tar.xz
(
    cd qemu-11.1.3
    patch -F 0 -p1 < "$root/tests/sh4/qemu-sh4-rotate.patch"
    patch -F 0 -p1 < "$root/tests/sh4/qemu-r2d-ram.patch"
)
"$python" -m venv "$tmp/python"
export PATH="$tmp/python/bin:$PATH"
python3 -m pip install --no-cache-dir --only-binary=:all: ninja==1.13.2 meson==1.13.0 setuptools==84.2.1 wheel==0.48.0
cd "$tmp/qemu"
../src/qemu-11.1.3/configure --python="$tmp/python/bin/python3" --prefix="$prefix" \
    --target-list=sh4eb-softmmu --disable-download --without-default-features \
    --enable-tcg --enable-pixman --enable-fdt=system --extra-cflags="-I$fdt/include" \
    --extra-ldflags="-L$fdt/lib" --disable-werror --disable-docs --disable-tools \
    --disable-guest-agent "$plugins" --disable-debug-info --disable-pvg
ninja -j"$jobs" qemu-system-sh4eb
cp qemu-system-sh4eb "$prefix/bin/"
if [[ "$plugins" == --enable-plugins ]]; then
    mkdir -p "$prefix/include"
    cp ../src/qemu-11.1.3/include/plugins/qemu-plugin.h "$prefix/include/"
fi
mkdir -p "$(dirname "$dest")"
mv "$prefix" "$dest"
"$dest/bin/sh3eb-elf-g++" --version
"$dest/bin/qemu-system-sh4eb" --version
