#!/bin/bash
# Compile the LVM-DAP in Rust, after install_python.sh:   bash install_rust.sh [DIRECTORY]
# Needs Linux x86-64, git, Rust (https://rustup.rs), a C compiler, make, pkg-config and the headers of zlib.
# The Python environment is used only for two libraries of linear algebra (OpenBLAS), included in NumPy and SciPy.
set -euo pipefail
dir=${1:-$HOME/lvmdap_tutorial}
cd "$dir"
[ "$(uname -sm)" = "Linux x86_64" ] || { echo "Only for Linux x86-64"; exit 1; }
command -v cargo > /dev/null || { echo "Rust is needed: https://rustup.rs"; exit 1; }
[ -d lvmdap_rust ] || git clone --depth 1 https://github.com/sfsanchez72/lvmdap_rust.git
site=$(dapenv/bin/python -c 'import numpy, pathlib; print(pathlib.Path(numpy.__file__).parents[1])')
root=$PWD
cd lvmdap_rust
mkdir -p target/blaslink
ln -sf "$site"/numpy.libs/libscipy_openblas64_-*.so target/blaslink/libscipy_openblas64_.so
ln -sf "$site"/scipy.libs/libscipy_openblas-*.so target/blaslink/libscipy_openblas.so
LIBRARY_PATH=$PWD/target/blaslink cargo build --release --locked --features "openblas64 qhull tap wcs plots rizzma"
cat > "$root/rust_env.sh" <<EOF
# Use the Rust version in this terminal:  source rust_env.sh
export PATH=$PWD/target/release:\$PATH
export LD_LIBRARY_PATH=$site/numpy.libs:$site/scipy.libs:$PWD/vendor/qhull-8.0.2/lib\${LD_LIBRARY_PATH:+:\$LD_LIBRARY_PATH}
export LVMDAP_SOURCE_ROOT=$root/lvmdap           # configuration files, lists of lines and masks
export OPENBLAS_NUM_THREADS=1
EOF
source "$root/rust_env.sh"
lvm-dap-conf --version
echo "Done. Activate it with:  source $root/rust_env.sh"
