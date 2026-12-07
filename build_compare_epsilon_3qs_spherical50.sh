#!/usr/bin/env bash
# Build the spherical 50-nucleus epsilon/3QS comparison program.
#
# Prerequisites:
#   gfortran, FFTW3 development files, BLAS/LAPACK (OpenBLAS recommended)
#
# Optional overrides:
#   FC=gfortran
#   FFLAGS="-O2 -fopenmp"
#   FFTW_INC=/path/to/include
#   FFTW_LIB=/path/to/lib
#   LAPACK_LIBS="-lopenblas"
#
# Uses the original shell_bcs_mod interfaces; no basis_shells patch required.

set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

FC="${FC:-gfortran}"
FFLAGS="${FFLAGS:--O2 -fopenmp}"

# Locate fftw3.f03.
if [[ -z "${FFTW_INC:-}" ]]; then
    FFTW_INC="$(pkg-config --variable=includedir fftw3 2>/dev/null || true)"
    [[ -n "$FFTW_INC" ]] || FFTW_INC="/usr/include"
fi

if [[ ! -f "$FFTW_INC/fftw3.f03" ]]; then
    echo "ERROR: $FFTW_INC/fftw3.f03 was not found." >&2
    echo "Install the FFTW3 development package, for example:" >&2
    echo "  Ubuntu/Debian: sudo apt install libfftw3-dev liblapack-dev libopenblas-dev" >&2
    echo "  Fedora/RHEL : sudo dnf install fftw-devel lapack-devel openblas-devel" >&2
    echo "  macOS       : brew install fftw openblas" >&2
    echo "Or set FFTW_INC to the directory containing fftw3.f03." >&2
    exit 1
fi

# Select BLAS/LAPACK.
if [[ -z "${LAPACK_LIBS:-}" ]]; then
    if pkg-config --exists openblas 2>/dev/null; then
        LAPACK_LIBS="$(pkg-config --libs openblas)"
    elif ldconfig -p 2>/dev/null | grep -q 'libopenblas'; then
        LAPACK_LIBS="-lopenblas"
    else
        LAPACK_LIBS="-llapack -lblas"
    fi
fi

LIBS=(-lfftw3)
if [[ -n "${FFTW_LIB:-}" ]]; then
    LIBS=(-L"$FFTW_LIB" "${LIBS[@]}")
fi
# Word splitting is intentional for user-supplied LAPACK_LIBS.
read -r -a LAPACK_ARRAY <<< "$LAPACK_LIBS"
LIBS+=("${LAPACK_ARRAY[@]}")

echo "Compiler    : $FC"
echo "Flags       : $FFLAGS"
echo "FFTW include: $FFTW_INC"
echo "BLAS/LAPACK : $LAPACK_LIBS"

# Clean only generated build products.
rm -f ./*.mod ./*.o compare_epsilon_3qs_spherical50.exe

compile() {
    echo "[compile] $1"
    # FFLAGS is intentionally split into compiler options.
    # shellcheck disable=SC2086
    "$FC" $FFLAGS "$@"
}

# Compile modules in dependency order (same order as the repository build.sh).
compile -c constant_mod.f90
compile -c nucleus_mod.f90
compile -c shape_mod.f90
compile -c grid_mod.f90
compile -I"$FFTW_INC" -c calculate_potential_hockney.f90
compile -c frldm_mod.f90
compile -c micro_constant_mod.f90
compile -c ho_basis_mod.f90
compile -c potential_gh_mod.f90
compile -c shell_bcs_mod.f90
compile -c compare_epsilon_3qs_spherical50.f90

echo "[link] compare_epsilon_3qs_spherical50.exe"
# shellcheck disable=SC2086
"$FC" $FFLAGS \
    constant_mod.o \
    nucleus_mod.o \
    shape_mod.o \
    grid_mod.o \
    calculate_potential_hockney.o \
    frldm_mod.o \
    micro_constant_mod.o \
    ho_basis_mod.o \
    potential_gh_mod.o \
    shell_bcs_mod.o \
    compare_epsilon_3qs_spherical50.o \
    "${LIBS[@]}" \
    -o compare_epsilon_3qs_spherical50.exe

echo
echo "Build successful: $ROOT/compare_epsilon_3qs_spherical50.exe"
echo "Run with: ./compare_epsilon_3qs_spherical50.exe 44 LN 20261204"
echo "Requires frdm2012_table.dat in the current directory."
