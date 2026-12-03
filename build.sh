#!/bin/bash
# FRLDM + Shell + pairing (surface integrals; LAPACK/BLAS only).
set -e

# BLAS/LAPACK: an optimised library (OpenBLAS) is used if it is installed, otherwise the
# reference LAPACK + BLAS. Override with LAPACK_LIBS, e.g. LAPACK_LIBS="-lmkl_rt" ./build.sh
#   OpenBLAS の入れ方  Ubuntu/Debian: sudo apt install libopenblas-dev
#                     Fedora/RHEL  : sudo dnf install openblas-devel
#                     macOS        : brew install openblas
# 実行時は OPENBLAS_NUM_THREADS=1 を推奨 (OpenMP の並列と OpenBLAS のスレッドが重なって遅くなるのを防ぐ)
if [ -z "$LAPACK_LIBS" ]; then
    if pkg-config --exists openblas 2>/dev/null; then
        LAPACK_LIBS="$(pkg-config --libs openblas)"
    elif ls /usr/lib*/libopenblas.* /usr/lib/*/libopenblas.* /usr/local/lib/libopenblas.* >/dev/null 2>&1; then
        LAPACK_LIBS="-lopenblas"
    else
        LAPACK_LIBS="-llapack -lblas"
    fi
fi
echo "BLAS/LAPACK: $LAPACK_LIBS"
LIBS="$LAPACK_LIBS"

rm -f *.mod
rm -f *.exe
rm -f *.o

export OMP_NUM_THREADS=4
FC="gfortran -O2 -fopenmp"

$FC -c constant_mod.f90
$FC -c nucleus_mod.f90
$FC -c shape_mod.f90
$FC -c grid_mod.f90
$FC -c frldm_mod.f90
$FC -c micro_constant_mod.f90
$FC -c ho_basis_mod.f90
$FC -c potential_gh_mod.f90
$FC -c shell_bcs_mod.f90
$FC -c zero_point_mod.f90
$FC -c three_QS_calculation_mod.f90
$FC -c main.f90

$FC \
    constant_mod.o \
    nucleus_mod.o \
    shape_mod.o \
    grid_mod.o \
    frldm_mod.o \
    micro_constant_mod.o \
    ho_basis_mod.o \
    potential_gh_mod.o \
    shell_bcs_mod.o \
    zero_point_mod.o \
    three_QS_calculation_mod.o \
    main.o \
    $LIBS \
    -o main.exe
