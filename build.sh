#!/bin/bash
# FRLDM + Shell + pairing (main.exe). Needs FFTW3 and LAPACK/BLAS (OpenBLAS recommended).
# FFTW3 の include 先が標準以外なら FFTW_INC (と FFTW_LIB) で指定:
#   FFTW_INC=/opt/fftw/include FFTW_LIB=/opt/fftw/lib ./build.sh
set -e

if [ -z "$FFTW_INC" ]; then
    FFTW_INC=$(pkg-config --variable=includedir fftw3 2>/dev/null || true)
    [ -n "$FFTW_INC" ] || FFTW_INC=/usr/include
fi
if [ ! -f "$FFTW_INC/fftw3.f03" ]; then
    echo "error: $FFTW_INC/fftw3.f03 が見つかりません (FFTW3 の開発用パッケージが必要)" >&2
    echo "  Ubuntu/Debian: sudo apt install libfftw3-dev liblapack-dev" >&2
    echo "  Fedora/RHEL  : sudo dnf install fftw-devel lapack-devel" >&2
    echo "  macOS        : brew install fftw lapack" >&2
    echo "  MSYS2        : pacman -S mingw-w64-x86_64-fftw mingw-w64-x86_64-lapack" >&2
    echo "  別の場所にある場合: FFTW_INC=<fftw3.f03 のあるディレクトリ> ./build.sh" >&2
    exit 1
fi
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
LIBS="-lfftw3 $LAPACK_LIBS"
[ -n "$FFTW_LIB" ] && LIBS="-L$FFTW_LIB $LIBS"

rm -f *.mod
rm -f *.exe
rm -f *.o

export OMP_NUM_THREADS=4
FC="gfortran -O2 -fopenmp"

$FC -c constant_mod.f90
$FC -c nucleus_mod.f90
$FC -c shape_mod.f90
$FC -c grid_mod.f90
$FC -I"$FFTW_INC" -c calculate_potential_hockney.f90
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
    calculate_potential_hockney.o \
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
