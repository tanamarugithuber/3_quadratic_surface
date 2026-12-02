#!/bin/bash
# Immersion method (immersion.exe). Separate from main.exe: needs only gfortran.
# 使い方: bash build_immersion.sh && ./immersion.exe data/3QS_ZZZ_NNN.dat
set -e

FC="gfortran -O2"

rm -f pes_reader_mod.mod pes_reader_mod.o immersion.o immersion.exe

$FC -c pes_reader_mod.f90
$FC -c immersion.f90
$FC pes_reader_mod.o immersion.o -o immersion.exe

echo "built immersion.exe"
