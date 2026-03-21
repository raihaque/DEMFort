#!/bin/sh

echo 'compiling dem3d...'

gfortran -fbounds-check -llapack -c ../../core/dem3d.f90
gfortran -fbounds-check -llapack fracture_generation.f90 dem3d.o -o genfrac.x
gfortran -fbounds-check -llapack mono_fracture_generation.f90 dem3d.o -o mono_genfrac.x

echo 'done.'

