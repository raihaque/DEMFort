#!/bin/sh

echo 'compiling dem3d...'

gfortran -fbounds-check -llapack -c ../../core/dem3d.f90
gfortran -fbounds-check -llapack sample_generation.f90 dem3d.o -o gensam.x

echo 'done.'

