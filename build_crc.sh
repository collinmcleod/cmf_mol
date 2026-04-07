#!/usr/bin/env bash


module purge
module load gcc/9.2.0 
module load pgplot/5.2.2
module load mkl/2019.4

make clean
make >& make.log 


