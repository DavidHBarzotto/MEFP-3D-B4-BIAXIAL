#! /bin/bash

FC		:= gfortran
FFLAGS	:= -O3

LIBDIR	:= ../lib
LIBFLS  := -lsuperlu -lblasslu -lm

.PHONY	:= clear

main: sparse_set.o cg.o truss.o main.o
	$(FC) $(FFLAGS) $^ -o $@.out -L $(LIBDIR) $(LIBFLS)

sparse_set.o: ../sparse_set.f90
	$(FC) $(FFLAGS) -c $< -o $@

%.o: %.f90
	$(FC) $(FFLAGS) -c $< -o $@

clear:
	rm -rf *.o
	rm -rf *.mod
	rm -rf *.out
	rm -rf *.csv


# if you want to compile it directly, just the line bellow without the # in bash
# gfortran ../sparse_set.f90 cg.f90 truss.f90 main.f90 -o main.out -L ../lib -lsuperlu -lblasslu -lm