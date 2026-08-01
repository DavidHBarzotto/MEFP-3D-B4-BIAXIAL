#! /bin/bash

FC		:= gfortran
FFLAGS	:= -O3

LIBDIR	:= ../lib
LIBFLS  := -lsuperlu -lblasslu -lm

.PHONY	:= clear

test_solve: sparse_set.o test_solve.o
	$(FC) $(FFLAGS) $^ -o $@.out -L $(LIBDIR) $(LIBFLS)

test_assemble_print: sparse_set.o test_assemble_print.o
	$(FC) $(FFLAGS) $^ -o $@.out -L $(LIBDIR) $(LIBFLS)

test_solve.o: test_solve.f90
	$(FC) $(FFLAGS) -c $< -o $@

test_assemble_print.o: test_assemble_print.f90
	$(FC) $(FFLAGS) -c $< -o $@

sparse_set.o: ../sparse_set.f90
	$(FC) $(FFLAGS) -c $< -o $@

clear:
	rm -rf *.o
	rm -rf *.mod
	rm -rf *.out

# if you want to compile it directly, just copy one of the lines bellow withou the # in bash
# gfortran ../sparse_set.f90 test_solve.f90 -o test_solve.out -L ../lib -lsuperlu -lblasslu -lm
# gfortran ../sparse_set.f90 test_assemble_print.f90 -o test_assemble_print.out -L ../lib -lsuperlu -lblasslu -lm