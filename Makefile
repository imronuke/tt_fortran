FC      = gfortran
# FCFLAGS = -fbacktrace -g -pedantic -fbounds-check \
#           -ffpe-trap=invalid,overflow,underflow -Wall -std=f2008
FCFLAGS = -O2 -std=f2008
LDLIBS  = -llapack -lblas

tt_test: tt_fortran.o main.o
	$(FC) $(FCFLAGS) -o $@ $^ $(LDLIBS)

tt_fortran.o: tt_fortran.f90
	$(FC) $(FCFLAGS) -c -o $@ $<

main.o: main.f90 tt_fortran.o
	$(FC) $(FCFLAGS) -c -o $@ $<

.PHONY: clean
clean:
	rm -f *.o *.mod tt_test core