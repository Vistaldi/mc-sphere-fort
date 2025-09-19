# Makefile for mc-sphere-fort project

FC = gfortran
FFLAGS = -Wall -O2
OBJ = progress_utils.o mc_sphere_fort.o
EXEC = mc-sphere-fort

all: $(EXEC)

$(EXEC): $(OBJ)
	$(FC) $(FFLAGS) -o $@ $(OBJ)

progress_utils.o: progress_utils.f90
	$(FC) $(FFLAGS) -c progress_utils.f90

mc_sphere_fort.o: mc_sphere_fort.f90
	$(FC) $(FFLAGS) -c mc_sphere_fort.f90

clean:
	rm -f *.o *.mod $(EXEC)
