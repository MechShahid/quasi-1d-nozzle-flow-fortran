FC = gfortran
FFLAGS = -std=legacy -O3

all: nozzle_maccormack nozzle_upwind nozzle_quick

nozzle_maccormack: src/nozzle_maccormack.f90
	$(FC) $(FFLAGS) $< -o $@

nozzle_upwind: src/nozzle_upwind.f90
	$(FC) $(FFLAGS) $< -o $@

nozzle_quick: src/nozzle_quick.f90
	$(FC) $(FFLAGS) $< -o $@

run: all
	mkdir -p results
	./nozzle_maccormack
	./nozzle_upwind
	./nozzle_quick
	./nozzle_upwind shock

plots:
	python scripts/plot_results.py

clean:
	rm -f nozzle_maccormack nozzle_upwind nozzle_quick *.exe *.mod

.PHONY: all run plots clean
