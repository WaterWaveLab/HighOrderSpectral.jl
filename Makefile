# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
TOOL ?= $(if $(wildcard ../WaterWaveDocs/build.jl),$(abspath ../WaterWaveDocs),$(error Set TOOL to the absolute path of WaterWaveDocs))
JULIA ?= julia
PYTHON ?= python3
export JULIA_LOAD_PATH := @:$(abspath docs/tutorial-env):@stdlib
export OMP_NUM_THREADS = 1
export OPENBLAS_NUM_THREADS = 1
export MKL_NUM_THREADS = 1
export JULIA_NUM_THREADS = 1
export RAYON_NUM_THREADS = 1
PAGES = index models tutorial-stokes tutorial-zakharov-order tutorial-time-integrators tutorial-random-sea tutorial-variable-bed-hos tutorial-mel-hos tutorial-adjoint-coupling formulation grids aliasing cost initial-data random-seas time-integration resonance reversal stability precision output verification reference
.NOTPARALLEL:
.PHONY: docs check tutorials measure figures
docs check:
	$(JULIA) --startup-file=no -O0 --project="$(TOOL)" "$(TOOL)/build.jl" $@ $(PAGES)
tutorials:
	$(JULIA) --startup-file=no --project=. docs/examples/tut_stokes.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_zakharov_order.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_time_integrators.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_random_sea.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_variable_bed_hos.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_mel_hos.jl
	$(JULIA) --startup-file=no --project=. docs/examples/tut_adjoint_coupling.jl
measure:
	$(JULIA) --startup-file=no --project=. docs/measure.jl
figures:
	$(PYTHON) -B docs/plots/draw.py
	$(JULIA) --startup-file=no --project=. docs/plots/tutorials.jl $(PYTHON) -B docs/plots/tutorials.py
