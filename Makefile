# One command per figure. Each target rebuilds its data file(s) and the figure.
# Open-model targets need only numpy/scipy/pandas/matplotlib. SOFA targets need SOFA v24.06 (see README) and `source sofa/env.sh`.
PY ?= python

.PHONY: all open sofa fig1 fig2 fig3 fig4 fig5 convergence original magneto test

all: open
open: fig1 fig2 fig3 fig4
sofa: fig5 convergence original magneto

fig1 fig2 fig3:            ## folding paths, force ratio, bulk sensitivity (open model, ~2 min)
	$(PY) experiments/run_experiments.py
fig4:                      ## radial 10% squeeze, end restraint and fill quality (open model)
	$(PY) experiments/radial_rerun.py
fig5:                      ## SOFA rebuild, ten cases (~10 min)
	$(PY) sofa/run_sofa.py && $(PY) sofa/plot_sofa.py
convergence:               ## SOFA mesh convergence table
	$(PY) sofa/convergence.py
original:                  ## SOFA reconstruction at the original 4 x 2 mm size
	$(PY) sofa/original_size.py
magneto:                   ## SOFA magnetic pre-contraction
	$(PY) sofa/magneto.py
test:                      ## checks every README number against its result file
	$(PY) -m pytest -q
