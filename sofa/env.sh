# Source this before running sofa/run_sofa.py. Set SOFA_ROOT to an unpacked SOFA v24.06 Linux release
# (https://github.com/sofa-framework/sofa/releases/tag/v24.06.00, ships SofaPython3 + SoftRobots) and
# PYTHON310 to a Python 3.10 whose lib/ holds libpython3.10.so (the release's SofaPython3 is built for 3.10).
: "${SOFA_ROOT:?set SOFA_ROOT}"; : "${PYTHON310_HOME:?set PYTHON310_HOME (prefix of a Python 3.10 install)}"
export LD_LIBRARY_PATH="$PYTHON310_HOME/lib:$SOFA_ROOT/lib:${LD_LIBRARY_PATH:-}"
export PYTHONPATH="$SOFA_ROOT/plugins/SofaPython3/lib/python3/site-packages:$SOFA_ROOT/plugins/STLIB/lib/python3/site-packages:$SOFA_ROOT/plugins/SoftRobots/lib/python3/site-packages:${PYTHONPATH:-}"
