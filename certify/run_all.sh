#!/usr/bin/env bash
# Recomputes every certificate of the article. Total time on two CPU cores: roughly 1.5 to 2 hours,
# almost all of it in the continuation runs; independent lines can be run in parallel.
set -e
cd "$(dirname "$0")"
mkdir -p results figures
python3 run_edges.py                          # 14 double zeros (box tests) and one Rouche disk per excursion
python3 witness.py > results/witness.txt      # coefficient witnesses for the five non-eigenforms
python3 zero_10_14.py                         # off-line zero at a = log(7/5)/2
python3 count_artin_v2.py                     # zero counts at the seven eigenform points
# continuation: excursion, offset of the chain from the edges, parameter step
python3 run_excursion.py A all 0.0004 0.003
python3 run_excursion.py B all 0.001 0.003
python3 run_excursion.py C all 0.001 0.003
python3 run_excursion.py D all 0.002 0.001
python3 run_excursion.py E all 0.002 0.001
python3 run_excursion.py F all 0.002 0.001
python3 run_excursion.py G all 0.001 0.001
python3 figs_v3.py 1 2
