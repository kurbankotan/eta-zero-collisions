# certify

Scripts and outputs for the certificates in the article "Certified Zero Excursions in a Dedekind Eta Scale Family".
All rigorous computations use Arb ball arithmetic through python-flint 0.9.0; floating-point code is used only
to find starting points.

| Script | Output in `results/` | Purpose |
|---|---|---|
| `run_edges.py` | `edges_results.json`, `edges_log.txt` | box tests for the 14 double zeros, Rouche disks |
| `run_excursion.py X part off step` | `result_X_part.json`, `log_X_part.txt` | chain boxes, links and edge analysis of excursion X |
| `count_artin_v2.py` | `count_v2_all.json` | zero counts at the seven eigenform points |
| `witness.py` | `witness.txt` | coefficients c(pn) and c(p)c(n) for the twelve eta products |
| `zero_10_14.py` | `zero_10_14.json` | Rouche disk at a = log(7/5)/2 |
| `find_offstrip.py` | (printed) | float64 search for zeros with Im z < -1/2 (exploratory) |
| `figs_v3.py 1 2` | `figures/` | figures of the article |

Shared modules: `etacore.py` (Arb integrals, float64 helpers), `contlib.py` (Taylor models, argument principle),
`shifted.py` (bounds for complex parameters). `run_all.sh` lists the exact commands and parameters.

Stored results: each `result_X_all.json` holds the chain boxes, the links and both edge analyses of excursion X,
and `log_X_all.txt` is the corresponding run log. `figures/` holds the two figures made from these files.
