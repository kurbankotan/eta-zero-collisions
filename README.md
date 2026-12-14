# eta-zero-collisions

Companion repository for a manuscript by Kurban Kotan (under review) on zeros of a one-parameter family of Fourier transforms built from the Dedekind eta function. This page only explains how to rerun the computations. The mathematics, the statements that are proved and their limits are in the manuscript.

## Run it

**Certificates of the current manuscript** (folder `certify`):
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/kurbankotan/eta-zero-collisions/blob/main/certify/certify_reproduce.ipynb)
Choose *Runtime → Run all*. Parts 1, 2 and 4 take about 15 minutes on a CPU session; part 3 recomputes the excursions listed in `EXCURSIONS` (F alone takes about 5 minutes, all seven 1.5 to 2 hours). At the end the browser downloads `eta_certify_results.zip`. In a terminal, `bash certify/run_all.sh` runs everything.

**First certificates and the zero map** (earlier notebook):
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/kurbankotan/eta-zero-collisions/blob/main/eta_edge_zeros_reproduce.ipynb)
A CPU session is enough; the run takes one to two minutes and downloads `eta_edge_zeros_results.zip`.

**Older mpmath script and its checker:**

```sh
python check_certificate.py data/sonuclar.json
python replay_certificates.py --output replay.json
python check_certificate.py replay.json --compare data/sonuclar.json
```

## What is where

| Path | What it is |
| --- | --- |
| `certify/` | Scripts, stored outputs and notebook for the certificates of the current manuscript (see `certify/README.md`) |
| `eta_edge_zeros_reproduce.ipynb` | Earlier notebook (python-flint, Arb): first certificates, finite checks, float64 zero map |
| `results/colab/`, `results/dev/` | Output of the earlier notebook from two machines |
| `results/archived_replay/` | Output of `replay_certificates.py` |
| `figures/` | PNG figures |
| `replay_certificates.py` | Older mpmath script |
| `check_certificate.py` | Checker for the JSON files of that script (standard library only) |
| `data/sonuclar.json` | JSON file from the original run of the mpmath script |
| `Kubik_L_arastirmasi.ipynb` | Original notebook (Turkish) |
| `requirements.txt`, `CITATION.cff`, `LICENSE` | Dependencies, citation metadata, MIT License |

Package versions of every stored run are listed in its `versions.json` or log.

## Notes

- Large language models were used in this project. The manuscript describes how.
- Title, journal and DOI will be added here once the article is published.
