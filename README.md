# Optimal adversarial fault tolerance on a square grid with fixed links

[Read the PDF](Manuscript.pdf) · [Zenodo DOI](https://doi.org/10.5281/zenodo.25131620) · [Markdown](Manuscript.md) · [Figures](figures/) · [Verification code](verification/)

For quantum error correction on a square grid of $N$ qubits with at most $s$ fixed long-range links, the optimal sustainable budget for exact storage is $\Theta(\sqrt{N}+s)$ adversarial faults per gate layer. A single fixed matching achieves this scaling for positive-rate storage and supports universal fault-tolerant computation on encoded inputs.

## Reproduce the checks

Use Python 3.10 or later and Node.js. From the repository root, run

```sh
python -m pip install -r requirements.txt
python -B check_manuscript.py
python -B run_checks.py
```

The suite checks package integrity and runs eight finite verification programs. The proofs are in the manuscript. Run `python -B plot_figures.py` to regenerate the four SVGs.
