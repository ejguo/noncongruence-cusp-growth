# Noncongruence cusp-form coefficient growth

This repository plots the Fourier-coefficient magnitudes of cusp forms in the
[Berghaus–Monien–Radchenko database](https://github.com/David-Berghaus/noncong_database).
For each database basis element

\[
f(\tau)=\sum_{n\geq 1} a_n q_N^n, \qquad q_N=e^{2\pi i\tau/N},
\]

the script plots \(|a_n|\) against the comparison curve

\[
d(n)n^{(k-1)/2},
\]

where \(d(n)\) is the number of positive divisors of \(n\) and \(k\) is the
weight.  The vertical axis is logarithmic.

![Example coefficient-growth plot](examples/plots/index-4_genus-0_4T4-3.1_3.1_2.2-a_weight-6_form-01.png)

## Important interpretation note

The dashed curve is a **Ramanujan-style comparison**, not a theorem or a
claimed conjectural bound for every object in these plots.  The familiar
divisor-function bound applies to normalized Hecke eigenforms in the classical
congruence setting.  The database entries plotted here are reduced-row-echelon
basis elements for spaces on noncongruence subgroups and need not be normalized
Hecke eigenforms.  Also, the coefficient index is the exponent of the local
parameter \(q_N\).

Complex algebraic coefficients are evaluated under the numerical embedding
recorded by the database, and their complex absolute values are plotted.

## Included gallery

The included gallery contains 420 PNG examples generated from 70 database
entries:

- 331 genus-zero and 89 genus-one forms;
- 10 forms of weight 2, 151 of weight 4, and 259 of weight 6;
- subgroup indices 2, 4–10, and 12–17 (the sampled index-3 entry has no cusp
  form through weight 6).

The complete gallery is split across the three archives in
`examples/plot-archives/`, and representative plots can be viewed directly in
`examples/plots/`.  The original JSON data are not duplicated.
`examples/manifest.csv` records the source passport, index, genus, weight, form
number, cusp width, coefficient range, and output filename for every plot.

## Installation

Python 3.9 or later is recommended.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

## Usage

Download the database separately.  Its full checkout is large, so for a small
run it is often more convenient to download only the JSON entries of interest
while preserving the `index/genus/file.json` directory structure.

Plot every cusp form found under a database checkout:

```bash
python plot_cusp_growth.py /path/to/noncong_database \
  --output plots \
  --max-n 250 \
  --keep-going
```

Plot one JSON entry:

```bash
python plot_cusp_growth.py /path/to/entry.json --output plots
```

Create a deterministic sample gallery:

```bash
python plot_cusp_growth.py /path/to/noncong_database \
  --output plots \
  --limit 400 \
  --shuffle-seed 20261201
```

Options:

- `--max-n N`: largest coefficient index to plot (default: 250);
- `--dpi N`: PNG resolution (default: 130);
- `--limit N`: stop after producing `N` plots;
- `--shuffle-seed N`: shuffle database files reproducibly before plotting;
- `--keep-going`: report an unsupported entry and continue with the others.

The script writes `manifest.csv` next to the output plot directory.

## How it works

The database stores `cuspforms_pretty` as Sage-style symbolic series rather
than numeric arrays.  `plot_cusp_growth.py`:

1. reads one JSON entry at a time;
2. extracts the database's chosen complex embeddings for the field generators
   `u`, `v`, and (when present) `w`;
3. parses the symbolic series with a restricted arithmetic parser (no `eval`);
4. computes \(|a_n|\), \(d(n)n^{(k-1)/2}\), and summary statistics;
5. saves one PNG per basis element plus a CSV manifest.

Running on one file at a time keeps memory use bounded even though the complete
database is several gigabytes.

## Tests

```bash
python -m pip install pytest
pytest -q
```

## Data source and citation

The source data and its documentation are maintained in
[`David-Berghaus/noncong_database`](https://github.com/David-Berghaus/noncong_database).
Please cite:

> David Berghaus, Hartmut Monien, and Danylo Radchenko, *A Database of Modular
> Forms on Noncongruence Subgroups*, [arXiv:2301.02135](https://arxiv.org/abs/2301.02135).

The computational background is described in:

> David Berghaus, Hartmut Monien, and Danylo Radchenko, *On the Computation of
> Modular Forms on Noncongruence Subgroups*,
> [arXiv:2207.13365](https://arxiv.org/abs/2207.13365).

This repository contains plotting code and derived images; it does not
redistribute the source database.

## License

The plotting code in this repository is released under the MIT License.  The
upstream database is a separate project and may have separate terms.
