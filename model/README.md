# Fast vs. Free — Nugget 2 replication (break-even condition)

This folder reproduces every number and figure in the write-up
*"When Are Free Buses Efficient? A break-even condition for fare-free transit, and New York's 2023–24 pilot"* (Alexander Zhao, APMA 4903, Nugget 2).

It solves the Lehe–Pandey (2025) bus-route model with a fare-dependent boarding time
(paid boarding `dbar_P`, free boarding `dbar_P − Δ`) under an **illustrative calibration**
(our assumptions, not NYC data), and computes the break-even boarding saving exactly and
with the paper's approximations.

## Run it

From the repository root:

```bash
python -m venv .venv && source .venv/bin/activate   # optional
pip install -r model/requirements.txt
python model/reproduce.py
```

Runs in about two seconds on a laptop. No data download or network access is needed.
`model/requirements.txt` needs only numpy, scipy and matplotlib; the repository's
top-level `requirements.txt` also covers it.

In Google Colab: `!git clone https://github.com/Y1nfinity/mta-fare-free.git` then
`!python mta-fare-free/model/reproduce.py`.

The expected output is committed in `results/numbers.txt`, so you can compare your run against it.

## Output

| File | What it holds | Where it is used |
| --- | --- | --- |
| `results/numbers.txt` | Table 1 and every number quoted in the text | Sections 4–6 |
| `results/numbers.json` | The same, machine-readable | — |
| `figures/fig1_welfare_jump.pdf` | Welfare vs. fare, and the jump at zero (T and L) | Figure 1 |
| `figures/fig2_threshold_lambda.pdf` | Break-even saving vs. the cost of public funds | Figure 2 |
| `figures/fig3_eta_accuracy.pdf` | η/2 vs. the exact threshold | Figure 3 |

## Files

- `model.py` — the model: bus pace (A1), trip cost (A2), exponential demand (A3), welfare (A4),
  the equilibrium (Lemma 0, solved with Brent's method), the optimal fare (Lemma 2), and the
  exact break-even saving (Proposition 3, solved with Brent's method).
- `reproduce.py` — computes the tables and draws the figures.

## Calibration

| Parameter | Value |
| --- | --- |
| Free-flow pace ū | 6 min/mile |
| Paid boarding time δ̄_P | 4 s per rider |
| Route cycle R, fleet B | 6 miles, 10 buses |
| Trip length ℓ | 1.5 miles |
| Value of waiting β / riding γ | $0.50 / $0.30 per minute |
| Demand | f(z) = α e^(−Ωz), Ω = 0.15 per $, α set so 25 riders/min ride at $2.90 |

Units throughout: minutes, miles, dollars. Ridership is riders per minute; welfare is dollars per minute.
