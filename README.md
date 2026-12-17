# CHO perfusion model — Docker dev environment

Dynamic model of a CHO perfusion bioreactor producing a monoclonal antibody,
with and without medium recycling: mass balances solved with a hand-written
RK4, verified against SciPy's LSODA and against a Monte Carlo simulation.

## 1. First time (build + start)
```bash
docker compose up -d --build
```

## 2. Enter the container
```bash
docker compose exec cho bash
```
The project folder is **mounted** at `/workspace` (not copied), so editing a
file on your computer changes it in the container and the other way round —
no rebuild needed. Figures and CSVs appear in the same folder on your computer.

## 3. Stop / restart
```bash
docker compose stop      # stop
docker compose start     # start again
docker compose down      # remove container (your files stay)
```
Rebuild only when `requirements.txt` changes: `docker compose up -d --build`.

## Scripts
Run them from `/workspace` inside the container (or anywhere with NumPy,
SciPy and Matplotlib installed).

| Script | What it does | Time | Output |
|---|---|---|---|
| `main.py` | Conventional perfusion vs perfusion with recycling | 4 s | `fig2_perfusion_vs_recycle.png`, `fig3_performance.png` |
| `verify.py` | Fed-batch limit: our RK4 model vs an independently written model solved with LSODA | 4 s | `fig_verify_fedbatch.png` |
| `convergence.py` | Is the time step small enough? RK4 error vs N against an N = 10⁶ reference | 1 min | `fig_convergence.png` |
| `montecarlo.py` | RK4 vs a stochastic (tau-leaping) model; noise falls as 1/√(cells) | 10 s | `fig_montecarlo.png` |
| `run_sensitivity.py` | Kinetic parameters, initial conditions and operating conditions ±10 % | 15 s | `fig_tornado.png`, `fig_ic_sensitivity.png`, `fig_sensitivity_map.png`, `fig_operating_sensitivity.png` |
| `run_cases.py` | Four recycle cases vs conventional perfusion | 4 s | `fig_cases.png` |
| `recovery.py` | Glucose recovery η_S and lactate removal η_W, one at a time | 5 s | `fig_recovery.png` |
| `run_recycle_limit.py` | Largest recycle ratio r within a tolerated product loss, with optional economics | 20 s | `fig_recycle_limit.png`, `cho_results/*.csv` |
| `check_scenarios.py` | Regression check: the vectorized scenarios must match `solver.simulate()` | 10 s | console |
| `check_lactate.py` | Structural check of the lactate kinetics: bounds on q_W vs a scan and a run | 4 s | console |

`run_recycle_limit.py` takes options:
```bash
python run_recycle_limit.py --prices 5 1 2000   # medium cost/L, return cost/L, product value/g
python run_recycle_limit.py --window 16 20      # KPI window in days (default: 0 20)
python run_recycle_limit.py --loss-limit 0.02   # tolerate 2 % product loss instead of 5 %
```

## Package layout
```
cho/
├── parameters.py   PAR (kinetics), OP (operating conditions), Y0 (initial state)
├── kinetics.py     specific rates per cell; takes scalars or arrays
├── flows.py        F_fresh, F_out, bleed, harvest, recycle per operating mode
├── model.py        mass balances: bioreactor_odes() and an independent fedbatch_odes()
├── solver.py       hand-written RK4, simulate(), LSODA wrapper
├── scenarios.py    the same balances vectorized: many scenarios in one integration
├── metrics.py      KPIs over a time window (default: the whole run)
├── recycle_limit.py  recycle-ratio sweep, loss limit and optional economics
├── sensitivity.py  one-at-a-time sensitivity
├── stochastic.py   Monte Carlo (tau-leaping) version
├── verification.py comparing two solutions; grid convergence
├── diagnostics.py  structural checks of the kinetics
├── tables.py       CSV output
└── plots.py        every figure
```

State vector (7): `[X, S, W, P, V, M_harvest, M_fresh]` — viable cells
[10⁹ cells/L], glucose [g/L], lactate [g/L], mAb [g/L], volume [L], and the
cumulative harvested mAb [g] and fresh medium [L].

## KPI window
Performance is reported over a window `(t1, t2)` in days, set by
`cho.metrics.WINDOW` and **day 0–20 (the whole run) by default**. Pass
`window=(16, 20)` to any `cho.sensitivity` function, or edit `WINDOW` at the
top of a run script, to use the late window instead; `metrics.late_window_kpis()`
is kept for that case.

## `perfusion_study.py`
A separate, self-contained script that reproduces the report's analysis in one
file. It does not import `cho/` and is left unchanged; `check_scenarios.py`
and the table below exist so the two stay comparable. See
`perfusion_study_comparison.docx` for a feature-by-feature comparison.

## Linux/Mac: file ownership
Put your ids in `.env` (`id -u`, `id -g`) before the first build, so files
created in the container belong to you. `.env` is not tracked by git;
`docker-compose.yml` falls back to 1000:1000.
