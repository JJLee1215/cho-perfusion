# CHO perfusion bioreactor model

## 1. Purpose

This project models a CHO perfusion bioreactor producing a monoclonal
antibody, with and without medium recycling. The mass balances are solved
with a hand-written fixed-step RK4, checked against SciPy's LSODA, a grid
convergence study and a stochastic (tau-leaping) model. It answers two
questions: how much fresh medium recycling saves, and how far the recycle
ratio can be pushed before the product is lost.

## 2. How to run

Every script is run from the project root. Results are written to
`cho_results/`.

### 2.1 Docker

```bash
docker compose up -d --build          # first time only
docker compose exec cho bash          # enter the container
python run_comparison_perf_recycle.py
```

The project folder is mounted at `/workspace`, not copied: edits sync both
ways and results appear on your computer. Stop with `docker compose stop`,
start again with `docker compose start`. Rebuild only when
`requirements.txt` changes.

On Linux and macOS, put your ids in `.env` before the first build, so files
made in the container belong to you:

```bash
printf "UID=%s\nGID=%s\n" "$(id -u)" "$(id -g)" > .env
```

### 2.2 Virtual environment

Needs Python 3.12.

```bash
python -m venv .venv
.venv\Scripts\activate                # Windows
source .venv/bin/activate             # Linux / macOS
pip install -r requirements.txt
python run_comparison_perf_recycle.py
```

### 2.3 Google Colab

Colab already has NumPy, SciPy and Matplotlib, so only the code is needed.

```python
!git clone <repository-url> cho-docker
%cd cho-docker
!python run_comparison_perf_recycle.py
```

Without a repository, upload the folder to Colab and `%cd` into it. The
`%cd` matters: a script imports `cho/` from the folder it sits in, so it
must stay next to the package.

Figures are saved as files, never displayed. To see one:

```python
from IPython.display import Image
Image("cho_results/fig_performance.png")
```

## 3. File structure

### Scripts (project root)

| Script | What it does | Time | Figures |
|---|---|---|---|
| `run_comparison_perf_recycle.py` | Conventional perfusion vs perfusion with recycling. **Start here.** | 4 s | `fig_perfusion_vs_recycle`, `fig_performance` |
| `run_comparison_perf_fed.py` | Verification: the model in its no-outflow limit vs an independently written fed-batch model solved with LSODA | 4 s | `fig_verify_fedbatch` |
| `run_rk4_step_eval.py` | Is the RK4 step small enough? Error vs step size against an N = 10⁶ reference | 2 min | `fig_convergence` |
| `run_montecarlo.py` | RK4 vs a stochastic (tau-leaping) model; noise falls as 1/√(cells) | 30 s | `fig_montecarlo` |
| `run_sensitivity.py` | Kinetic parameters, initial conditions and operating conditions ±10 % | 1 min | `fig_tornado`, `fig_ic_sensitivity`, `fig_sensitivity_map`, `fig_operating_sensitivity` |
| `run_cases.py` | Four recycle cases vs conventional perfusion, then η_S and η_W swept from 0 to 100 % | 20 s | `fig_cases`, `fig_recovery` |
| `run_recycle_limit.py` | Largest recycle ratio within a tolerated product loss, with optional economics | 30 s | `fig_recycle_limit`, plus CSV tables |
| `check_scenarios.py` | Regression check: the vectorized solver must match `solver.simulate()` | 10 s | console |
| `check_lactate.py` | Structural check of the lactate kinetics: analytic bounds on q_W vs a numerical scan | 4 s | console |

`run_recycle_limit.py` takes options:

```bash
python run_recycle_limit.py --prices 5 1 2000   # medium cost/L, return cost/L, product value/g
python run_recycle_limit.py --window 16 20      # KPI window in days (default 0 20)
python run_recycle_limit.py --loss-limit 0.02   # tolerate 2 % product loss instead of 5 %
```

### Package

```
cho/
├── parameters.py       PAR (kinetics), OP (operating conditions), Y0 (initial state)
├── kinetics.py         specific rates per cell; takes scalars or arrays
├── flows.py            fresh feed, outflow, bleed, harvest, recycle per mode
├── model.py            mass balances: perfusion_recycle_odes(), fedbatch_odes()
├── solver.py           hand-written RK4, simulate(), LSODA wrapper
├── scenario_solver.py  the same balances vectorized: many scenarios at once
├── metrics.py          KPIs over a time window
├── sensitivity.py      one-at-a-time sensitivity
├── recycle_limit.py    recycle-ratio sweep, loss limit, optional economics
├── stochastic.py       Monte Carlo (tau-leaping) version
├── verification.py     comparing two solutions; grid convergence
├── plots.py            every figure
└── tables.py           CSV output
```

### Other files

| File | |
|---|---|
| `cho_results/` | every figure and CSV, created on the first run and not tracked by git |
| `requirements.txt` | NumPy, SciPy, Matplotlib — pinned versions |
| `Dockerfile`, `docker-compose.yml`, `.env` | the container; `.env` holds your UID/GID and is not tracked |
| `perfusion_study.py` | a separate, self-contained script that reproduces the analysis in one file. It does not import `cho/` and is left unchanged |

### State vector

`[X, S, W, P, V, M_harvest, M_fresh]` — viable cells [10⁹ cells/L], glucose
[g/L], lactate [g/L], mAb [g/L], volume [L], and the cumulative harvested
mAb [g] and fresh medium [L].

### KPI window

Performance is reported over a window `(t1, t2)` in days, set by
`cho.metrics.WINDOW`. The default is day 0–20, the whole run. Pass
`window=(16, 20)` to any `cho.sensitivity` function, or edit `WINDOW` at the
top of a run script, to use the late window instead.
