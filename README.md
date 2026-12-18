# CHO perfusion bioreactor model

## 1. Purpose

This project models a CHO perfusion bioreactor producing a monoclonal
antibody, with and without medium recycling.

## 2. How to run

### 2.1 Scripts

1) `run_comparison_perf_fed.py` — check that the perfusion balances are
   implemented correctly by comparing them with fed-batch (4 s)
   *(Figure 2. This figure compares independent fed-batch integration in the report)*
2) `run_rk4_step_eval.py` — check that the RK4 step size h is justified (2 min)
   *(Figure 3. Bleed activation and day-20 relative errors for X, S, W, and P in the report)*
3) `run_montecarlo.py` — compare the RK4 result with Monte Carlo (30 s)
   *(Figure 4. We used Monte Carlo simulation as a practice of the stochastic method taught in the course in the report)*
4) `run_comparison_perf_recycle.py` — compare 0 % and 50 % recycle in perfusion (4 s)
   *(Figure 6. RK4 solutions for conventional perfusion (solid blue) and 50% recycle (dashed orange) in the report)*
5) `run_sensitivity.py` — sensitivity comparison (1 min)
   *(Figure 7. Eight largest absolute normalized sensitivities of 20-day productivity, Figure D1. Heat map of normalized sensitivity over days from 0 to 20 in the report)*
6) `run_recycle_limit.py` — compare results across recycle ratios (30 s)
   *(No figures in the report. Table 6. Selected ratios from the 20-day search in the report)*

`check_cases.py`, `check_lactate.py` and `check_scenarios.py` check the
program for errors and confirm its internal logic.

`run_recycle_limit.py` takes options:

```bash
python run_recycle_limit.py --prices 5 1 2000   # medium cost/L, return cost/L, product value/g
python run_recycle_limit.py --window 16 20      # KPI window in days (default 0 20)
python run_recycle_limit.py --loss-limit 0.02   # tolerate 2 % product loss instead of 5 %
```

### 2.2 Output folder

Every figure and CSV is written to `cho_results/`, created on the first run
and not tracked by git.

### 2.3 Docker

```bash
docker compose up -d --build          # first time only
docker compose exec cho bash          # enter the container
python run_comparison_perf_recycle.py
```

The project folder is mounted at `/workspace`, not copied: editing a file on
your computer changes it in the container and the other way round, and
results appear on your computer. Rebuild only when `requirements.txt`
changes.

```bash
docker compose stop      # stop
docker compose start     # start again
docker compose down      # remove the container; your files stay
```

On Linux and macOS, put your ids in `.env` before the first build, so files
made in the container belong to you. `docker-compose.yml` falls back to
1000:1000.

```bash
printf "UID=%s\nGID=%s\n" "$(id -u)" "$(id -g)" > .env
```

### 2.4 Virtual environment

Needs Python 3.12.

```bash
python -m venv .venv
.venv\Scripts\activate                # Windows
source .venv/bin/activate             # Linux / macOS
pip install -r requirements.txt
python run_comparison_perf_recycle.py
```

### 2.5 Google Colab

Nothing to install. Open a new notebook at <https://colab.new>, paste this
into one cell and run it. It downloads the project, runs all six `run_*.py`
programs and shows their printed results and figures below the cell. It takes
a few minutes.

```python
# 1. Download the project
%cd /content
!rm -rf cho-perfusion
!git clone https://github.com/JJLee1215/cho-perfusion.git
%cd /content/cho-perfusion

# 2. Run every run_*.py and show its figures
from pathlib import Path
from IPython.display import Image, display

shown = set()
for script in sorted(Path(".").glob("run_*.py")):
    print(f"\n{'=' * 70}\n{script}\n{'=' * 70}")
    !python {script}
    for fig in sorted(Path("cho_results").glob("*.png")):
        if fig.name not in shown:
            shown.add(fig.name)
            print(fig)
            display(Image(str(fig), width=900))

print("\nAll programs have been run.")
```

The source files are in the folder panel on the left, under `cho-perfusion`.
Colab deletes the files when the session ends, so download any results you
want to keep.

## 3. Project structure

```
cho-docker/
├── cho/                            the model package
│   ├── __init__.py
│   ├── parameters.py
│   ├── kinetics.py
│   ├── flows.py
│   ├── model.py
│   ├── solver.py
│   ├── scenario_solver.py
│   ├── metrics.py
│   ├── sensitivity.py
│   ├── recycle_limit.py
│   ├── stochastic.py
│   ├── verification.py
│   ├── plots.py
│   └── tables.py
├── cho_results/                    figures and CSV tables
├── run_comparison_perf_fed.py
├── run_comparison_perf_recycle.py
├── run_rk4_step_eval.py
├── run_montecarlo.py
├── run_sensitivity.py
├── run_recycle_limit.py
├── check_cases.py
├── check_lactate.py
├── check_scenarios.py
├── perfusion_study.py              self-contained script, does not import cho/
├── requirements.txt
├── Dockerfile
├── docker-compose.yml
├── .dockerignore
├── .env                            UID/GID, not tracked
├── .gitignore
└── README.md
```

## 4. Model reference

### 4.1 State vector

`[X, S, W, P, V, M_harvest, M_fresh]` — viable cells [10⁹ cells/L], glucose
[g/L], lactate [g/L], mAb [g/L], volume [L], and the cumulative harvested
mAb [g] and fresh medium [L].

### 4.2 KPI window

Performance is reported over a window `(t1, t2)` in days, set by
`cho.metrics.WINDOW`. The default is day 0–20, the whole run. Pass
`window=(16, 20)` to any `cho.sensitivity` function, or edit `WINDOW` at the
top of a run script, to use the late window instead.
