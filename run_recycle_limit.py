"""Purpose: find the largest recycle ratio that still keeps the product,
by sweeping r from 0 to 0.95.

Output: cho_results/fig_recycle_limit.png     product lost vs r, the same
        zoomed on the limit, and medium saved against mAb lost
        cho_results/recycle_sweep_h*.csv      one row per ratio

Notes:  about 30 s. Every ratio is compared with conventional perfusion
        (r = 0) on the same time grid, so the difference is the recycling and
        not the numerics, and the whole sweep is repeated at half the step to
        show the answer does not depend on it. Options:

          python run_recycle_limit.py --prices 5 1 2000   adds economics
          python run_recycle_limit.py --window 16 20      KPI window in days
          python run_recycle_limit.py --loss-limit 0.02   tolerate 2 %, not 5 %

        Prices are medium cost per L, return cost per L and product value per
        g, in one currency of your choice. Without them no economics is
        reported.
"""
from argparse import ArgumentParser

from cho.plots import plot_recycle_boundary
from cho.recycle_limit import print_summary, recycle_sweep
from cho.scenario_solver import H_STEP
from cho.tables import RESULTS_DIR, write_csv

parser = ArgumentParser(description=__doc__)
parser.add_argument("--prices", nargs=3, type=float, metavar=("CM", "CR", "CP"),
                    help="medium cost/L, return cost/L, product value/g")
parser.add_argument("--cap", type=float, help="largest tolerated value of product lost")
parser.add_argument("--loss-limit", type=float, default=0.05,
                    help="tolerated product loss, 0.05 = 5%% (default)")
parser.add_argument("--window", nargs=2, type=float, default=(0.0, 20.0),
                    metavar=("T1", "T2"), help="KPI window in days (default 0 20)")
parser.add_argument("--output", default=RESULTS_DIR, help="folder for the CSV tables")
args = parser.parse_args()
if args.prices and min(args.prices) < 0:
    parser.error("Prices must be nonnegative.")
if args.cap is not None and (not args.prices or args.cap < 0):
    parser.error("A nonnegative cap requires prices.")

window = tuple(args.window)
main = None
for h in (H_STEP, H_STEP / 2):
    columns, rows, summary = recycle_sweep(
        h=h, loss_limit=args.loss_limit, prices=args.prices, cap=args.cap,
        window=window)
    print_summary(summary)
    path = write_csv(columns, rows, f"recycle_sweep_h{h:g}", folder=args.output)
    print(f"  Saved: {path}")
    if main is None:
        main = (columns, rows, summary)

path = plot_recycle_boundary(*main, "fig_recycle_limit.png")
print(f"\nSaved: {path}")
