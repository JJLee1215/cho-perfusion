"""Figures. Saved as PNG (no display in Docker)."""
import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from .metrics import WINDOW, window_label  # noqa: E402

BIO_STATES = [("Viable cells X", "10^9 cells/L"), ("Glucose S", "g/L"),
              ("Lactate W", "g/L"), ("mAb P", "g/L")]


def _style(ax, title, ylabel):
    ax.set(title=title, xlabel="Time (days)", ylabel=ylabel)
    ax.grid(True)
    ax.legend()


def plot_fedbatch_limit(t_fb, y_fb, t_lim, y_lim, max_diff, path):
    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    axes = axes.flatten()
    for i, (title, unit) in enumerate(BIO_STATES + [("Reactor volume", "Volume (L)")]):
        axes[i].plot(t_fb, y_fb[:, i], lw=2, label="Fed-batch")
        axes[i].plot(t_lim, y_lim[:, i], "--", lw=2, label="Perfusion limit")
        _style(axes[i], title, unit)

    axes[5].axis("off")
    axes[5].text(0.05, 0.70, "Fed-batch limiting-case verification", fontsize=12, weight="bold")
    axes[5].text(0.05, 0.50, f"Maximum absolute difference:\n{max_diff:.3e}", fontsize=12)
    axes[5].text(0.05, 0.25, "Harvest = 0\nBleed = 0\nRecycle = 0", fontsize=11)
    fig.suptitle("Validation of the Fed-Batch Limiting Case", fontsize=15)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_perfusion_vs_recycle(t_pf, y_pf, t_rc, y_rc, X_set, path):
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    for ax, i, (title, unit) in zip(axes.flat, range(4), BIO_STATES):
        ax.plot(t_pf, y_pf[:, i], label="Conventional perfusion")
        ax.plot(t_rc, y_rc[:, i], "--", label="Perfusion + recycle")
        if i == 0:
            ax.axhline(X_set, linestyle=":", label="VCD setpoint")
        _style(ax, title, unit)
    fig.suptitle("Conventional Perfusion vs Medium Recycling", fontsize=15)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_performance(m_pf, m_rc, path):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    labels = ["Conventional", "Recycle"]
    for ax, key, title, ylabel in [
        (axes[0], "productivity", "Average volumetric productivity", "g mAb/L reactor/day"),
        (axes[1], "efficiency", "Fresh-medium efficiency", "g mAb/L fresh medium"),
    ]:
        ax.bar(labels, [m_pf[key], m_rc[key]])
        ax.set(title=title, ylabel=ylabel)
        ax.grid(axis="y")
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_fedbatch_check(t, y_model, y_ref, result, path):
    """Overlay: our model (RK4) vs independent fed-batch model (LSODA)."""
    panels = BIO_STATES + [("Reactor volume V", "L")]
    names = ["X", "S", "W", "P", "V"]
    fig, axes = plt.subplots(2, 3, figsize=(15, 8))
    for i, (ax, (title, unit)) in enumerate(zip(axes.flat, panels)):
        ax.plot(t, y_ref[:, i], color="0.7", lw=6, label="Fed-batch model (LSODA)")
        ax.plot(t, y_model[:, i], "--", color="C0", lw=2, label="Perfusion model, no outflow (RK4)")
        ax.set(title=f"{title}  (max rel. diff {result[names[i]][1]:.1e})",
               xlabel="Time (days)", ylabel=unit)
        ax.grid(True)
    axes[0, 0].legend()
    axes[1, 2].axis("off")
    axes[1, 2].text(0.05, 0.5, "B = H = R = 0\nF_f = F_feed_fb", fontsize=13)
    fig.suptitle("Verification: perfusion model vs independent fed-batch model", fontsize=15)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)


def plot_convergence(results, h_code, tolerances, path, curves=None, n_ref=1_000_000,
                     T_final=20, zoom=(2.0, 2.6), ylim=(38.5, 40.6)):
    """Left: X(t) for each step size (zoom), with computed points as markers.
    Right: relative error at day 20 vs step size for each variable.

    results: {variable name: rows from convergence_rk4()}, row = (h, N, rel. error, ok)
    curves:  {"ref": (t, X), h: (t, X), ...}  X trajectories for the left panel
    """
    fig, (a1, ax) = plt.subplots(1, 2, figsize=(14, 5.2),
                                 gridspec_kw={"width_ratios": [1, 1.15]})

    # ---- left: what a step size looks like ------------------------------
    if curves is not None:
        t_ref, X_ref = curves["ref"]
        m = (t_ref >= zoom[0]) & (t_ref <= zoom[1])
        a1.plot(t_ref[m], X_ref[m], color="k", lw=3, alpha=0.35,
                label=f"reference (N = {n_ref:,})")
        styles = ["o", "s", "^", "D"]
        for k, h in enumerate([h for h in curves if h != "ref"]):
            t, X = curves[h]
            m = (t >= zoom[0]) & (t <= zoom[1])
            every = max(1, int(round(0.02 / h)))   # mark at most one point per 0.02 day
            color = "red" if h == h_code else f"C{k + 4}"
            a1.plot(t[m], X[m], "-", color=color, lw=1.5, marker=styles[k % 4], ms=6,
                    markevery=every, label=f"h = {h:g} day (N = {round(T_final / h):,})")
        a1.set(xlabel="Time [day]", ylabel="X [10$^9$ cells/L]", xlim=zoom, ylim=ylim,
               title=f"X(t) where bleed starts (zoom: day {zoom[0]}–{zoom[1]})")
        a1.grid(True, alpha=0.4)
        a1.legend(loc="lower right", fontsize=9)

    # ---- right: error vs step size --------------------------------------
    for k, (name, rows) in enumerate(results.items()):
        h = [r[0] for r in rows if r[3]]
        e = [r[2] for r in rows if r[3]]
        ax.loglog(h, e, "o-", color=f"C{k}", lw=2, ms=7, label=name)

    ax.set_xlim(1.5e-1, 1.3e-4)   # inverted: left = few points, right = many points
    for tol in tolerances:
        ax.axhline(tol, color="0.75", lw=1, ls="--")
        ax.text(1.4e-4, tol * 1.08, f"{tol:.0e}", ha="right", va="bottom",
                fontsize=10, color="0.4")
    ax.axvline(h_code, color="red", lw=1.5)
    ax.text(h_code * 0.9, 1.2e-3, f"code: h = {h_code:g} day\n(N = {round(T_final / h_code):,})",
            color="red", fontsize=10, ha="left", va="center")
    ax.text(0.98, 0.78, f"Reference: RK4 with N = {n_ref:,}\n(h = {T_final / n_ref:.0e} day)",
            transform=ax.transAxes, ha="right", va="top", fontsize=9, color="0.3")
    ax.set(xlabel="Step size h [day]   (← fewer points | more points →)",
           ylabel="Relative error at day 20",
           title="Error decreases with more numerical points")
    ax.grid(True, which="major", alpha=0.4)
    ax.legend(title="Variable", loc="lower left")

    fig.suptitle("Perfusion (R = 0): how many numerical points?", fontsize=14)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)



def plot_mc_vs_rk4(t_rk, X_rk, t_mc, Xs, n_cells, cvs, slope, n_real, path, n_show=20):
    """Left: X from Monte Carlo runs, their mean and RK4. Right: noise (CV) vs cell number."""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5))

    for j in range(min(n_show, Xs.shape[1])):
        a1.plot(t_mc[::10], Xs[::10, j], color="0.75", lw=0.8)
    a1.plot([], [], color="0.75", label=f"single MC runs ({n_show} shown)")
    a1.plot(t_mc, Xs.mean(axis=1), color="C1", lw=2.5, label=f"MC mean ({Xs.shape[1]} runs)")
    a1.plot(t_rk, X_rk, "--", color="C0", lw=2, label="RK4")
    a1.set(xlabel="Time (days)", ylabel="X (10^9 cells/L)",
           title=f"X: Monte Carlo (~{int(n_cells[1]):,} cells) vs RK4")
    a1.grid(True); a1.legend(loc="lower right")

    c0 = cvs[-1] * np.sqrt(n_cells[-1])                # CV = c0 / sqrt(n)
    nn = np.logspace(np.log10(n_cells[0]) - 0.3, np.log10(n_real) + 0.3, 50)
    a2.loglog(n_cells, cvs, "o", color="C1", ms=8, label="Monte Carlo")
    a2.loglog(nn, c0 / np.sqrt(nn), "--", color="C0", label=f"CV ∝ 1/√n (fit slope {slope:.2f})")
    a2.loglog([n_real], [c0 / np.sqrt(n_real)], "*", color="C3", ms=15,
              label=f"real reactor ({n_real:.0e} cells): CV ≈ {c0 / np.sqrt(n_real):.0e}")
    a2.set(xlabel="Cells in reactor", ylabel="Noise in X (CV = std / mean)",
           title="Random noise vanishes as cell number grows")
    a2.grid(True, which="major"); a2.legend(loc="lower left")

    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)




# ------------------------------------------------------------
# Sensitivity figures
# ------------------------------------------------------------
PAR_LABELS = {
    "mu_max_S": r"$\mu_{max,S}$", "mu_max_W": r"$\mu_{max,W}$",
    "mu_d_max_S": r"$\mu_{d,max,S}$", "mu_d_max_W": r"$\mu_{d,max,W}$",
    "K_I_W": r"$K_{I,W}$", "K_I_S": r"$K_{I,S}$", "K_S": r"$K_S$", "K_W": r"$K_W$",
    "K_d_W": r"$K_{d,W}$", "K_d_S": r"$K_{d,S}$", "Y_X_S": r"$Y_{X/S}$", "Y_X_W": r"$Y_{X/W}$",
    "m_S": r"$m_S$", "Y_P_XA": r"$Y_{P,XA}$", "Y_P_XB": r"$Y_{P,XB}$", "Y_W_S": r"$Y_{W/S}$",
}
KPI_LABELS = {"productivity": "Productivity", "efficiency": "Medium eff.",
              "glucose_yield": "Glucose yield", "X_avg": "avg X", "S_avg": "avg S",
              "W_avg": "avg W", "P_avg": "avg P"}


def plot_tornado(sens, path, kpi="productivity", top=8, frac=0.10, window=WINDOW):
    """Top parameters by |normalized sensitivity| of one KPI; bars = % change at +/- frac."""
    keys = sorted(sens, key=lambda k: abs(sens[k]["S"][kpi]), reverse=True)[:top][::-1]
    y = np.arange(len(keys))
    plus = [sens[k]["plus"][kpi] for k in keys]
    minus = [sens[k]["minus"][kpi] for k in keys]
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.barh(y, plus, color="C0", label=f"+{frac:.0%}")
    ax.barh(y, minus, color="C1", label=f"-{frac:.0%}")
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(y, [PAR_LABELS.get(k, k) for k in keys])
    ax.set(xlabel=f"Change in {KPI_LABELS[kpi].lower()} ({window_label(window)}) (%)",
           title=f"Top {top} kinetic parameters (perfusion with recycle)")
    ax.grid(axis="x", alpha=0.4); ax.legend(loc="lower right")
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)


def plot_ic_sensitivity(ic, path, kpi="productivity", window=WINDOW):
    names = list(ic)
    y = np.arange(len(names))
    plus = [ic[n]["plus"][kpi] for n in names]
    minus = [ic[n].get("minus", {}).get(kpi, np.nan) for n in names]
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.barh(y + 0.2, plus, 0.4, color="C0", label="+10% (P0: +0.01 g/L)")
    ax.barh(y - 0.2, minus, 0.4, color="C1", label="-10%")
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(y, [f"${n[0]}_0$" for n in names])
    ax.set(xlabel=f"Change in {KPI_LABELS[kpi].lower()} ({window_label(window)}) (%)",
           title="Initial-condition sensitivity")
    ax.grid(axis="x", alpha=0.4); ax.legend(loc="lower right")
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)


def plot_sensitivity_map(sens, kpis, path, unreliable=("W_avg",)):
    """Heat map of normalized sensitivity S (parameters x KPIs).
    Columns in `unreliable` (baseline ~ 0) are greyed out."""
    keys = list(sens)
    M = np.array([[sens[k]["S"][n] for n in kpis] for k in keys], dtype=float)
    show = M.copy()
    for j, n in enumerate(kpis):
        if n in unreliable:
            show[:, j] = np.nan
    lim = np.nanmax(np.abs(show))
    fig, ax = plt.subplots(figsize=(9, 8))
    im = ax.imshow(show, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    for i in range(len(keys)):
        for j, n in enumerate(kpis):
            txt = "n/a" if n in unreliable else f"{M[i, j]:.2f}"
            dark = n not in unreliable and abs(M[i, j]) > 0.6 * lim
            ax.text(j, i, txt, ha="center", va="center", fontsize=8,
                    color="0.5" if n in unreliable else ("white" if dark else "k"))
    ax.set_xticks(range(len(kpis)), [KPI_LABELS[n] for n in kpis], rotation=30, ha="right")
    ax.set_yticks(range(len(keys)), [PAR_LABELS.get(k, k) for k in keys])
    fig.colorbar(im, ax=ax, label="Normalized sensitivity S")
    ax.set_title("Normalized sensitivity (W column n/a: baseline W ≈ 0)")
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)


def plot_efficiency_sweep(rows_S, rows_W, path):
    """Left: eta_S sweep (eta_W at base). Right: eta_W sweep (eta_S at base)."""
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
    for ax, rows, sym, base in [(axes[0], rows_S, r"$\eta_S$", "base: 100%"),
                                (axes[1], rows_W, r"$\eta_W$", "base: 0%")]:
        x = [100 * r[0] for r in rows]
        ax.plot(x, [r[2]["productivity"] for r in rows], "o-", label="Productivity")
        ax.plot(x, [r[2]["efficiency"] for r in rows], "s--", label="Medium efficiency")
        ax.axhline(0, color="k", lw=0.8)
        ax.set(xlabel=f"{sym} (%)   ({base})", title=f"Effect of {sym}")
        ax.grid(alpha=0.4)
    axes[0].set_ylabel("Change vs base case (%)")
    axes[0].legend()
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)




OP_LABELS = {"X_set": r"$X_{set}$", "VVD": "VVD", "S_feed": r"$S_f$",
             "recycle_fraction": "r (recycle ratio)"}


def plot_operating_tornado(sens, path, kpi="productivity", frac=0.10, window=WINDOW):
    """Operating-condition sensitivity, same style as plot_tornado."""
    keys = sorted(sens, key=lambda k: abs(sens[k]["S"][kpi]))
    y = np.arange(len(keys))
    fig, ax = plt.subplots(figsize=(8, 3.5))
    ax.barh(y, [sens[k]["plus"][kpi] for k in keys], color="C0", label=f"+{frac:.0%}")
    ax.barh(y, [sens[k]["minus"][kpi] for k in keys], color="C1", label=f"-{frac:.0%}")
    ax.axvline(0, color="k", lw=0.8)
    ax.set_yticks(y, [OP_LABELS.get(k, k) for k in keys])
    ax.set(xlabel=f"Change in {KPI_LABELS[kpi].lower()} ({window_label(window)}) (%)",
           title="Operating-condition sensitivity (perfusion with recycle)")
    ax.grid(axis="x", alpha=0.4); ax.legend(loc="lower right")
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)


def plot_case_comparison(conv, cases, path, window=WINDOW):
    """Productivity and medium efficiency of each case vs conventional perfusion."""
    names = ["Conventional"] + list(cases)
    prod = [conv["productivity"]] + [cases[n][0]["productivity"] for n in cases]
    eff = [conv["efficiency"]] + [cases[n][0]["efficiency"] for n in cases]
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.5))
    for ax, vals, key, ylabel in [(axes[0], prod, "productivity", "g mAb / L reactor / day"),
                                  (axes[1], eff, "efficiency", "g mAb / L fresh medium")]:
        bars = ax.bar(names, vals, color=["0.6"] + [f"C{i}" for i in range(len(cases))])
        for b, n in zip(bars[1:], cases):
            ax.text(b.get_x() + b.get_width() / 2, b.get_height(),
                    f"{cases[n][1][key]:+.1f}%", ha="center", va="bottom", fontsize=10)
        ax.set(ylabel=ylabel,
               title=f"{KPI_LABELS[key]} ({window_label(window)}) vs conventional")
        ax.tick_params(axis="x", rotation=15); ax.grid(axis="y", alpha=0.4)
    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)

def plot_recycle_boundary(columns, rows, summary, path):
    """Left: product lost vs recycle ratio, with the tolerated-loss line.
    Right: the trade-off, medium saved against mAb lost."""
    table = np.array(rows, dtype=float)
    col = {name: table[:, i] for i, name in enumerate(columns)}
    r, loss, saved, lost = col["r"], col["loss_pct"], col["saved_L"], col["lost_g"]
    limit, limit_pct = summary["limit_r"], 100 * summary["loss_limit"]

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5))
    a1.plot(100 * r, loss, color="C0", lw=2)
    a1.axhline(limit_pct, color="C1", ls="--", label=f"{limit_pct:g}% limit")
    if np.isfinite(limit):
        a1.axvline(100 * limit, color="C3", lw=1.2)
        a1.plot([100 * limit], [summary["limit_loss_pct"]], "*", color="C3", ms=14,
                label=f"largest r = {limit:.3f}")
    a1.set(xlabel="Recycle ratio r (%)", ylabel="Product lost vs conventional (%)",
           title=f"How far r can go ({window_label(summary['window'])})")
    a1.grid(alpha=0.4); a1.legend(loc="upper left")

    a2.plot(lost, saved, color="C0", lw=2)
    if np.isfinite(limit):
        a2.plot([summary["limit_lost_g"]], [summary["limit_saved_L"]], "*",
                color="C3", ms=14, label=f"r = {limit:.3f}")
        a2.legend(loc="upper left")
    a2.set(xlabel="mAb lost (g)", ylabel="Fresh medium saved (L)",
           title="Trade-off: medium saved per gram of mAb given up")
    a2.grid(alpha=0.4)

    fig.tight_layout(); fig.savefig(path, dpi=200); plt.close(fig)
