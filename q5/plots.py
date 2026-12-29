#!/usr/bin/env python3
"""Figures of EoS_Q5: n_X/T^3 with the inversion against the equation of state, and the axial susceptibility.

Usage, from the root of the repository:
    python3 q5/plots.py <parameter file> <table> <output folder>

Needs numpy and matplotlib, and the executable ./EoS_Q5.
"""
import os
import subprocess
import sys
import tempfile

import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "..", "EoS_Q5")
COLORS = ["#4c78a8", "#e45756", "#2a9d5c", "#b279a2", "#8c6d31"]

# Columns of ./EoS_Q5 <param> eval
S, NB, NQ, N5, TAB_T, TAB_MUB, TAB_MUQ, TAB_MU5 = 8, 9, 10, 12, 18, 19, 20, 21

# name, index of mu_X in a point, column of n_X/T^3, column of mu_X in the inverted table, values of mu_X/T
PANELS = [("B", 1, NB, TAB_MUB, [0.5, 1.0, 1.5, 2.0, 2.5]),
          ("Q", 2, NQ, TAB_MUQ, [0.4, 0.8, 1.2]),
          ("5", 3, N5, TAB_MU5, [0.5, 1.0, 1.5])]

ENGLISH = dict(
    decimal=".", titles=["(a) Baryon number", "(b) Electric charge", "(c) Axial charge"],
    eos="equation of state", inv="through the inverted table", ideal="massless quarks",
    diff="inverted $-$ exact (MeV)", dT="in $T$", dmu=r"in $\mu$",
    titles5=["(a) Axial susceptibility", r"(b) $\mu_5$ for a given $n_5/s$"],
    fit=r"fit used here", lattice="lattice QCD (arXiv:2405.09484)", fit5=r"$\chi_5$ of lattice QCD", outside=r"$\mu_5 = 1.8\,T$, end of the domain")


def evaluate(param, table, points):
    """points: array (N, 4) with T, mu_B, mu_Q and mu_5 in MeV"""
    with tempfile.TemporaryDirectory() as tmp:
        a, b = os.path.join(tmp, "points"), os.path.join(tmp, "out")
        np.savetxt(a, points)
        subprocess.run([EXE, param, "eval", a, b] + ([table] if table else []), check=True, stdout=subprocess.DEVNULL)
        return np.genfromtxt(b)


def line_of(param, table, k, ratio, T):
    points = np.zeros((len(T), 4))
    points[:, 0], points[:, k] = T, ratio*T
    return evaluate(param, table, points)


def densities(param, table, labels=ENGLISH, muB_max=590., figsize=(13, 7.2)):
    """n_X/T^3 at fixed mu_X/T, with the other chemical potentials equal to zero. Lines: equation of state.
    Circles: (e, n_B, n_Q, n_5) of the line sent to the table, which returns T and mu."""
    num = lambda x: ("%.1f" % x).replace(".", labels["decimal"])
    fig, ax = plt.subplots(2, 3, figsize=figsize, sharex=True, height_ratios=[2.5, 1], layout="constrained")
    top, worst = [0.95, 0.95, 7.8], {}
    for c, (name, k, col, col_mu, values) in enumerate(PANELS):
        a, b = ax[0, c], ax[1, c]
        for i, r in enumerate(values):
            T = np.arange(100., 401., 2.)
            if name == "B":
                T = T[r*T < muB_max]
            v = line_of(param, table, k, r, T)
            Ti, mui = v[:, TAB_T], v[:, col_mu]
            a.plot(T, v[:, col], color=COLORS[i], lw=2)
            a.plot(Ti[5::10], (v[:, col]*(T/Ti)**3)[5::10], "o", ms=5.5, mfc="white", mec=COLORS[i], mew=1.4)
            b.plot(T, Ti - T, color=COLORS[i], lw=1.6)
            b.plot(T, mui - r*T, color=COLORS[i], lw=1.6, ls=":")
            worst[name, r] = (np.abs(Ti - T).max(), np.abs(mui - r*T).max())
            text = r"$\mu_{%s}/T$ = %s" % (name, num(r))
            y = v[-1, col]
            if T[-1] < 390:
                a.text(T[-1] + 5, y, text, color=COLORS[i], ha="left", va="center")
            else:
                up = not (name == "5" and i == 0)
                y = v[-1, col] + 0.012*top[c] if up else np.interp(318, T, v[:, col]) - 0.012*top[c]
                a.text(399, y, text, color=COLORS[i], ha="right", va="bottom" if up else "top")
            if name == "5":
                ideal = 3*r + 3*r**3/np.pi**2
                a.plot([350, 400], [ideal, ideal], color=COLORS[i], lw=1.6, ls="--")
        a.set_ylim(0, top[c])
        a.set_ylabel(r"$n_{%s}/T^3$" % name, loc="top")
        a.set_title(labels["titles"][c], loc="left")
        keys = [Line2D([], [], color="0.3", lw=2, label=labels["eos"]),
                Line2D([], [], color="0.3", ls="", marker="o", mfc="white", mew=1.4, ms=5.5, label=labels["inv"])]
        if name == "5":
            keys.append(Line2D([], [], color="0.3", lw=1.6, ls="--", label=labels["ideal"]))
        a.legend(handles=keys, frameon=False, loc="upper right" if name == "B" else "upper left")
        b.axhline(0, color="0.6", lw=0.8)
        b.set_ylim(-6.5, 4.5)
        b.set_xlabel("$T$ (MeV)", loc="right")
        b.set_ylabel(labels["diff"], loc="top")
        b.legend(handles=[Line2D([], [], color="0.3", lw=1.6, label=labels["dT"]),
                          Line2D([], [], color="0.3", lw=1.6, ls=":", label=labels["dmu"])],
                 frameon=False, loc="lower right", ncols=2)
    return fig, worst


def axial(param, param_ideal, labels=ENGLISH, n5_over_s=(0.02, 0.05, 0.1), mu5_max=1.8, figsize=(11, 4.6)):
    """chi_5 of the lattice and its fit, and the mu_5 that corresponds to a given n_5/s at mu_B = mu_Q = 0"""
    num = lambda x: ("%g" % x).replace(".", labels["decimal"])
    d = np.genfromtxt(os.path.join(HERE, "..", "input", "chi5_lattice.dat"), usecols=(0, 1, 2))
    fig, ax = plt.subplots(1, 2, figsize=figsize, layout="constrained")
    T = np.linspace(100., 400., 301)
    v = line_of(param, None, 3, 1e-3, T)
    ax[0].plot(T, v[:, N5]/3e-3, color=COLORS[0], lw=2, label=labels["fit"])
    ax[0].errorbar(d[:, 0], 3*d[:, 1], 3*d[:, 2], fmt="o", color="k", ms=5, lw=1.3, label=labels["lattice"])
    ax[0].axhline(1, color="0.4", ls="--", lw=1.6, label=labels["ideal"])
    ax[0].set_ylim(-0.15, 1.15)
    ax[0].set_ylabel(r"$\chi_5/(3T^2)$", loc="top")
    ax[0].legend(frameon=False, loc="upper left", bbox_to_anchor=(0, 0.88))

    ratio, grid = np.linspace(0.002, mu5_max, 400), np.arange(120., 401., 4.)
    points = np.array([[t, 0, 0, x*t] for t in grid for x in ratio])
    for p, ls in ((param, "-"), (param_ideal, "--")):
        w = evaluate(p, None, points).reshape(len(grid), len(ratio), -1)
        y = w[:, :, N5]/w[:, :, S]
        for i, target in enumerate(n5_over_s):
            mu = np.array([np.interp(target, y[j], ratio)*t if target < y[j, -1] else np.nan for j, t in enumerate(grid)])
            ax[1].plot(grid, mu, color=COLORS[i], ls=ls, lw=2, label=r"$n_5/s$ = %s" % num(target) if ls == "-" else None)
    ax[1].plot(T, mu5_max*T, color="0.55", lw=1.2, ls="-.")
    ax[1].set_ylim(0, 850)
    ax[1].set_ylabel(r"$\mu_5$ (MeV)", loc="top")
    h, _ = ax[1].get_legend_handles_labels()
    h += [Line2D([], [], color="0.3", lw=2, label=labels["fit5"]), Line2D([], [], color="0.3", lw=2, ls="--", label=labels["ideal"]),
          Line2D([], [], color="0.55", lw=1.2, ls="-.", label=labels["outside"])]
    ax[1].legend(handles=h, frameon=False, loc="upper left")
    for a, t in zip(ax, labels["titles5"]):
        a.set_xlim(100, 400)
        a.set_xlabel("$T$ (MeV)", loc="right")
        a.set_title(t, loc="left")
    return fig


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    matplotlib.use("Agg")
    param, table, out = sys.argv[1:]
    os.makedirs(out, exist_ok=True)
    plt.rcParams.update({"font.size": 11, "axes.titlesize": 12, "savefig.dpi": 200})
    fig, worst = densities(param, table)
    fig.savefig(os.path.join(out, "n_over_T3.png"))
    print("Largest difference between the inverted table and the exact values, in MeV:")
    for (name, r), (dT, dmu) in worst.items():
        print("  mu_%s/T = %.1f: T %.3f, mu_%s %.3f" % (name, r, dT, name, dmu))
    with open(param) as f:
        lines = f.read().split("\n")
    with tempfile.NamedTemporaryFile("w", suffix=".cfg", delete=False) as f:
        f.write("\n".join("chi5 = ideal" if s.split("=")[0].strip() == "chi5" else s for s in lines))
    axial(param, f.name).savefig(os.path.join(out, "chi5.png"))
    os.remove(f.name)
