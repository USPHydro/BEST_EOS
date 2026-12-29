#!/usr/bin/env python3
# Copyright Chun Shen @ 2018
# Updated to replace deprecated scipy.interpolate.interp2d with
# scipy.interpolate.RegularGridInterpolator (SciPy >= 1.14)
#
# Adapted to the QvdW-HRG + EMD holography EoS (Zenodo 10.5281/zenodo.20823256,
# HRG+Holo-CP1000_eos_thermodynamics-T0to600d1_B0to1000d1.csv).
# Reads the .csv directly (no BEST-format .dat files needed) and writes the
# same BEST_eos_*_{i}.dat tables as the original script.
#
# Usage:
#   python3 mapEOS_TmuB_to_enB_testHOLO.py  table.csv  output_folder  [--teste]
#   --teste: tiny (e, nB) grids, to check that everything runs before the full job
#
# Input table (no header, space separated, MeV units), grid T = 0..600 MeV and
# mu_B = 0..1000 MeV in 1 MeV steps, T slow and mu_B fast:
#   0 T  1 mu_B  2 n_B [MeV^3]  3 e [MeV^4]  4 P [MeV^4]  5 s [MeV^3]
#   6 chi2_B [MeV^2]  7 dn_B/dT  8 ds/dT  9 c_s^2
#
# Differences from the BEST version (search for "HOLO" below):
#  1. T grid 0..0.600 GeV, mu_B grid 0..1.000 GeV, read from the table itself.
#  2. The T search runs from T_SEARCH_MIN = 0.030 GeV (as in BEST) to the
#     table's T_max = 0.600 GeV (BEST: 0.800). Below ~25 MeV and mu_B > ~900 MeV
#     the table has the nuclear liquid-gas transition, where e(T) at fixed mu_B
#     is not monotonic, so the bisection in T is not reliable there.
#  3. The table only reaches e = 214.7 GeV/fm^3 at mu_B = 0 (T = 600 MeV), so
#     the last e table stops at 210 GeV/fm^3 instead of 650.
#  4. No correlation length in this EoS: corrLength is 0 everywhere.
#  5. n_B is set to exactly 0 at mu_B = 0 (the table has ~1e-18 noise there).
#  6. Every point flagged valid is checked: the (T, mu_B) found must give back
#     the requested e and n_B within CHECK_TOL, otherwise valid = 0. In the
#     original, a point with e above the table's reach could come out valid.

from numpy import *
# NumPy >= 2 exports max/min/abs in "import *", which shadows the builtins used
# below (max(T, 1e-12) then fails); take the builtins back.
from builtins import max, min, abs
import sys
from os import path, makedirs
from scipy.interpolate import RegularGridInterpolator
import multiprocessing as mp

g1 = 2.*(3.*3.-1) + 7.*3.*2.5/2.
pi = 3.14159265358979323846264338327950288419716939937510

args = [a for a in sys.argv[1:] if not a.startswith("--")]
QUICK_TEST = "--teste" in sys.argv
if len(args) < 2:
    print("Usage: python3 mapEOS_TmuB_to_enB_testHOLO.py table.csv output_folder [--teste]")
    exit(1)
EOS_table_file, EOS_table_folder = args[0], args[1]
makedirs(EOS_table_folder, exist_ok=True)

ACCURACY = 1e-6
MAXITER  = 100
hbarC    = 0.19733          # GeV fm
N_PROC   = 70               # processes for multiprocessing.Pool
T_SEARCH_MIN = 0.030        # GeV  (HOLO 2)
CHECK_TOL    = 1e-3         # relative tolerance of the e, n_B check (HOLO 6)

print(EOS_table_file)

# ------------------------------------------------------------------
# HOLO 1: read the table, physical units as in the original script
# ------------------------------------------------------------------
data = loadtxt(EOS_table_file)
T   = unique(data[:, 0])/1000.          # GeV
muB = unique(data[:, 1])/1000.          # GeV
n_T, n_muB = len(T), len(muB)
assert n_T*n_muB == data.shape[0], "the table is not a full (T, mu_B) grid"
# rows: T slow, mu_B fast -> reshape(n_T, n_muB)
data = data.reshape(n_T, n_muB, data.shape[1])
assert allclose(data[:, 0, 0]/1000., T) and allclose(data[0, :, 1]/1000., muB)

GeV3_fm3 = 1.e9*hbarC**3.                               # MeV^3 -> fm^-3
ed_table   = data[:, :, 3]/(1.e12*hbarC**3.)            # GeV/fm^3
nB_table   = data[:, :, 2]/GeV3_fm3                     # 1/fm^3
P_table    = data[:, :, 4]/(1.e12*hbarC**3.)            # GeV/fm^3
s_table    = data[:, :, 5]/GeV3_fm3                     # 1/fm^3
Chi2_table = data[:, :, 6]/(1.e6*hbarC**3.)             # 1/(GeV*fm^3)
Cs2_table  = data[:, :, 9].copy()
CorrLength_table = zeros((n_T, n_muB))                  # HOLO 4: no xi, fm
nB_table[:, 0] = 0.0                                    # HOLO 5
del data

T_SEARCH_MAX = T[-1]                                    # HOLO 2: 0.600 GeV

print("grid: T %.3f..%.3f GeV (%d), muB %.3f..%.3f GeV (%d)"
      % (T[0], T[-1], n_T, muB[0], muB[-1], n_muB))
print("e_min = %.5e GeV/fm^3, e_max = %.5e GeV/fm^3"
        % (ed_table.min(), ed_table.max()))
print("nB_min = %.5e 1/fm^3, nB_max = %.5e 1/fm^3"
        % (nB_table.min(), nB_table.max()))
print("e reached at T_max: %.4g GeV/fm^3 (muB = 0) .. %.4g GeV/fm^3 (muB_max)"
      % (ed_table[-1, 0], ed_table[-1, -1]))
neg_cs2 = (Cs2_table < 0) & (T[:, None] >= T_SEARCH_MIN)
if neg_cs2.any():
    print("note: cs2 < 0 at %d grid points inside the search range (left as they are)"
          % neg_cs2.sum())

# NOTE:
# RegularGridInterpolator expects the `values` array shaped in the
# same order as the grid tuple. We want the grid to be (muB, T) so
# `values` must have shape (len(muB), len(T)). Current tables are
# shaped (n_T, n_muB) -> (len(T), len(muB)) so we take the transpose.

p_interp    = RegularGridInterpolator((muB, T), P_table.T,  method='linear', bounds_error=False, fill_value=None)
e_interp    = RegularGridInterpolator((muB, T), ed_table.T, method='linear', bounds_error=False, fill_value=None)
nB_interp   = RegularGridInterpolator((muB, T), nB_table.T, method='linear', bounds_error=False, fill_value=None)
cs2_interp  = RegularGridInterpolator((muB, T), Cs2_table.T, method='linear', bounds_error=False, fill_value=None)
corr_interp = RegularGridInterpolator((muB, T), CorrLength_table.T, method='linear', bounds_error=False, fill_value=None)
chi2_interp = RegularGridInterpolator((muB, T), Chi2_table.T, method='linear', bounds_error=False, fill_value=None)
s_interp    = RegularGridInterpolator((muB, T), s_table.T, method='linear', bounds_error=False, fill_value=None)

# wrapper functions to mimic old interp2d call signature f(x,y)
def f_p(muB_val, T_val):
    return p_interp([[muB_val, T_val]])[0]

def f_e(muB_val, T_val):
    return e_interp([[muB_val, T_val]])[0]

def f_nB(muB_val, T_val):
    return nB_interp([[muB_val, T_val]])[0]

def f_cs2(muB_val, T_val):
    return cs2_interp([[muB_val, T_val]])[0]

def f_corr(muB_val, T_val):
    return corr_interp([[muB_val, T_val]])[0]

def f_chi2(muB_val, T_val):
    return chi2_interp([[muB_val, T_val]])[0]

def f_s(muB_val, T_val):
    return s_interp([[muB_val, T_val]])[0]


def smoothstep01(x):
    x = min(max(x, 0.0), 1.0)
    return x*x*x*(10.0 - 15.0*x + 6.0*x*x)

def safe_s(e, p, muB, nB, T):
    s_val = (e + p - muB*nB)/max(T, 1e-12)
    if not isfinite(s_val) or s_val < 0.0:
        return 0.0
    return s_val

def eval_at(muB_val, T_val, ed_local=None, nB_local=None):
    P_local     = f_p(muB_val, T_val)
    cs2_local   = f_cs2(muB_val, T_val)
    corrL_local = f_corr(muB_val, T_val)
    chi2_local  = f_chi2(muB_val, T_val)

    if ed_local is not None and nB_local is not None:
        s_local = safe_s(ed_local, P_local, muB_val, nB_local, T_val)
    else:
        s_local = f_s(muB_val, T_val)

    return P_local, T_val, muB_val, cs2_local, corrL_local, chi2_local, s_local

def binary_search_1d(ed_local, muB_local):
    T_low = T_SEARCH_MIN                                # HOLO 2
    T_high = T_SEARCH_MAX                               # HOLO 2

    e_low = f_e(muB_local, T_low)
    e_high = f_e(muB_local, T_high)

    if not isfinite(e_low) or not isfinite(e_high):
        return T_low, False

    if ed_local <= e_low:
        return T_low, False

    if ed_local >= e_high:
        return T_high, False

    for _ in range(MAXITER):
        T_mid = 0.5*(T_low + T_high)
        e_mid = f_e(muB_local, T_mid)

        if not isfinite(e_mid):
            return T_mid, False

        if ed_local < e_mid:
            T_high = T_mid
        else:
            T_low = T_mid

        abs_err = abs(e_mid - ed_local)
        rel_err = abs_err/abs(e_mid + ed_local + 1e-15)

        if rel_err < ACCURACY or abs_err < ACCURACY*1e-2:
            return T_mid, True

    return T_mid, True

NB_TOL = 1e-12

def reproduces(ed_local, nB_local, muB_val, T_val):
    """HOLO 6: does (muB, T) give back the requested e and nB?"""
    e_chk = f_e(muB_val, T_val)
    nB_chk = f_nB(muB_val, T_val)
    ok_e = abs(e_chk - ed_local) <= CHECK_TOL*abs(ed_local) + 1e-12
    ok_n = abs(nB_chk - nB_local) <= CHECK_TOL*abs(nB_local) + 1e-10
    return bool(ok_e and ok_n)

def invert_inside_image(ed_local, nB_local):
    muB_low = 0.0
    muB_high = muB[-1]

    # Caso especial: nB = 0 deve cair em muB = 0
    if abs(nB_local) < NB_TOL:
        T0, valid_T0 = binary_search_1d(ed_local, 0.0)

        if valid_T0:
            return T0, 0.0, True, 0.0, f_nB(muB_high, binary_search_1d(ed_local, muB_high)[0])

        # se a energia nem existe na tabela em muB=0, aí sim é inválido
        return T0, 0.0, False, 0.0, 0.0

    T_low_mu, valid_low = binary_search_1d(ed_local, muB_low)
    T_high_mu, valid_high = binary_search_1d(ed_local, muB_high)

    nB_min_phys = f_nB(muB_low, T_low_mu)
    nB_max_phys = f_nB(muB_high, T_high_mu)

    # força simetria em muB=0
    if abs(nB_min_phys) < 1e-10:
        nB_min_phys = 0.0

    if nB_local < nB_min_phys:
        return T_low_mu, muB_low, False, nB_min_phys, nB_max_phys

    if nB_local > nB_max_phys:
        return T_high_mu, muB_high, False, nB_min_phys, nB_max_phys

    lo = muB_low
    hi = muB_high

    for _ in range(MAXITER):
        mid = 0.5*(lo + hi)
        T_mid, valid_T = binary_search_1d(ed_local, mid)
        nB_mid = f_nB(mid, T_mid)

        if not isfinite(nB_mid):
            return T_mid, mid, False, nB_min_phys, nB_max_phys

        if nB_local < nB_mid:
            hi = mid
        else:
            lo = mid

        abs_err = abs(nB_mid - nB_local)
        rel_err = abs_err/abs(nB_mid + nB_local + 1e-15)

        if rel_err < ACCURACY or abs_err < ACCURACY*1e-2:
            return (T_mid, mid, reproduces(ed_local, nB_local, mid, T_mid),
                    nB_min_phys, nB_max_phys)

    return (T_mid, mid, reproduces(ed_local, nB_local, mid, T_mid),
            nB_min_phys, nB_max_phys)

def eos_conformal(ed_local):
    e_safe = max(ed_local, 1e-14)

    p_conf   = e_safe/3.0
    t_conf   = (30.0*e_safe/(pi*pi*g1))**0.25
    s_conf   = (30.0*e_safe/(pi*pi*g1))**0.75 * 2.0*pi*pi*g1/45.0
    cs2_conf = 1.0/3.0

    return p_conf, t_conf, 0.0, cs2_conf, 0.0, 0.0, s_conf


def complete_outside_image(ed_local, nB_local,
                           T_edge, muB_edge,
                           nB_min_phys, nB_max_phys,
                           drhob):

    P_local     = f_p(muB_edge, T_edge)
    cs2_local   = f_cs2(muB_edge, T_edge)
    corr_local  = f_corr(muB_edge, T_edge)
    chi2_local  = f_chi2(muB_edge, T_edge)

    # mantém T e muB na borda física
    T_local   = T_edge
    muB_local = muB_edge

    # entropia consistente
    s_local = (ed_local + P_local - muB_local*nB_local)/max(T_local, 1e-12)

    if not isfinite(s_local) or s_local < 0.0:
        s_local = f_s(muB_edge, T_edge)

    return P_local, T_local, muB_local, cs2_local, corr_local, chi2_local, s_local


def invert_or_complete(ed_local, nB_local, drhob):

    T_local, muB_local, valid, nB_min_phys, nB_max_phys = \
        invert_inside_image(ed_local, nB_local)

    if valid:
        P_local, T_local, muB_local, cs2_local, corrL_local, chi2_local, s_local = \
            eval_at(muB_local, T_local, ed_local, nB_local)

        return (P_local, T_local, muB_local,
                cs2_local, corrL_local, chi2_local,
                s_local, 1.0)

    if nB_local > nB_max_phys:
        T_edge, _ = binary_search_1d(ed_local, muB[-1])
        muB_edge = muB[-1]
    else:
        T_edge, _ = binary_search_1d(ed_local, 0.0)
        muB_edge = 0.0

    P_local, T_local, muB_local, cs2_local, corrL_local, chi2_local, s_local = \
        complete_outside_image(
            ed_local, nB_local,
            T_edge, muB_edge,
            nB_min_phys, nB_max_phys,
            drhob
        )

    return (P_local, T_local, muB_local,
            cs2_local, corrL_local, chi2_local,
            s_local, 0.0)


# HOLO 3: the table reaches e = 214.7 GeV/fm^3 at muB = 0, so the last
# table stops at 210 GeV/fm^3 (BEST version: 650).
ed_bounds = [0.0, 0.0036, 0.015, 0.045, 0.455, 20.355, 80, 210.]
ne_list   = [61, 60, 61, 122, 200, 400, 400]
nB_bounds = [0.0025, 0.015, 0.045, 0.25, 3.5, 8.0, 12]
nnB_list  = [501, 301, 181, 251, 351, 251, 201]

if ed_bounds[-1] > ed_table[-1, 0]:
    print("WARNING: ed_bounds[-1] = %g is above e(T_max, muB=0) = %.4g GeV/fm^3"
          % (ed_bounds[-1], ed_table[-1, 0]))

if QUICK_TEST:
    ne_list  = [6]*len(ne_list)
    nnB_list = [6]*len(nnB_list)
    N_PROC   = 2
    print("--teste: 6 x 6 points per table")


def invert_point(args_):
    """One (e, nB) point; module level so that multiprocessing can pickle it."""
    ie, inB, ed_local, nB_local, drhob = args_
    P_local, T_local, muB_local, cs2_local, corrL_local, chi2_local, s_local, valid_flag = \
        invert_or_complete(ed_local, nB_local, drhob)
    return (ie, inB, P_local, T_local, muB_local,
            cs2_local, corrL_local, chi2_local, s_local, valid_flag)


if __name__ == "__main__":
    # generate tables
    for itable in range(len(ne_list)):
        print("Generating table {0:d} ({1:d} x {2:d})... ".format(
            itable, ne_list[itable], nnB_list[itable]))

        # generate the grid arrays
        ed_list  = linspace(ed_bounds[itable], ed_bounds[itable+1], ne_list[itable])
        de       = ed_list[1] - ed_list[0]
        nB_list  = linspace(0.0, nB_bounds[itable], nnB_list[itable])
        drhob    = nB_list[1] - nB_list[0]
        p_list   = zeros([len(ed_list), len(nB_list)])
        T_list   = zeros([len(ed_list), len(nB_list)])
        muB_list = zeros([len(ed_list), len(nB_list)])
        cs2_list = zeros([len(ed_list), len(nB_list)])
        corr_list = zeros([len(ed_list), len(nB_list)])
        chi2_list = zeros([len(ed_list), len(nB_list)])
        s_list   = zeros([len(ed_list), len(nB_list)])
        valid_list = zeros([len(ed_list), len(nB_list)])

        # calculate every points in parallel
        inputs  = [(ie, inB, ed_list[ie], nB_list[inB], drhob)
                   for ie in range(len(ed_list)) for inB in range(len(nB_list))]
        pool    = mp.Pool(processes=N_PROC)
        results = pool.map(invert_point, inputs)
        pool.close()
        pool.join()

        # fill into the tables
        for idx in range(len(results)):
            ie                = results[idx][0]
            inB               = results[idx][1]
            p_list[ie, inB]   = results[idx][2]
            T_list[ie, inB]   = results[idx][3]
            muB_list[ie, inB] = results[idx][4]
            cs2_list[ie, inB] = results[idx][5]
            corr_list[ie, inB] = results[idx][6]
            chi2_list[ie, inB] = results[idx][7]
            s_list[ie, inB]    = results[idx][8]
            valid_list[ie, inB]    = results[idx][9]

        print("   valid points: %d of %d" % (int(valid_list.sum()), valid_list.size))

        # save to files
        savetxt(EOS_table_folder+"/BEST_eos_p_{0:d}.dat".format(itable), p_list,
                fmt='%.8e', delimiter="  ",
                header="%.8e %.8e %d %.8e %.8e %d"
                        % (ed_bounds[itable], de, ne_list[itable],
                        0.0, drhob, nnB_list[itable]),
                comments='')
        savetxt(EOS_table_folder+"/BEST_eos_T_{}.dat".format(itable), T_list,
                fmt='%.8e', delimiter="  ")
        savetxt(EOS_table_folder+"/BEST_eos_muB_{}.dat".format(itable), muB_list,
                fmt='%.8e', delimiter="  ")
        savetxt(EOS_table_folder+"/BEST_eos_cs2_{}.dat".format(itable), cs2_list,
                fmt='%.8e', delimiter="  ")
        savetxt(EOS_table_folder+"/BEST_eos_corrLength_{}.dat".format(itable), corr_list,
                fmt='%.8e', delimiter="  ")
        savetxt(EOS_table_folder+"/BEST_eos_chi2_{}.dat".format(itable), chi2_list,
                fmt='%.8e', delimiter="  ")
        savetxt(EOS_table_folder+"/BEST_eos_s_{}.dat".format(itable), s_list,
            fmt='%.8e', delimiter="  ")
        savetxt(EOS_table_folder+"/BEST_eos_valid_{}.dat".format(itable),
            valid_list, fmt='%.1f', delimiter="  ")