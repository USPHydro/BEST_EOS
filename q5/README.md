# EoS_Q5: equation of state with electric and axial charge

Extends the BEST equation of state in (T, mu_B) to (T, mu_B, mu_Q, mu_5), and inverts it to
(e, n_B, n_Q, n_5), the variables of the hydrodynamic code. PRAIA (branch `PRAIA_Q5`) reads the
inverted table with `eos = 3`.

## Use

From the root of the repository:

```
make                                                # the BEST code, ./EoS
./EoS -R0:600 -LH param_file.cfg                    # writes CROSSOVER_T155/ (add F for the smoothed lattice pressure)
make -C q5                                          # this code, ./EoS_Q5
./EoS_Q5 q5/param_q5.cfg table EOS_Q5.bin           # table for PRAIA: 68 MB, 50 s with 2 cores
./EoS_Q5 q5/param_q5.cfg check EOS_Q5.bin           # tests, must end with OK
python3 q5/plots.py q5/param_q5.cfg EOS_Q5.bin figures
```

`param_file.cfg` needs the absolute path of the hadron gas files. `-R0:600` is needed to reach mu_B = 600 MeV:
without it the BEST code stops at 450 MeV. The folder of the BEST output and all other options are in
`q5/param_q5.cfg`.

Other commands:

- `./EoS_Q5 <param> eval <points> <out> [table]` evaluates p, e, s, n_B, n_Q, n_S, n_5 and c_s^2 at the points
  `T mu_B mu_Q mu_5` (MeV, one per line). It also inverts each point, with Newton's method and with the table.
  The first line of the output names the columns.
- `./EoS_Q5 <param> table2d <folder>` writes `EOS_1.dat` to `EOS_7.dat` in (e, n_B), the format of PRAIA with
  `eos = 2`. It replaces `utilities/mapEOS_TmuB_to_enB_test.py` and takes 6 s with 2 cores.

## Physics

One pressure, from which every density and susceptibility is an analytic derivative:

```
p = p_base(T, b) + dp(T, mu_B, mu_Q, mu_S) + p_5(T, mu_B, mu_Q, mu_S, mu_5)
```

1. **p_base** is `Press.dat` of the BEST code (lattice QCD merged with the hadron gas), as a cubic spline.
   At mu_Q = mu_5 = 0 the result is the BEST equation of state.
2. **b** = mu_B + mu_Q/2 + rho(T) (mu_S + mu_Q/2). Since Q = I_3 + (B + S)/2, part of the baryon number couples to
   mu_Q. rho = chi_BS/chi_B is the strangeness per unit of baryon number. The rest of the fourth-order expansion of
   lattice QCD in the three charges (arXiv:1902.06723, coefficients in `input/Coefficients_BQS.dat`) goes in **dp**.
   Below 130 MeV the terms with baryon number follow the hadron gas, because the fits lose their precision there.
3. **p_5** = R(T) [ (3/2) T^2 mu_5^2 + (3/(2 pi^2)) sum_f mu_f^2 mu_5^2 + (3/(4 pi^2)) mu_5^4 ], with
   mu_f = mu_B/3 + q_f mu_Q (- mu_S for the strange quark). The bracket is the pressure of massless u, d and s quarks,
   and R = chi_5/(3 T^2) is the axial susceptibility of lattice QCD over the massless one (arXiv:2405.09484, points in
   `input/chi5_lattice.dat`). `chi5 = ideal` sets R = 1.

n_5 = n_R - n_L is summed over u, d and s. `strangeness_neutral` chooses between mu_S = 0 and n_S = 0.

What this is not:

- The lattice has chi_5 only. That the mu_f^2 mu_5^2 and mu_5^4 terms have the same R(T) is an assumption.
- chi_5 has no continuum limit (N_t = 6 and 8).
- n_5 is not conserved in QCD. The equation of state gives p for the n_5 that is there; the loss of n_5 belongs to
  the equation of motion.

## Inversion

p/T is convex in (1/T, mu_X/T), so the inversion is the minimum of a convex function. Newton's method with a line
search finds it from mu = 0 in a few microseconds. No scan in mu is needed, with or without the critical point.

There is one exception. For T below 150 MeV and mu_B above 420 MeV (500 MeV with `-F`), the merging of the lattice
with the hadron gas makes the pressure unstable, and another solution can exist beyond that region. A state is accepted only if
stable states connect it to mu = 0 at the same energy density.

Some densities do not fit in the domain (mu_B <= 600 MeV, mu_Q <= 1.5 T, mu_5 <= 1.8 T, positive susceptibilities).
There the state is that of reduced densities. n_5 is reduced first, down to the largest value that fits, and n_B and n_Q
are reduced, by the same factor, only if they do not fit with n_5 = 0. An n_5 that does not fit then leaves the response to
n_B and n_Q as it is, which matters in the cold fluid: below 100 MeV chi_5 is so small that almost no n_5 fits. The table
stores the two factors, `fit_BQ` and `fit_5`, so that PRAIA can count these points. In the table, 48 % of the points are of
this kind: the corners, where the three densities are large together.

## Table

`table_q5.h` writes, reads and interpolates the table, and is the same file in PRAIA. A text header is followed by
float32 values on the grid [ln e][t_B][t_Q][t_5], with t_X = n_X/(e^{3/4} Y_X(e)): the position in the table is
computed, not searched. The columns are p/e, T/e^{1/4}, c_s^2, mu_X/e^{1/4} and the two factors above. The derivatives
of p, T and mu are those of the interpolation, so they are consistent with the interpolated p, T and mu.

With one point in n_Q or n_5 (`table_nQ = 1`, `table_n5 = 1`) that charge is left out of the equation of state.

## Changes in the BEST code

Only in `src/EOS.c`: the merging with the hadron gas was cut at |tanh argument| = 4.5, which leaves a step of 1.2e-4
in the weight and isolated points with c_s^2 outside of [0, 1]. The cut is now at 12 (`MERGE_CUT`). The pressure
changes by less than 1e-3 and n_B by less than 1.5 %, at isolated points.
