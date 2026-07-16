#!/usr/bin/env python
"""Leaver reference grid: omega_R, omega_I for the n=2,l=m=1 scalar bound state
over (alpha, a). These are the benchmark targets for the Project 1.2-A NR sweep.
Also flags which points are superradiant (omega_R < m Omega_H) and whether the
cloud peak 2*a0 = 2/alpha^2 fits inside an L=128 (half=64 M) box."""
import leaver

spins = [0.7, 0.9, 0.99]
alphas = [0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]

print(f"{'a':>5} {'alpha':>6} {'omega_R':>11} {'omega_I':>12} {'m*Om_H':>7} "
      f"{'SR?':>4} {'2a0[M]':>7} {'fitsL128?':>9}")
rows = []
for a in spins:
    OmH = a / (2 * (1 + (1 - a*a)**0.5))
    for al in alphas:
        w = leaver.solve(al, a)
        two_a0 = 2.0 / al**2
        sr = "yes" if w.real < OmH else "no"
        fits = "yes" if two_a0 < 60 else "NO"
        print(f"{a:>5} {al:>6.2f} {w.real:>11.6f} {w.imag:>12.3e} "
              f"{OmH:>7.4f} {sr:>4} {two_a0:>7.1f} {fits:>9}")
        rows.append((a, al, w.real, w.imag))
    print()

# save CSV
with open("reference_grid.csv", "w") as f:
    f.write("a,alpha,omega_R,omega_I\n")
    for r in rows:
        f.write(f"{r[0]},{r[1]},{r[2]:.8e},{r[3]:.8e}\n")
print("wrote reference_grid.csv")
