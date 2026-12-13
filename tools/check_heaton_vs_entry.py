"""Is Heaton Table 2 Nu_ii the thermal-entry (developed-velocity) value?

Compares Heaton Table 2 (r* = 0.5, inner heated) against the Lundberg 4th-kind
inner (4i) analytical solution, which is the parabolic-entry limit (Pr -> inf
in the simultaneous problem, i.e. velocity fully developed at the step).
"""
import numpy as np

from annular_cvd.analytical.lundberg import LundbergAnalytical
from annular_cvd.parameters import AnnulusParameters
from annular_cvd.reference.heaton_tables import TABLE_2, X_ROWS

x = np.array([1e-3, 2.5e-3, 5e-3, 1e-2, 2.5e-2, 5e-2, 1e-1, 2.5e-1])
par = AnnulusParameters(r_star=0.5, Re=100.0, Pr=0.7)
ana = LundbergAnalytical(par.r_star, kind="4i")
out = ana.evaluate(x)
ref = TABLE_2[(0.5, "i", 0.7)]

print("xbar      Nu_Lundberg4i   Nu_HeatonT2(Pr=.7)   rel diff")
rows = X_ROWS
for xb, nu_ana in zip(x, out["Nu_i"]):
    i = int(np.argmin(np.abs(np.array(rows) - xb)))
    n = ref["Nu"][i]
    if n is None:
        print(f"{xb:8.4g} {nu_ana:14.3f}           -")
        continue
    rel = (nu_ana - n) / n
    print(f"{xb:8.4g} {nu_ana:14.3f} {n:16.3f} {rel:12.1%}")
