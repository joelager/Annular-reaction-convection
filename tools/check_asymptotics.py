"""Asymptotic consistency check of Heaton Table 2 at small xbar.

For uniform wall flux, as xbar -> 0 the wall excess dominates the bulk excess
(theta_w ~ sqrt(xbar), theta_m ~ xbar), so Nu = 1/(theta_w - theta_m) must grow
like xbar**(-1/2):  Nu(0.001)/Nu(0.0001) ~ sqrt(10) ~ 3.16.
Print Heaton's Nu rows and the implied local slope index p in Nu ~ xbar**(-p).
"""
import math

from annular_cvd.reference.heaton_tables import TABLE_2, X_ROWS

for pr in (0.01, 0.7, 10.0):
    ref = TABLE_2[(0.5, "i", pr)]
    nu = ref["Nu"]
    print(f"\n=== Heaton r*=0.5 inner, Pr={pr} ===")
    print("    xbar      Nu      p (Nu ~ xbar^-p)")
    for i in range(len(X_ROWS) - 1):
        if nu[i] is None or nu[i + 1] is None:
            continue
        p = math.log(nu[i + 1] / nu[i]) / math.log(X_ROWS[i + 1] / X_ROWS[i])
        print(f"  {X_ROWS[i]:8.4f} {nu[i]:8.2f}   {p:6.3f}")
