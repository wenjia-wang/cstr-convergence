"""Print reproducible Preprint V3 metrics for SI Tables S1, S3, S7, S11-S14."""
from cstr_convergence import (
    XyloseModel, reaction_contributions, optimized_staging_coefficients,
    optimized_series, optimized_phi_series, optimized_psi_series,
    optimized_minimum_stages, williamson_metrics, williamson_phi,
    williamson_stage_requirement, second_order_stage_estimate,
)
def main():
    print("Consecutive: theta, Da*, Y*, Phi, Psi, N90, N95, N99")
    for theta in (.001,.01,.1,.3,1.,1/.3,10.,100.,1000.):
        print(theta,*optimized_series(1.,theta),optimized_phi_series(1.,theta),
              optimized_psi_series(1.,theta),
              *(optimized_minimum_stages(1.,theta,p) for p in (.9,.95,.99)))
    print("Benzyl: T, tau*, Phi, Psi, N90, N95, N99")
    for t,k1,k2 in [(60,.06,.002),(80,.5,.003),(100,2.33,.59),(120,3.88,3.42)]:
        print(t,optimized_series(k1,k2)[0],optimized_phi_series(k1,k2),
              optimized_psi_series(k1,k2),
              *(optimized_minimum_stages(k1,k2,p) for p in (.9,.95,.99)))
    print("Williamson: architecture, metrics")
    for n in (1,2,4,10,None):
        print(n,williamson_metrics(n=n))
    for obj in ("conversion","yield_o","selectivity"):
        print(obj,williamson_phi(objective=obj),
              *(williamson_stage_requirement(objective=obj,retention=p) for p in (.9,.95,.99)))
    m=XyloseModel()
    print("Xylose: concentration, reaction contributions, direct coefficients, exact stages")
    for c in (.033,.176,.340):
        print(c,reaction_contributions(m,c))
        coeff=optimized_staging_coefficients(m,c)
        print(coeff)
        print("exact",*(m.stage_requirement(c,p) for p in (.9,.95,.99)),
              "second order",*(second_order_stage_estimate(coeff,p) for p in (.9,.95,.99)))
if __name__=="__main__":
    main()
