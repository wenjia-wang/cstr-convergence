"""Reduced equimolar Williamson primary network (SI S6 and S7)."""
from math import exp, log1p
from .core import nth_order_pfr, nth_order_cstr

# A_O, E_O (J/mol), A_C, E_C (J/mol)
PARAMETERS = {"acetonitrile": (4.43e4,36200.,2.71e4,43800.),
              "methanol": (1.01e10,75000.,1.16e8,66000.)}

def williamson_metrics(temperature=298., solvent="acetonitrile", da=5., n=None):
    """Fixed Da=(kO+kC)*C0*tau; n=None denotes plug flow."""
    if temperature <= 0 or da < 0:
        raise ValueError("Require positive absolute temperature and nonnegative Da")
    ao,eo,ac,ec=PARAMETERS[solvent]
    ratio=ao/ac*exp((ec-eo)/(8.31446261815324*temperature))
    selectivity=ratio/(1+ratio)
    x=nth_order_pfr(da,2.) if n is None else nth_order_cstr(da,2.,n)
    return dict(conversion=x, selectivity=selectivity, yield_o=x*selectivity,
                yield_c=x*(1-selectivity), ratio=ratio)

def williamson_phi(da=5., objective="conversion"):
    """Normalized leading loss at fixed Da (Da>0)."""
    if da <= 0:
        raise ValueError("Require Da>0 for positive conversion/yield")
    if objective=="selectivity":
        return 0.
    if objective in ("conversion","yield_o"):
        return log1p(da)/(1+da)
    raise ValueError("Unknown objective")

def williamson_stage_requirement(da=5., objective="conversion", retention=.95,
                                 max_stages=1000):
    if not 0<retention<=1 or da<=0 or max_stages<1:
        raise ValueError("Invalid retention, Da or stage cap")
    if objective=="selectivity":
        return 1
    if objective not in ("conversion","yield_o"):
        raise ValueError("Unknown objective")
    ref=nth_order_pfr(da,2.)
    for n in range(1,max_stages+1):
        if nth_order_cstr(da,2.,n)>=retention*ref:
            return n
    return None
