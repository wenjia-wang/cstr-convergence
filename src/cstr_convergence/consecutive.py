"""Objective-specific, optimized finite-CSTR staging for first-order A -> B -> C."""
import numpy as np
from .core import series_pfr, series_cstr_exact, _stages

def optimized_series(k1,k2,n=None):
    """Exact interior optimum for positive first-order rate constants."""
    if not np.isfinite([k1,k2]).all() or min(k1,k2)<=0:
        raise ValueError('k1,k2 must be positive and finite')
    lo,hi=min(k1,k2),max(k1,k2)
    q=np.log1p((hi-lo)/lo)
    if n is None:
        t=1/lo if q==0 else q/(hi-lo)
        y=series_pfr(k1*t,k2*t)[1]
    else:
        _stages(n)
        t=1/lo if q==0 else n*np.expm1(q/(n+1))*np.exp(-q/(n+1))/np.expm1(q*n/(n+1))/lo
        y=series_cstr_exact(k1*t,k2*t,n)[1]
    return float(t),float(y)

def optimized_phi_series(k1,k2):
    t,_=optimized_series(k1,k2)
    return float(0.5*(k1*t)*(k2*t))

def optimized_psi_series(k1,k2):
    """Second-order normalized optimized loss (SI S5)."""
    t,_=optimized_series(k1,k2)
    a,b=k1*t,k2*t
    ab=a*b
    return float(ab*((a+b)/6-0.5)-ab**2/8)

def optimized_minimum_stages(k1,k2,retention=0.95,max_stages=1000):
    if not 0<retention<=1: raise ValueError('retention outside (0,1]')
    _stages(max_stages)
    _,ref=optimized_series(k1,k2)
    for n in range(1,max_stages+1):
        if optimized_series(k1,k2,n)[1]>=retention*ref: return n
    return None
