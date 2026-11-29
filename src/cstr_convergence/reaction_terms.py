"""Reaction-wise leading loss for the four-reaction xylose network (SI S8)."""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

@dataclass(frozen=True)
class ReactionContributions:
    da_star: float
    yield_star: float
    phi_terms: tuple
    phi4_pre: float
    phi4_post: float
    peak_fraction: float
    q42_out: float
    q43_out: float

    @property
    def phi(self):
        return sum(self.phi_terms)

def reaction_contributions(model, concentration):
    """Decompose J f by reaction Jacobian, propagating all sources to the outlet."""
    da, yopt = model.optimum(concentration)
    g = model.gamma_per_molar * concentration
    a, b = model.alpha, model.beta
    p = solve_ivp(lambda t,y: model.rates(y,concentration), (0,da),
                  [1.,0.,0.], method='DOP853', rtol=1e-11, atol=1e-13,
                  dense_output=True)
    if not p.success:
        raise RuntimeError(p.message)
    def r4(t):
        _,i,f=p.sol(t)
        return g*i*f
    peak = minimize_scalar(lambda t:-r4(t),bounds=(0,da),method='bounded',
                           options={'xatol':1e-12}).x if g else 0.
    stoich=np.array([[-1,0,0,0],[1,-1,0,-1],[0,1,-1,-1]],float)
    def rhs(t,z,pre):
        y=p.sol(t)
        _,i,f=y
        rate=model.rates(y,concentration)
        jac=model.jacobian(y,concentration)
        gradients=np.array([[1,0,0],[0,a,0],[0,0,b],[0,g*f,g*i]])
        sources=0.5*da*stoich*(gradients@rate)
        split=sources[:,3] if pre else np.zeros(3)
        return (jac@z.reshape(3,5)+np.column_stack((sources,split))).ravel()
    z=np.zeros(15)
    for lo,hi,pre in [(0,peak,True),(peak,da,False)]:
        if hi>lo:
            s=solve_ivp(lambda t,z:rhs(t,z,pre),(lo,hi),z,method='DOP853',
                        rtol=1e-11,atol=1e-13)
            if not s.success:
                raise RuntimeError(s.message)
            z=s.y[:,-1]
    terms=-z.reshape(3,5)[2]/yopt
    _,i,f=p.sol(da)
    return ReactionContributions(da,yopt,tuple(map(float,terms[:4])),float(terms[4]),
        float(terms[3]-terms[4]),float(peak/da),float(g*f/a),float(g*i/b))
