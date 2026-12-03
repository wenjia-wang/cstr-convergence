"""Independent calculation: direct-loss coefficient scan and exact finite-stage margins."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
from math import sqrt
from pathlib import Path
import csv
ALPHA=30.2348; BETA=.140586; GAMMA=210.419

def pfr(c,b=BETA,gmult=1.):
    g=GAMMA*c*gmult
    def rhs(t,z):
        x,i,f=z[:3]; R=np.array([-x,x-ALPHA*i-g*i*f,ALPHA*i-b*f-g*i*f]); A=np.array([[-1,0,0],[1,-ALPHA-g*f,-g*i],[0,ALPHA-g*f,-b-g*i]])
        return np.r_[R,A@z[3:]+.5*A@R]
    sol=solve_ivp(rhs,(0,10),[1.,0,0,0,0,0],method='DOP853',rtol=2e-11,atol=2e-13,dense_output=True)
    da=brentq(lambda t:rhs(t,sol.sol(t))[2],.05,10,xtol=1e-12)
    z=sol.sol(da); return da,z[2],-da*z[5]/z[2],g*z[1]/b

def cstr(c,N,da,b=BETA,gmult=1.):
    g=GAMMA*c*gmult; h=da/N; a=1+h*ALPHA; e=1+h*b; D=h*g; x,i,f=1.,0.,0.
    for _ in range(N):
        x/=1+h; B=i+h*x; q=e*a+D*B-f*D; z=f*a+h*ALPHA*B
        f=2*z/(q+sqrt(q*q+4*e*D*z)); i=B/(a+D*f)
    return f

def retention(c,N=10,gmult=1.):
    ref=pfr(c,gmult=gmult)[1]; fit=minimize_scalar(lambda t:-cstr(c,N,t,gmult=gmult),bounds=(.05,20),method='bounded',options={'xatol':2e-9}); return -fit.fun/ref

def main():
    rows=[]
    for m in [.25,.5,1,2,4]:
        b=BETA*m; opt=minimize_scalar(lambda c:-pfr(c,b)[2],bounds=(.001,1.5),method='bounded',options={'xatol':1e-8}); c=opt.x; da,y,phi,q=pfr(c,b); rows.append([m,b,c,da,y,phi,q]); print('beta',rows[-1],flush=True)
    roots=[brentq(lambda c:retention(c)-.95,.033,.176),brentq(lambda c:retention(c)-.95,.176,.34)]
    gm=brentq(lambda m:retention(.0769,gmult=m)-.95,.7,1.3)
    opt=minimize_scalar(retention,bounds=roots,method='bounded',options={'xatol':1e-10})
    print('roots',roots,'gamma multiplier',gm,'percent decrease',(1-gm)*100,'retention at 0.945',retention(.0769,gmult=.945),'minimum',opt.x,opt.fun,flush=True)
    base=Path(__file__).parent
    with (base/'table_S14_beta_scan.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['beta_multiplier','beta','C_at_Phi_max_M','Da_star','Y_PFR_star','Phi_max','q43_out_at_Phi_max']);w.writerows(rows)
    with (base/'ten_stage_boundaries.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['quantity','value']);w.writerows([['lower_C_M',roots[0]],['upper_C_M',roots[1]],['gamma_multiplier_at_boundary',gm],['decrease_pct',100*(1-gm)],['retention_at_multiplier_0.945',retention(.0769,gmult=.945)],['C_at_minimum_retention',opt.x],['minimum_retention',opt.fun]])
if __name__=='__main__':main()
