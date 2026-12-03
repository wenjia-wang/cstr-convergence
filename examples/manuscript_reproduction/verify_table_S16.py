from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq,minimize_scalar
from math import sqrt
rows=[]
alpha=30.2348; beta=.140586; gamma_per_molar=210.419
for C in [.033,.176,.340]:
 g=gamma_per_molar*C
 def field(y):
  x,i,f=y; r=np.array([-x,x-alpha*i-g*i*f,alpha*i-beta*f-g*i*f]); A=np.array([[-1,0,0],[1,-alpha-g*f,-g*i],[0,alpha-g*f,-beta-g*i]]);return r,A
 def H(a,b):
  c=-g*(a[1]*b[2]+a[2]*b[1]);return np.array([0,c,c])
 def rhs(t,z):
  y,u,v=z[:3],z[3:6],z[6:9];r,A=field(y);Ar=A@r
  return np.r_[r,A@u+Ar/2,A@v+H(u,u)/2+(H(u,r)+A@(A@u))/2+A@Ar/3+H(r,r)/12]
 z0=np.r_[1.,np.zeros(8)]
 sol=solve_ivp(rhs,(0,5),z0,rtol=2e-13,atol=2e-15,method='DOP853',dense_output=True)
 da=brentq(lambda s:field(sol.sol(s)[:3])[0][2],.1,5,xtol=1e-13)
 y,u,v=sol.sol(da).reshape(3,3);r,A=field(y);Y=y[2];j1=da*u[2];j2=da**2*v[2];j1p=u[2]+da*(A@u+.5*A@r)[2];j0pp=(A@r)[2];phi=-j1/Y;psi=-(j2-j1p*j1p/(2*j0pp))/Y
 def cstr(d,N):
  h=d/N; a=1+h*alpha; e=1+h*beta; D=h*g;x,i,f=1.,0.,0.
  for _ in range(N):
   x=x/(1+h); B=i+h*x; b=e*a+D*B-f*D; c=f*a+h*alpha*B; f=2*c/(b+sqrt(b*b+4*e*D*c));i=B/(a+D*f)
  return f
 print(C,'Da',da,'phi',phi,'psi',psi)
 for n in (500,1000,2000,4000):
  m=minimize_scalar(lambda d:-cstr(d,n),bounds=(.05,20),method='bounded',options={'xatol':2e-9}); eps=(Y+m.fun)/Y; phi_hat=n*eps; psi_hat=n*n*(eps-phi/n);print(n, phi_hat,psi_hat);rows.append([C,da,n,phi,psi,phi_hat,psi_hat,abs((psi_hat-psi)/psi)*100])
  if n==4000: assert abs((psi_hat-psi)/psi)<.006
with (Path(__file__).resolve().parent / "table_S16_verification.csv").open("w",newline="") as f:
 w=csv.writer(f);w.writerow(["C_M","Da_star","N","Phi_direct","Psi_direct","Phi_hat","Psi_hat","Psi_relative_deviation_pct"]);w.writerows(rows)
