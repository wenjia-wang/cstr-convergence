from verify_parameter_scan_and_boundaries import *
from scipy.integrate import trapezoid
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image,ImageDraw,ImageFont
out=Path(__file__).resolve().parent/'figures';out.mkdir(exist_ok=True);cols=['#800020','#002FA7','#00754A','#F37021','#D9A514','#664228']
# Main composite is 10 x 8 in at 300 dpi; the font size is defined on the
# composite itself, not on a 20-in-wide intermediate. At 6.45-in print
# width, 16-pt axis labels become 10.3 pt, 15-pt ticks become 9.7 pt,
# and 12.5-pt legends become 8.1 pt.
plt.rcParams.update({'font.size':15,'font.weight':'bold','axes.labelsize':16,'axes.labelweight':'bold','axes.linewidth':2.0,'lines.linewidth':2.5,'xtick.major.width':1.8,'ytick.major.width':1.8,'legend.frameon':False,'legend.fontsize':12.5,'axes.prop_cycle':plt.cycler(color=cols),'mathtext.default':'regular','axes.grid':False,'figure.facecolor':'white','axes.facecolor':'white','xtick.labelsize':15,'ytick.labelsize':15})
DPI=300
def panel(n,x,y,fn):
 single=n.startswith('S'); wide=n.startswith('6') or n=='4c'; size=(10,8) if single else ((10,4) if wide else (5,4))
 with plt.rc_context({'font.size':18,'axes.labelsize':18,'xtick.labelsize':17,'ytick.labelsize':17,'legend.fontsize':14,'axes.linewidth':2.3,'lines.linewidth':3} if single else {}):
  fig,a=plt.subplots(figsize=size,layout='constrained');fn(a);a.set(xlabel=x,ylabel=y);a.tick_params(length=5);
  if not single:
   # Reserve the top strip for an external panel letter.
   fig.get_layout_engine().set(rect=(0,0,1,.86 if n=='6b' else .91))
   fig.text(.015 if n=='6b' else .035,.985 if n=='6b' else .965,'('+n[-1]+')',ha='left',va='top',fontsize=17,fontweight='bold')
  fig.savefig(out/(n+'.png'),dpi=DPI,facecolor='white');plt.close(fig)
def combine(n,parts):
 ims=[Image.open(out/(p+'.png')).convert('RGB') for p in parts];W,H=ims[0].size
 if n=='fig6':
  img=Image.new('RGB',(W,2*H),'white');positions=[(0,0),(0,H)]
 else:
  img=Image.new('RGB',(2*W,2*H),'white');positions=[(0,0),(W,0),(W//2,H)]
 if n=='fig4':positions[-1]=(0,H)
 for im,pos in zip(ims,positions):img.paste(im,pos)
 img.save(out/(n+'.png'),dpi=(DPI,DPI))
def ph(t):
 if abs(t-1)<1e-8:return .5
 return t*np.log(t)**2/(2*(t-1)**2)
def ps(t):
 if abs(t-1)<1e-8:return -7/24
 l=np.log(t);return t*l*l*(4*(t-1)*(t+1)*l-3*t*l*l-12*(t-1)**2)/(24*(t-1)**4)
def y0(t):return np.exp(-t*np.log(t)/(t-1)) if abs(t-1)>1e-8 else np.exp(-1)
def yn(t,n):
 if abs(t-1)<1e-8:return (1+1/n)**(-n-1)
 a=np.exp(np.log(t)/(n+1));h=np.expm1(np.log(t)/(n+1))/(t-a);return ((1+t*h)**(-n)-(1+h)**(-n))/(1-t)
def req(t,p=.95):return next(n for n in range(1,1001) if yn(t,n)/y0(t)>=p)
t=np.logspace(-3,3,301);P=np.array([ph(x) for x in t]);Q=np.array([ps(x) for x in t]);d=np.linspace(0,4,301);N=np.array([2,3,4,5,10,20,50,100,200]);T=np.array([60,80,100,120]);k=np.array([.06,.5,2.33,3.88]);th=np.array([.002,.003,.59,3.42])/k;pt=np.array([ph(x) for x in th]);qt=np.array([ps(x) for x in th]);nt=[req(x) for x in th]
def a1(a):
 a.plot(d,d*np.exp(-d),label='PFR');
 for n in [1,2,4,10]:a.plot(d,d*(1+d/n)**(-n-1),label=f'{n} CSTR'+('s' if n>1 else ''))
 a.legend(loc='upper right',fontsize=12.5,labelspacing=.22,handlelength=1.5)
panel('1a','Damköhler number, $Da$','Intermediate yield, $Y_B$',a1)
panel('1b','Kinetic ratio, $\\theta$','$\\Phi$',lambda a:(a.semilogx(t,P),a.axhline(.5,color='black',ls='--',lw=1.5)))
panel('1c','Kinetic ratio, $\\theta$','$N_{95}$',lambda a:a.semilogx(t,[req(x) for x in t],drawstyle='steps-mid'))
def s1(a):
 a.plot(1/N,1/N,'k--',label='$1/N$')
 for x,label in zip([.01,.1,1],[r'$\theta=0.01,100$',r'$\theta=0.1,10$',r'$\theta=1$']):a.plot(1/N,[(1-yn(x,n)/y0(x))/ph(x) for n in N],marker='o',label=label)
 a.legend()
panel('S1','Normalized RTD variance, $1/N$','$\\epsilon_N/\\Phi$',s1)
def b(a,v,w):
 ispsi=np.min(v)<0
 a.semilogx(t,v,label='Analytical',color=cols[0]);a.scatter(th,w,s=58,c=cols[1],label='Benzyl' if ispsi else 'Benzyl oxidation',zorder=5)
 if ispsi:
  for x,y,z,pos in zip(th,w,T,[(.12,.045),(.0027,-.045),(.018,-.15),(6,-.278)]):a.annotate(f'{z} °C',(x,y),xytext=pos,textcoords='data',fontsize=12.5,ha='center',va='center',bbox=dict(facecolor='white',edgecolor='none',pad=.3),arrowprops=dict(arrowstyle='-',lw=.7,color='0.35'),zorder=8)
 else:
  for x,y,z,pos in zip(th,w,T,[(.18,.205),(.0035,.15),(.50,.345),(10,.48)]):a.annotate(f'{z} °C',(x,y),xytext=pos,textcoords='data',fontsize=12.5,ha='center',va='center',arrowprops=dict(arrowstyle='-',lw=.7,color='0.35'),zorder=8)
 a.legend(loc='lower left' if ispsi else 'lower center',fontsize=12.5,handlelength=1.25,labelspacing=.25)
panel('2a','Kinetic ratio, $\\theta$','$\\Phi$',lambda a:b(a,P,pt))
panel('S2','Temperature (°C)','$\\ln(k_2/k_1)$',lambda a:a.plot(T,np.log(th),'o-',color=cols[1]))
panel('2b','Temperature (°C)','Optimum PFR time (h)',lambda a:a.semilogy(T,np.log(th)/(th-1)/k,'o-',color=cols[1]))
panel('2c','Temperature (°C)','$N_{95}$',lambda a:a.plot(T,nt,'o-',color=cols[1]))
D=np.linspace(0,5.5,200);S=35.121/36.121
def X(D,n):
 c=np.ones_like(D);h=D/n
 for _ in range(n):c=2*c/(1+np.sqrt(1+4*h*c))
 return 1-c
def a3(a):
 a.plot(D,D/(1+D),label='PFR');
 for n in [1,2,4,10]:a.plot(D,X(D,n),label=f'{n} CSTR'+('s' if n>1 else ''))
 a.legend(loc='lower right',fontsize=12.5,labelspacing=.2,handlelength=1.5)
panel('3a','Residence coordinate, $Da$','Conversion, $X$',a3)
def b3(a):
 a.plot(D/(1+D),S*D/(1+D),label='$Y_O=S_O X$');
 for n,c in zip([1,2,4,10],cols[1:]):x=X(np.array([5.]),n)[0];a.scatter(x,S*x,c=c,s=100,label=f'{n} CSTR'+('s' if n>1 else ''))
 a.legend(loc='upper left',fontsize=12.5,labelspacing=.2,handlelength=1.5)
panel('3b','Conversion, $X$','O-product yield, $Y_O$',b3)
def c3(a):
 for A,B,E,F,T,l in [(4.43e4,2.71e4,36.2,43.8,np.linspace(298,323),'Acetonitrile'),(1.01e10,1.16e8,75,66,np.linspace(298,328),'Methanol')]:
  r=A/B*np.exp((F-E)*1000/(8.314462618*T));a.plot(T,100*r/(1+r),label=l)
 a.legend(loc='center right',fontsize=12.5)
panel('3c','Temperature (K)','O-selectivity (%)',c3)
cs=np.linspace(.033,.34,50);selected=[.033,.176,.34]
def terms(c):
 g=GAMMA*c;da,Y,P,q=pfr(c)
 def field(y):
  x,i,f=y;return np.array([-x,x-ALPHA*i-g*i*f,ALPHA*i-BETA*f-g*i*f]),np.array([[-1,0,0],[1,-ALPHA-g*f,-g*i],[0,ALPHA-g*f,-BETA-g*i]])
 sol=solve_ivp(lambda s,y:field(y)[0],(0,da),[1,0,0],method='DOP853',rtol=2e-10,atol=2e-12,dense_output=True);adj=solve_ivp(lambda s,l:-field(sol.sol(s))[1].T@l,(da,0),[0,0,1],method='DOP853',rtol=2e-10,atol=2e-12,dense_output=True)
 t=np.linspace(0,da,1500);y=sol.sol(t);lam=adj.sol(t);nu=np.array([[-1,1,0],[0,-1,1],[0,0,-1],[0,-1,-1]]);L=[]
 for z,l in zip(y.T,lam.T):
  r,A=field(z);x,i,f=z;der=np.array([r[0],ALPHA*r[1],BETA*r[2],g*(f*r[1]+i*r[2])]);L.append(-da/(2*Y)*(nu@l)*der)
 L=np.array(L);return P,q,g*y[2,-1]/ALPHA,trapezoid(L,t,axis=0),t/da,L*da
arr=[terms(c) for c in cs];pieces=np.array([v[3] for v in arr]);
def a4(a):
 a.plot(cs,[v[0] for v in arr],label='Full model');a.axhline(.37725,color=cols[1],ls='--',label='$\\gamma=0$');a.scatter([.176],[.596736],color=cols[2],s=100);a.legend(loc='center right',fontsize=12.5,handlelength=1.5)
panel('4a','Inlet xylose (M)','$\\Phi$',a4)
def s3(a):
 a.plot(cs,[v[2] for v in arr],label='$r_4/r_2$');a.plot(cs,[v[1] for v in arr],ls='--',label='$r_4/r_3$');a.axhline(1,color='black',ls=':',lw=1.5);a.legend(loc='upper left')
panel('S3','Inlet xylose (M)','Outlet reaction-rate ratio',s3)
def b4(a):
 for j in range(4):a.plot(cs,pieces[:,j],label=f'$\\Phi_{j+1}$',ls=['-','--','-.',':'][j])
 a.legend(loc='upper left',fontsize=12.5,ncol=2,columnspacing=.7,handlelength=1.5)
panel('4b','Inlet xylose (M)','Contribution to $\\Phi$',b4)
def c4(a):
 for c,col in zip(selected,cols):
  _,_,_,_,tt,L=terms(c);a.plot(tt,L[:,1],c=col,label=f'$r_2$, {c:.3f} M');a.plot(tt,L[:,3],c=col,ls='--',label=f'$r_4$, {c:.3f} M')
 a.legend(ncol=3,loc='upper right',fontsize=12.5,handlelength=1.3,columnspacing=.7,labelspacing=.25)
panel('4c','Residence coordinate, $s/s^*$','Local term (Eq. 20)',c4)
panel('5a','Kinetic ratio, $\\theta$','$\\Psi$',lambda a:b(a,Q,qt))
def s4(a):
 nn=np.array([1,2,3,5,10,20,50,100,200]);
 for x in [.01,.1,1,.001]:a.plot(1/nn,[n*(1-yn(x,n)/y0(x))/ph(x) for n in nn],marker='o',label=f'$\\theta={x:g}$')
 a.axhline(1,color='black',ls='--',lw=1.5);a.legend()
panel('S4','Inverse stage count, $1/N$','$N\\epsilon_N/\\Phi$',s4)
def b5(a):
 a.plot([0,65],[0,65],'k--',label='Parity');ex=[];f=[];s=[]
 for x,p1,p2 in zip(th,pt,qt):
  for p in [.9,.95,.99]:ex.append(req(x,p));f.append(np.ceil(p1/(1-p)));s.append(np.ceil((p1+np.sqrt(p1*p1+4*(1-p)*p2))/(2*(1-p))))
 a.scatter(ex,f,c=cols[1],s=55,label='Benzyl, first order');a.scatter(ex,s,facecolors='none',edgecolors=cols[1],marker='s',s=75,label='Benzyl, second order');a.scatter([5,9,48,5,11,58,5,10,54],[5,10,49,6,12,60,6,12,56],marker='^',c=cols[2],s=55,label='Xylose, first order');a.legend(loc='upper left',fontsize=12.5,handlelength=1.2,labelspacing=.2)
panel('5b','Exact stage count','Predicted stage count',b5)
def c5(a):
 nn=np.arange(1,121);a.axhline(1,color='black',ls='--',lw=1.5);a.axhspan(.95,1.05,color='0.9',zorder=0)
 for c in selected:
  _,Y,P,_=pfr(c);rr=[n*(1+minimize_scalar(lambda d:-cstr(c,n,d),bounds=(.05,20),method='bounded').fun/Y)/P for n in nn];a.plot(nn,rr,label=f'{c:.3f} M')
 a.legend(loc='lower right');a.set_ylim(.45,1.07)
panel('5c','Stage count, $N$','$N\\epsilon_N/\\Phi$',c5)
pp=np.array([ph(.01),.5,pt[1],pt[3],.488891,.596736,.555396]);nn=np.array([3,10,3,10,9,11,10]);gr=[(slice(0,2),'Consecutive','o'),(slice(2,4),'Benzyl oxidation','s'),(slice(4,7),'Xylose dehydration','^')]
def a6(a):
 cv=np.logspace(-2.6,-.1,300)
 for p,ls in zip([.9,.95,.99],['-','--',':']):a.semilogx(cv,(1-p)/cv,color='black',ls=ls,label=f'{100*p:g}% retention',lw=1.8)
 # Draw concentric distinguishable symbols at nearly identical positions.
 for j,(sl,l,m) in enumerate(gr):
  a.scatter(1/nn[sl],pp[sl],facecolors='none' if j==0 else cols[j],edgecolors=cols[j],linewidths=2 if j==0 else 1.1,s=150 if j==0 else 65,marker=m,label=l,zorder=6 if j==0 else 5)
 a.set_ylim(0,.72);hh,ll=a.get_legend_handles_labels();leg=a.legend(hh[:3],ll[:3],loc='lower left',fontsize=12.5,handlelength=1.7,labelspacing=.25);a.add_artist(leg);a.legend(hh[3:],ll[3:],loc='upper right',fontsize=12.5,handlelength=1.7,labelspacing=.25)
panel('6a','Normalized RTD variance, $CV_\\tau^2$','$\\Phi$',a6)
def b6(a):
 a.plot([0,.66],[0,13.2],'k--',label='$N_{95}=20\\Phi$',lw=1.8)
 for j,(sl,l,m) in enumerate(gr):a.scatter(pp[sl],nn[sl],facecolors='none' if j==0 else cols[j],edgecolors=cols[j],linewidths=2 if j==0 else 1,s=150 if j==0 else 65,marker=m,label=l,zorder=6 if j==0 else 5)
 # Locations in data coordinates rather than arbitrary marker displacement.
 labels=['$\\theta=0.01$','$\\theta=1$','80 °C','120 °C','0.033 M','0.176 M','0.340 M']
 xytext=[(.16,1.5),(.38,11.7),(.045,4.6),(.40,9.55),(.31,4.8),(.66,11.75),(.65,8.9)]
 for x,y,l,pos in zip(pp,nn,labels,xytext):a.annotate(l,(x,y),xytext=pos,textcoords='data',fontsize=13,ha='center',va='center',arrowprops=dict(arrowstyle='-',lw=.8,color='0.35'),zorder=8)
 a.set(xlim=(0,.72),ylim=(0,14));a.set_yticks(np.arange(0,15,2));a.legend(loc='upper left',fontsize=12.5,ncol=2,handlelength=1.4,labelspacing=.25)
panel('6b','$\\Phi$','Exact $N_{95}$',b6)
for i,p in [(1,['1a','1b','1c']),(2,['2a','2b','2c']),(3,['3a','3b','3c']),(4,['4a','4b','4c']),(5,['5a','5b','5c']),(6,['6a','6b'])]:combine('fig'+str(i),p)
print('figures ready')
