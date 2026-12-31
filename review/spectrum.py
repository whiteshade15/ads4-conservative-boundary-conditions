"""Section 3-4 numerics. (i) (3.1)/(3.2): for random W,T(q>=0),E,j find the spectrum from (3.2) and check Q-orthogonality of modes
(self-adjointness) by quadrature. (ii) are such spectra closed under w->w+1 (boost)? (iii) best near-miss of E=R^2 against (2.4)."""
import numpy as np
from scipy.special import hyp2f1, rgamma, gamma
from scipy.integrate import quad_vec
from scipy.optimize import brentq, minimize
rng=np.random.default_rng(5); b=np.pi/2; Jm=np.array([[0,1.],[-1,0]])
R=lambda w,l,x:np.sin(x)**(l+1)*hyp2f1((l+1-w)/2,(l+1+w)/2,l+1.5,np.sin(x)**2)
Rb=lambda w,l:np.sqrt(np.pi)*gamma(l+1.5)*rgamma((l+2+w)/2)*rgamma((l+2-w)/2)
dRb=lambda w,l:2*np.sqrt(np.pi)*gamma(l+1.5)*rgamma((l+1+w)/2)*rgamma((l+1-w)/2)
def modes(l,W,T,sig,E,n):
    """conditions: f(b) in E (columns), E^T( W f_x + T f - sig J f_t )=0 ; det of 2x2 system in v"""
    P=np.eye(2)-E@np.linalg.pinv(E)
    def M(w):
        rows=[]
        if E.shape[1]<2: u=np.linalg.svd(P)[0][:,:1] if E.shape[1] else np.eye(2); rows.append(u.T*Rb(w,l))
        if E.shape[1]: rows.append(E.T@(W*dRb(w,l)+(T+1j*w*sig*Jm)*Rb(w,l)))
        return np.vstack(rows).astype(complex)
    D=lambda w:np.linalg.det(M(w)); g=np.linspace(.013,12.01,6001); d=np.array([D(w) for w in g]); 
    d=d.real if abs(d.real).max()>=abs(d.imag).max() else d.imag
    ph=(lambda w:D(w).real) if np.abs([D(w).real for w in g[::500]]).max()>1e-9 else (lambda w:D(w).imag)
    r=[brentq(ph,g[i],g[i+1],xtol=1e-14) for i in range(len(g)-1) if ph(g[i])*ph(g[i+1])<0][:n]
    out=[]
    for w in r: out.append((w,np.linalg.svd(M(w))[2][-1].conj()))
    return out
def Q(l,W,q,m1,m2):
    (w1,v1),(w2,v2)=m1,m2; L=l*(l+1); z=lambda x:R(0,l,x); zb=Rb(0,l); a1,a2=Rb(w1,l)/zb,Rb(w2,l)/zb
    h=1e-5
    def F(x):
        f1,f2=R(w1,l,x)-a1*z(x),R(w2,l,x)-a2*z(x)
        d1,d2=[(R(w,l,x+h)-R(w,l,x-h)-a*(z(x+h)-z(x-h)))/(2*h) for w,a in((w1,a1),(w2,a2))]
        return np.array([w1*w2*R(w1,l,x)*R(w2,l,x)+d1*d2+L/np.sin(x)**2*f1*f2])
    I=quad_vec(F,1e-3,b-2e-5,epsabs=1e-10)[0][0]
    return (I*(v1.conj()@W@v2)+a1*a2*(v1.conj()@q@v2))/2
for l in (1,2,3):
  zb,dz=Rb(0,l),dRb(0,l)
  for name in ('E=R2,j','E=R2,j=0','E=line','E=0'):
    A=rng.normal(size=(2,2)); W=A@A.T+.3*np.eye(2); A=rng.normal(size=(2,2)); q=A@A.T
    T=(q-W*zb*dz)/zb**2      # d = z W f0_x + q a => T
    sig=rng.uniform(.5,2) if name=='E=R2,j' else 0.
    E={'E=R2,j':np.eye(2),'E=R2,j=0':np.eye(2),'E=line':rng.normal(size=(2,1)),'E=0':np.zeros((2,0))}[name]
    if name=='E=0': continue
    ms=modes(l,W,T,sig,E,6); ms=ms+[(-w,v.conj()) for w,v in ms[:2]]
    G=np.array([[Q(l,W,q,p,r) for r in ms] for p in ms]); dg=np.sqrt(np.abs(np.diag(G))); N=np.abs(G/np.outer(dg,dg))-np.eye(len(ms))
    ws=np.array([m[0] for m in modes(l,W,T,sig,E,30)]); miss=[min(abs(ws-(w+1))) for w in ws[:5]]
    print(l,name,'max off-diag Q',f'{abs(N).max():.1e}','spectrum',np.round(ws[:5],4),'dist of w+1 to spectrum',np.round(miss,3))
print('--- naive gyroscopic R\'=±wR (T=0,sigma=1): m(w)m(w+1) should be L-w(w+1); chain mismatch')
for l in (0,1,2):
    L=l*(l+1); s=lambda w:dRb(w,l)-w*Rb(w,l); g=np.linspace(l+.0312,30.0379,6007); r=[brentq(s,g[i],g[i+1]) for i in range(6006) if s(g[i])*s(g[i+1])<0]
    s2=lambda w:dRb(w,l)+w*Rb(w,l); r+=[brentq(s2,g[i],g[i+1]) for i in range(6006) if s2(g[i])*s2(g[i+1])<0]; r=np.array(sorted(r))
    print('l',l,'roots',np.round(r[:6],5),'closure defect',np.round([min(abs(r-w-1)) for w in r[:12]],5))
print('--- best fit over (t1,t2,sigma,w0) of a w0+n chain, n<N : max |det|/w^2')
for l in (1,2):
  L=l*(l+1)
  def cost(p,N=12):
    t1,t2,sg,w0=p; w=abs(w0)%1+l+1+np.arange(N); m=dRb(w,l)/Rb(w,l); return np.max(np.abs((m+t1)*(m+t2)-sg**2*w**2)/(1+abs(m))/w*w)
  best=min((minimize(cost,[*rng.normal(size=2)*2,1,rng.uniform()],method='Nelder-Mead',options=dict(maxiter=4000,xatol=1e-10,fatol=1e-12)) for _ in range(40)),key=lambda r:r.fun)
  print('l',l,'best defect',round(best.fun,4),'at',np.round(best.x,3))
