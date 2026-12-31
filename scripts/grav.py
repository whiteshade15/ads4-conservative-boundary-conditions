"""Controle independant spin 2 : Weyl linearise d'une vraie perturbation metrique d'AdS4 (secteur impair),
partie self-duale, derivee de Lie par le boost ; comparaison avec la formule generale (s=2) du texte."""
from sympy import *
import numpy as np
t,x,th,ph,ep=symbols('t x th ph ep',real=True); X=[t,x,th,ph]
f=1/cos(x)**2
g=diag(-f,f,f*sin(x)**2,f*sin(x)**2*sin(th)**2); gi=g.inv()
def Rad(w,l): return sin(x)**(l+1)*gegenbauer(w-l-1,l+1,cos(x))/gegenbauer(w-l-1,l+1,1)
def Y(l,m): return assoc_legendre(l,m,cos(th))*exp(I*m*ph)
Gam=[[[sum(gi[a,d]*(diff(g[d,b],X[c])+diff(g[d,c],X[b])-diff(g[b,c],X[d])) for d in range(4))/2 for c in range(4)] for b in range(4)] for a in range(4)]
Gam=[[[simplify(q) for q in r] for r in s] for s in Gam]
N=4; R4=range(4)
def cov(T,r):  # derivee covariante d'un tenseur (0,r) dict -> (0,r+1), indice derive en dernier
    import itertools
    out={}
    for idx in itertools.product(R4,repeat=r):
        for d in R4:
            v=diff(T[idx],X[d])
            for p in range(r):
                for e in R4:
                    G=Gam[e][idx[p]][d]
                    if G!=0:
                        j=list(idx); j[p]=e; v-=G*T[tuple(j)]
            out[idx+(d,)]=v
    return out
import itertools
def weyl(h):
    H={(a,b):h[a,b] for a in R4 for b in R4}
    H2=cov(cov(H,2),3)  # H2[a,b,c,d]=nabla_d nabla_c h_ab
    n2=lambda a,b,c,d:H2[(c,d,b,a)]  # nabla_a nabla_b h_cd
    # delta R_abcd (indices bas) ; AdS : R_abcd=-(g_ac g_bd-g_ad g_bc)
    C={}
    for a,b,c,d in itertools.product(R4,repeat=4):
        if a==b or c==d: C[a,b,c,d]=S(0); continue
        # deltaGamma formule : dR^e_bcd=nabla_c dG^e_db-nabla_d dG^e_cb, dG_e,db=(n_d h_eb+n_b h_ed-n_e h_db)/2
        v=(n2(c,d,a,b)+n2(c,b,a,d)-n2(c,a,d,b)-n2(d,c,a,b)-n2(d,b,a,c)+n2(d,a,c,b))/2
        # delta(R_abcd)= h_ae R^e_bcd + v ; R^e_bcd=-(d^e_c g_bd-d^e_d g_bc)
        v+=-(h[a,c]*g[b,d]-h[a,d]*g[b,c])
        # C=R+(g g - g g) => dC = dR + (h_ac g_bd+g_ac h_bd-h_ad g_bc-g_ad h_bc)
        v+=h[a,c]*g[b,d]+g[a,c]*h[b,d]-h[a,d]*g[b,c]-g[a,d]*h[b,c]
        C[a,b,c,d]=v
    return C
sq=f**2*sin(x)**2*sin(th)
def mode(w,l,m):
    e=exp(-I*w*t); y=Y(l,m); r=tan(x)*Rad(w,l); h=zeros(4,4)
    V=[-diff(y,ph)/sin(th), sin(th)*diff(y,th)]
    for A in (0,1):
        h[1,2+A]=h[2+A,1]=r*V[A]*e; h[0,2+A]=h[2+A,0]=diff(r,x)/(-I*w)*V[A]*e
    return h
e=exp(-I*t); xi=[e*sin(x)*cos(th), I*e*cos(x)*cos(th), -I*e*sin(th)/sin(x),S(0)]
def LF(T,r):
    out={}
    for idx in itertools.product(R4,repeat=r):
        v=sum(xi[k]*diff(T[idx],X[k]) for k in R4)
        for p in range(r):
            for k in R4:
                j=list(idx); j[p]=k; v+=T[tuple(j)]*diff(xi[k],X[idx[p]])
        out[idx]=v
    return out
def midcomp(C):  # (C_txtx, *C_txtx) ; *C_abcd=1/2 eps_ab^{ef} C_efcd
    st=sum(sq*LeviCivita(0,1,a,b)*gi[a,a]*gi[b,b]*C[a,b,0,1] for a in (2,3) for b in (2,3))/2
    return C[0,1,0,1], st
rng=np.random.default_rng(3)
def A_(l,m): return (l-m+1)/(2*l+1)   # u P_l^m = A P_{l+1}^m + B P_{l-1}^m
def B_(l,m): return (l+m)/(2*l+1)
for (l,m,w) in [(2,0,3),(2,1,4),(2,2,3),(3,1,4),(3,2,6)]:
    h=mode(w,l,m); C=weyl(h)
    tr=[sum(gi[a,a]*C[a,b,a,d] for a in R4) for b in R4 for d in R4]
    # L_xi C : on n'a besoin que de (t x t x) et (th ph t x)
    LC=LF(C,4)
    c0,s0=midcomp(C); c1,s1=midcomp(LC)
    F=lambdify(X,[c0,s0,c1,s1]+tr,'numpy',cse=True)
    s=2; Ll=l*(l+1)
    rat=[];err=[];ein=[]
    for _ in range(4):
        p=rng.uniform(.3,1.2,4); v=[complex(z) for z in F(*p)]
        y=np.sin(p[1]); pref=np.cos(p[1])*y**3
        ev=lambda W,LL: complex((Rad(W,LL)*Y(LL,m)*exp(-I*W*t)).subs(dict(zip(X,p))).evalf()) if LL>=max(m,2) and W>=LL+1 else 0
        k=pref*v[1]/ev(w,l); rat.append(k)      # B_rr = k R/y^3 Y
        # prediction : partie magnetique du boost = (alpha,gamma) ; partie electrique = beta
        al=-1j*A_(l,m)*(l+1+s)/(l+1)*(w+l+1)*(w+l+2)/(2*l+3); ga=1j*B_(l,m)*(l-s)/l*(2*l+1)
        be=s*m*(w+l+1)/Ll
        err.append(abs(pref*v[3]-k*(al*ev(w+1,l+1)+ga*ev(w+1,l-1)))/abs(pref*v[3]))
        rap=pref*v[2]/(k*be*ev(w+1,l)) if m else abs(pref*v[2])
        err.append(rap); ein.append(max(abs(z) for z in v[4:]))
    print((l,m,w),'k constant:',np.ptp(np.abs(rat))<1e-9,'Einstein %.0e'%max(ein),'err magn %.1e'%max(err[0::2]),'rapport elec/beta',np.round(err[1::2],9),flush=True)
