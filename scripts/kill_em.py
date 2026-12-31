"""Test court : action du boost AdS sur les modes de Maxwell d'helicite h (symbolique, omega entier).
Z=E+i h B, base orthonormee de S^3; mode: Z_r=l(l+1)R/y^2 Y, y=sin chi, d_t F par Lie derivative. Extrait alpha,beta,gamma."""
from sympy import *
t,c,th,ph=symbols('t c th ph',real=True); X=[t,c,th,ph]
def R(w,l): return sin(c)**(l+1)*gegenbauer(w-l-1,l+1,cos(c)) /gegenbauer(w-l-1,l+1,1)
def Y(l,m): return assoc_legendre(l,m,cos(th))*exp(I*m*ph)
sg=[[-1,0,0,0],[0,1,0,0],[0,0,sin(c)**2,0],[0,0,0,sin(c)**2*sin(th)**2]]
def field(w,l,m,h):
    # A = toroidal: A_a = R eps_a^b d_b Y ; B = dA ; F = dA + i h' * dA  (partie self-duale)
    e=exp(-I*w*t); y=Y(l,m); r=R(w,l)
    A=[0,0,-r*diff(y,ph)/sin(th)*e, r*sin(th)*diff(y,th)*e]
    F=Matrix(4,4,lambda i,j: diff(A[j],X[i])-diff(A[i],X[j]))
    g=diag(*[sg[i][i] for i in range(4)]); gi=g.inv(); sq=sin(c)**2*sin(th)
    Fu=gi*F*gi
    S=Matrix(4,4,lambda i,j: sum(sq*LeviCivita(a,b,i,j)*Fu[a,b] for a in range(4) for b in range(4))/2)
    return F+h*I*S, S
def lie(F,xi):
    return Matrix(4,4,lambda i,j: sum(xi[k]*diff(F[i,j],X[k])+F[k,j]*diff(xi[k],X[i])+F[i,k]*diff(xi[k],X[j]) for k in range(4)))
x=sin(c)*cos(th); e=exp(-I*t); xi=[e*x, I*e*cos(c)*cos(th), -I*e*sin(th)/sin(c),0]
import itertools
import numpy as np
rng=np.random.default_rng(1)
for (l,m,w) in [(1,0,2),(1,1,2),(1,1,3),(2,1,3),(2,1,5),(2,2,4),(3,2,5)]:
  for h in (1,-1):
    F,_=field(w,l,m,h); G=lie(F,xi)
    basis=[(L,field(w+1,L,m,h)[0]) for L in (l-1,l,l+1) if L>=max(1,m) and w+1>=L+1]
    fs=[lambdify(X,list(M),'numpy') for M in [G]+[b for _,b in basis]]
    P=[rng.uniform(.2,1.4,4) for _ in range(3)]
    V=[np.concatenate([np.array([complex(z) for z in f(*p)]) for p in P]) for f in fs]
    A=np.array(V[1:]).T; s=np.linalg.lstsq(A,V[0],rcond=None)[0]
    print((l,m,w),'h',h,{L:complex(np.round(v,9)) for (L,_),v in zip(basis,s)},'residu %.1e'%(np.linalg.norm(A@s-V[0])/np.linalg.norm(V[0])),flush=True)
