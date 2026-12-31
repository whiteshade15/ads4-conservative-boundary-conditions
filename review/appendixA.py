"""Is WW's Phi_S^G (their (A3),(A5)) a constant multiple of the PROOF's Phi_S = y^3 Omega C_{txtx}? Phi solves (1.1), L symbolic."""
from sympy import *
t,x,L,w,a,b=symbols('t x L w a b'); X=[t,x]; c,y=cos(x),sin(x)
f=Function('f')(x); Ph=f*exp(-I*w*t); r=y/c
g=diag(-1/c**2,1/c**2); gi=g.inv(); R2=(0,1)
G=[[[sum(gi[p,d]*(diff(g[d,q],X[e])+diff(g[d,e],X[q])-diff(g[q,e],X[d])) for d in R2)/2 for e in R2] for q in R2] for p in R2]
import itertools
def cov(T,n):
    o={}
    for i in itertools.product(R2,repeat=n):
        for d in R2:
            v=diff(T[i],X[d])
            for p in range(n):
                for e in R2: j=list(i); j[p]=e; v-=G[e][i[p]][d]*T[tuple(j)]
            o[i+(d,)]=v
    return o
u={():r*Ph}; H=cov(cov(u,0),1); box=sum(gi[i,i]*H[i,i] for i in R2)
Sab={(i,j):H[i,j]-g[i,j]*box/2 for i in R2 for j in R2}; N2=cov(cov(Sab,2),3)  # N2[c,d,e,h]=nab_h nab_e S_cd
n=lambda h,e,cc,d:N2[cc,d,e,h]
asym=lambda F:(F(0,1)-F(1,0))/2
A,B=0,1
# indices a=t b=x c=t d=x
C=asym(lambda c_,d_:(g[A,X_(c_)]*Sab[X_(d_),B]-g[B,X_(c_)]*Sab[X_(d_),A]) if 0 else (g[A,c_]*Sab[d_,B]-g[B,c_]*Sab[d_,A]-n(A,c_,d_,B)+n(B,c_,d_,A)))
def red(e):
    for k in (4,3,2):
        e=e.subs(Derivative(f,(x,k)),diff((L/y**2-w**2)*f,x,k-2) if k>2 else (L/y**2-w**2)*f)
    return e
C=red(expand(C)).doit(); C=red(C); q=C*c*y**3/exp(-I*w*t)
q0=expand(q.subs(Derivative(f,x),b).subs(f,a))
for v in ({x:Rational(3,5),w:Rational(7,3)},{x:Rational(9,8),w:Rational(1,3)}):
    print([factor(nsimplify(N(q0.coeff(s_).subs(v).subs(L,LL),25),tolerance=1e-18)) for s_ in (a,b) for LL in (6,12,20)],'expected prop. to L(L-2):',[LL*(LL-2) for LL in (6,12,20)])
