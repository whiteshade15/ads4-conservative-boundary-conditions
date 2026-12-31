"""Numerical (40 digits) version for s=1,2, real NON-integer w: full self-dual tensors K built from E_ij; K itself uses R,R',R'' (ODE), first
derivatives by central differences (h=1e-13). Checks: (a) nabla^a K_a..=0 in the conformal metric, (b) Lie_xi K, ALL components, against (2.1)
with its constants, (c) boundary tensors: null space of a calE+b' calB versus (1.3)."""
from mpmath import *
import itertools, random
mp.dps=40; random.seed(3); R4=range(4); h=mpf(10)**-13; J=mpc(0,1)
def R(w,l,x): y=sin(x); return y**(l+1)*hyp2f1((l+1-w)/2,(l+1+w)/2,l+mpf(3)/2,y*y)
def jet(w,l,x):
    y,c=sin(x),cos(x); r=R(w,l,x)
    # derivative from the contiguous relation-free formula d/dx hyp2f1
    a,b,g=(l+1-w)/2,(l+1+w)/2,l+mpf(3)/2
    d=(l+1)*y**l*c*hyp2f1(a,b,g,y*y)+y**(l+1)*a*b/g*hyp2f1(a+1,b+1,g+1,y*y)*2*y*c
    return r,d,(l*(l+1)/y**2-w*w)*r
def ang(l,m,th,ph):   # Y, Y_th, Y_ph, Y_thth, Y_thph ; P via derivatives of polynomial
    P=lambda T:sin(T)**m*polyval(LP[l,m],cos(T))
    Pp=lambda T:diff(P,T)
    u=cos(th); s=sin(th); p0=polyval(LP[l,m],u); dc=[c_*(len(LP[l,m])-1-i) for i,c_ in enumerate(LP[l,m])][:-1] or [mpf(0)]
    p1=polyval(dc,u); f=s**m*p0; f1=(m*s**(m-1)*u*p0 if m else 0)-s**(m+1)*p1
    f2=-l*(l+1)*f-u/s*f1+m*m/s**2*f; e=exp(J*m*ph)
    return f*e,f1*e,J*m*f*e,f2*e,J*m*f1*e
LP={}
def leg(l,m):   # (d/du)^m P_l coefficients (no Condon-Shortley sign)
    import numpy as np
    c=[mpf(0)]*(l+1)
    for k in range(l//2+1): c[2*k]=mpf((-1)**k)*binomial(l,k)*binomial(2*l-2*k,l)/mpf(2)**l
    for _ in range(m): c=[ci*(len(c)-1-i) for i,ci in enumerate(c)][:-1]
    return c
for l in range(0,7):
    for m in range(0,l+1): LP[l,m]=leg(l,m)
def met(X): y,s=sin(X[1]),sin(X[2]); return [mpf(-1),mpf(1),y*y,(y*s)**2],y*y*s
def lc(p):
    s=1; p=list(p)
    for i in range(4):
        for j in range(i): s*=1 if p[j]<p[i] else -1
    return s
PM={(a,b):[(e,f,lc((a,b,e,f))) for e,f in itertools.permutations([i for i in R4 if i not in(a,b)])] for a in R4 for b in R4 if a!=b}
SG=-1
def tens(s,l,m,mu,W,X,jt):
    """jt=(Phi,Phi',Phi'') at X[1]"""
    t,x,th,ph=X; g,sq=met(X); y,c=sin(x),cos(x); L=mpf(l*(l+1)); F,F1,F2=jt; ex=exp(-J*W*t)
    Y,Y1,Yp,Y11,Y1p=ang(l,m,th,ph); st,ct=sin(th),cos(th); Ypp=J*m*Yp
    Zr=F/y**(s+1); p=F1/(y**s*L); q=SG*mu*(-J*W)*F/(y**s*L)
    p1=F2/(y**s*L)-s*c/y*p; q1=SG*mu*(-J*W)*F1/(y**s*L)-s*c/y*q
    D=[Y1,Yp]; eD=[-Yp/st,st*Y1]; Zm=[y*(p*D[i]+q*eD[i]) for i in(0,1)]
    dl=lambda T,ia:sq*sum(sg*T.get((e,f)+ia[2:],0)/(g[e]*g[f]) for e,f,sg in PM[ia[:2]])/2 if ia[0]!=ia[1] else mpf(0)
    if s==1:
        T={}
        for i,v in zip((1,2,3),(Zr*Y,*Zm)): T[i,0]=v*ex; T[0,i]=-v*ex
        return {(a,b):T.get((a,b),0)-mu*dl(T,(a,b)) for a in R4 for b in R4}
    g2=[[1,0],[0,st*st]]
    H=[[Y11,Y1p-ct/st*Yp],[Y1p-ct/st*Yp,Ypp+st*ct*Y1]]
    e1=[[-Y1p/st+ct/st**2*Yp, -Ypp/st],[ct*Y1+st*Y11, st*Y1p]]   # d_b eD_a  : [a][b]
    O=[[e1[0][0],e1[0][1]-ct/st*eD[1]],[e1[1][0]-ct/st*eD[1],e1[1][1]+st*ct*eD[0]]]
    al=-y*(p1+3*c/y*p-Zr/(2*y))/(1-L/2); be=-y*(q1+3*c/y*q)/(1-L/2)
    Z=[[mpf(0)]*4 for _ in R4]; Z[1][1]=Zr*Y
    for i in(0,1): Z[1][2+i]=Z[2+i][1]=Zm[i]
    for a in(0,1):
        for b in(0,1): Z[2+a][2+b]=-Zr*Y*y*y*g2[a][b]/2+y*y*(al*(H[a][b]+L*Y*g2[a][b]/2)+be*(O[a][b]+O[b][a])/2)
    T={}
    for a,b,cc,d in itertools.product(R4,repeat=4):
        v=(Z[b][d] if a==0==cc else 0)-(Z[a][d] if b==0==cc else 0)-(Z[b][cc] if a==0==d else 0)+(Z[a][cc] if b==0==d else 0)
        if v!=0: T[a,b,cc,d]=v*ex
    I4=list(itertools.product(R4,repeat=4))
    A={i:T.get(i,0)-mu*dl(T,i) for i in I4}; A={i:A[i[2:]+i[:2]] for i in I4}
    A={i:A[i]-mu*dl(A,i) for i in I4}; return A
def deriv(f,X):
    o=[]
    for k in R4:
        a=list(X);b=list(X);a[k]+=h;b[k]-=h; A,B=f(a),f(b); o.append({i:(A[i]-B[i])/(2*h) for i in A})
    return o
def gam(X):
    def M(k,a): Y=list(X); Y[k]+=a; return met(Y)[0]
    dg=[[(p-q)/(2*h) for p,q in zip(M(k,h),M(k,-h))] for k in R4]; g=met(X)[0]
    G={}
    for a in R4:
        for b in R4:
            for c in R4:
                v=((dg[c][a] if a==b else 0)+(dg[b][a] if a==c else 0)-(dg[a][b] if b==c else 0))/(2*g[a])
                if v!=0: G[a,b,c]=v
    return G
xif=lambda X:(exp(-J*X[0])*sin(X[1])*cos(X[2]),J*exp(-J*X[0])*cos(X[1])*cos(X[2]),-J*exp(-J*X[0])*sin(X[2])/sin(X[1]),mpc(0))
def run(s,l,m,mu,w):
    global SG
    X=[mpf(random.uniform(*r)) for r in((.1,2),(.3,1.3),(.4,2.6),(0,3))]; g=met(X)[0]
    f=lambda X:tens(s,l,m,mu,w,X,jet(w,l,X[1])); K=f(X); dK=deriv(f,X); G=gam(X); n=2*s
    sz=max(abs(v) for v in K.values()); dv=0
    for idx in itertools.product(R4,repeat=n-1):
        v=0
        for a in R4:
            i=(a,)+idx; u=dK[a][i]
            for p in range(n):
                for e in R4:
                    if (e,i[p],a) in G: j=list(i); j[p]=e; u-=G[e,i[p],a]*K[tuple(j)]
            v+=u/g[a]
        dv=max(dv,abs(v)/sz)
    tr=max(abs(sum(K[a,b,a,d]/g[a] for a in R4)) for b in R4 for d in R4)/sz if s==2 else 0
    xi=xif(X); dx=[]
    for k in R4:
        a=list(X);b=list(X);a[k]+=h;b[k]-=h; dx.append([(p-q)/(2*h) for p,q in zip(xif(a),xif(b))])
    LK={}
    for i in K:
        v=sum(xi[k]*dK[k][i] for k in R4)+(s-1)*xi[1]*tan(X[1])*K[i]
        for p in range(n):
            for k in R4: j=list(i); j[p]=k; v+=K[tuple(j)]*dx[i[p]][k]
        LK[i]=v
    A,B=mpf(l-m+1)/(2*l+1),mpf(l+m)/(2*l+1); L=l*(l+1)
    co=[(-J*A*mpf(l+1+s)/(l+1)*(w+l+1)*(w+l+2)/(2*l+3),l+1),(J*s*m*(w+l+1)/L*mu,l)]
    if l-1>=max(s,m): co.append((J*B*mpf(l-s)/l*(2*l+1),l-1))
    F=[(c_,tens(s,q,m,mu,w+1,X,jet(w+1,q,X[1]))) for c_,q in co]
    big=max(abs(v) for v in LK.values())
    er=lambda sj:max(abs(LK[i]-sum((c_*(sj if k==1 else 1))*Fk[i] for k,(c_,Fk) in enumerate(F))) for i in K)/big
    return dv,tr,er(1),er(-1)
if __name__=='__main__':
    for s,l,m in[(1,1,0),(1,1,1),(1,2,1),(1,3,2),(2,2,0),(2,2,1),(2,2,2),(2,3,1),(2,3,2),(2,4,3),(2,5,2)]:
        for mu in(J,-J):
            w=mpf(random.uniform(-3,6)); print(f's={s} l={l} m={m} mu={"+i" if mu==J else "-i"} w={nstr(w,5)}: div,trace,Lie err(+),(-):',[nstr(v,3) for v in run(s,l,m,mu,w)],flush=True)
    # boundary tensors, w fixed, columns = data (S,V,S',V') at x=pi/2
    for s,l,m in[(1,1,1),(1,3,2),(2,2,1),(2,4,3)]:
        w=mpf('1.37'); b=pi/2; L=l*(l+1)
        def col(vals,a,bp):   # vals=(PhiS,PhiV,PhiS',PhiV'); decompose v=(v1,v2)=al(1,i)+be(1,-i)
            o=[]
            for th in(mpf('.7'),mpf('1.3'),mpf('2.1')):
                X=[mpf(0),b,th,mpf('.4')]; tot={}
                for mu in(J,-J):
                    c0,c1=[(vals[k]+vals[k+1]/mu)/2 for k in(0,2)]
                    T=tens(s,l,m,mu,w,X,(c0,c1,(L-w*w)*c0))
                    for i in T: tot[i]=tot.get(i,0)+(a+bp*mu)*T[i]
                Bd=(0,2,3)
                o+=[tot[i,1] for i in Bd] if s==1 else [tot[i,1,j,1] for i in Bd for j in Bd]
            return o
        for a,bp in((1,0),(0,1),(mpf('.6'),mpf('-1.7'))):
            M=matrix([col([mpf(k==j) for k in range(4)],a,bp) for j in range(4)]).T
            sv=svd_c(M,compute_uv=False); pred=[[a and bp,-a*1,0,0]]
            N=[[-bp,a,0,0],[0,0,a,bp]]  # (1.3): a S+b'V=0 ; -b'S'+aV'=0
            r=max(norm(M*matrix(v)) for v in N)
            print('boundary s,l,m',(s,l,m),'(a,b\')',(nstr(mpf(a),3),nstr(mpf(bp),3)),'sing.values',[nstr(v,3) for v in sv],'|M n| on solutions of (1.3):',nstr(r,3))
