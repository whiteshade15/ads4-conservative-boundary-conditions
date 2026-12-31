"""Second pass, LOCAL-CASE.md: brute-force check that D = V(Delta=s+1, spin s)/<divergence> is irreducible (levels n<=5), without Casimirs.
V = Sym(P) x (symmetric traceless rank s in 3d). K_m P_n = P_n K_m + 2(d_mn D + eps M_mn). The largest proper submodule at level n is the common
kernel of all products of n K's into level 0; it must have the dimension of the divergence submodule, (2s-1)*dim Sym^(n-1)."""
import numpy as np, itertools
from math import comb
def spin(s):
    e=np.zeros((3,3,3,3))
    for m in range(3):
        for n in range(3): e[m,n,m,n]+=1; e[m,n,n,m]-=1     # M_mn acting on vectors: (M_mn)_ab
    if s==1: return e
    B=[]
    for a in ([1,-1,0],[1,1,-2]): B.append(np.diag(a)/np.linalg.norm(a))
    for i,j in((0,1),(0,2),(1,2)): q=np.zeros((3,3)); q[i,j]=q[j,i]=2**-.5; B.append(q)
    return np.array([[[[np.sum(B[p]*(e[m,n]@B[q]+B[q]@e[m,n].T)) for q in range(5)] for p in range(5)] for n in range(3)] for m in range(3)])
mon=lambda n:[(a,b,n-a-b) for a in range(n+1) for b in range(n+1-a)]
def build(s,Delta,eps,N):
    S=spin(s); d=2*s+1; idx=[{m:k for k,m in enumerate(mon(n))} for n in range(N+1)]; dim=lambda n:len(idx[n])*d
    P=[[None]*3 for _ in range(N)]
    for n in range(N):
        for a in range(3):
            A=np.zeros((len(idx[n+1]),len(idx[n])))
            for m,k in idx[n].items(): q=list(m); q[a]+=1; A[idx[n+1][tuple(q)],k]=1
            P[n][a]=np.kron(A,np.eye(d))
    def M(n,a,b):   # on polynomials P_a d/dP_b - P_b d/dP_a, plus spin
        A=np.zeros((len(idx[n]),)*2)
        for m,k in idx[n].items():
            for x,y,sg in((a,b,1),(b,a,-1)):
                if a!=b and m[y]: q=list(m); q[y]-=1; q[x]+=1; A[idx[n][tuple(q)],k]+=sg*m[y]
        return np.kron(A,np.eye(d))+np.kron(np.eye(len(idx[n])),S[a,b])
    K=[[np.zeros((0,d))]*3]; bad=0
    for n in range(1,N+1):
        row=[]
        for m in range(3):
            X=np.zeros((dim(n-1),dim(n))); seen=np.zeros(dim(n),bool)
            for b in range(3):
                Y=2*((Delta+n-1)*(m==b)*np.eye(dim(n-1))+eps*M(n-1,m,b))
                if n>1: Y=Y+P[n-2][b]@K[n-1][m]
                A=P[n-1][b]; cols=A.argmax(0)
                for k,c in enumerate(cols):
                    if seen[c]: bad=max(bad,abs(X[:,c]-Y[:,k]).max())   # consistency = Jacobi
                    X[:,c]=Y[:,k]; seen[c]=True
            row.append(X)
        K.append(row)
    return K,bad,dim
for s in(1,2):
    for eps in(1,-1):
        K,bad,dim=build(s,s+1,eps,5)
        if bad>1e-9: print('s',s,'eps',eps,'inconsistent bracket, rejected'); continue
        F=np.eye(2*s+1); out=[]
        for n in range(1,6):
            F=np.vstack([F@K[n][m] for m in range(3)]); 
            q,r=np.linalg.qr(F); F=r/np.linalg.norm(r)
            out.append((n,dim(n)-np.linalg.matrix_rank(F,tol=1e-9),(2*s-1)*comb(n+1,2)))
        print('s',s,'eps',eps,'(level, max proper submodule, divergence submodule):',out)
