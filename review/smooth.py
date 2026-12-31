"""Second pass, item (e): is Z smooth at the centre whenever Phi is regular (y^(l+1) times smooth even)? Flat model (H is conformally a flat
ball, TT tensors are conformally covariant): homogeneous polynomial TT tensors of degree N on R^3. Map Z -> x^i x^j Z_ij must hit every
degree N+2 polynomial with only l>=2 parts (E_rr / Phi sector); its kernel must have the size of the q sector."""
import itertools, numpy as np
from math import comb
mon=lambda N:[(a,b,N-a-b) for a in range(N+1) for b in range(N+1-a)]
S=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]; sy=lambda i,j:S.index((min(i,j),max(i,j)))
for N in range(0,7):
    M=mon(N); M1=mon(N-1) if N else []; i1={m:k for k,m in enumerate(M1)}; M2=mon(N+2); i2={m:k for k,m in enumerate(M2)}
    n=len(M); con=np.zeros((n+3*len(M1),6*n)); X=np.zeros((len(M2),6*n))
    for k,m in enumerate(M):
        for i in range(3): con[k,sy(i,i)*n+k]=1
        for i,j in itertools.product(range(3),repeat=2):
            if m[i]>0: q=list(m); q[i]-=1; con[n+j*len(M1)+i1[tuple(q)],sy(i,j)*n+k]+=m[i]
            q=list(m); q[i]+=1; q[j]+=1; X[i2[tuple(q)],sy(i,j)*n+k]+=1
    u,s,vt=np.linalg.svd(con); r=(s>1e-9).sum(); Z=vt[r:].T
    rk=np.linalg.matrix_rank(X@Z,tol=1e-8); low=1 if N%2==0 else 3
    odd=sum(2*l+1 for l in range(2,N+2) if (N+1-l)%2==0)
    print('N',N,'dim TT',Z.shape[1],'rank xxZ',rk,'expected',comb(N+4,2)-low,'| kernel',Z.shape[1]-rk,'expected q sector',odd)
