"""Verification symbolique exacte (l, omega indeterminees) des identites radiales.
R''=(L/y^2-w^2)R, L=l(l+1), y=sin chi, c=cos chi, R=y^(l+1)(1+k y^2+...). Sortie attendue : que des 0 / True."""
from sympy import *
x,l,w,r0,r1=symbols('x l w r0 r1'); y,c=sin(x),cos(x); L=l*(l+1)
def D(T): # derivee modulo l'EDO ; T fonction lineaire de r0=R, r1=R'
    return diff(T,x)+diff(T,r0)*r1+diff(T,r1)*(L/y**2-w**2)*r0
def edo(T,w2,l2): return simplify(expand(D(D(T))-(l2*(l2+1)/y**2-w2**2)*T).rewrite(exp))
B=y*r1+w*c*r0; Bm=y*r1-w*c*r0; Al=c*r1-w*y*r0-(l+1)*r0/y; Ga=c*r1-w*y*r0+l*r0/y
print('EDO beta+',edo(B,w+1,l),' beta-',edo(Bm,w-1,l),' alpha',edo(Al,w+1,l+1),' gamma',edo(Ga,w+1,l-1))
# coefficients dominants en serie de Y=y
Y,k=symbols('Y k',positive=True)
k0=((l+1)**2-w**2)/(4*l+6)
R=1+k0*Y**2           # facteur Y^(l+1) sorti
Rp=lambda T:(l+1)*T/Y+diff(T,Y)   # dR/dy / Y^(l+1); R' = c dR/dy
c2=1-Y**2
print('serie EDO',simplify(((c2*((l+1)*l+2*0)/Y**2 + 0)-(l+1)+w**2-L/Y**2)+ k0*((l+3)*(l+2)-L)))
ser=lambda T,n: simplify(series(expand(T),Y,0,n+1).removeO().coeff(Y,n))
bB=Y*Rp(R)+w*R      # c factorise a l'ordre dominant
print('beta+ :',simplify(ser(bB,0)-(w+l+1)))
bA=c2*Rp(R)-w*Y*R-(l+1)*R/Y
print('alpha : ordre -1',ser(bA,-1),' ordre 1',simplify(ser(bA,1)+(w+l+1)*(w+l+2)/(2*l+3)))
bG=c2*Rp(R)-w*Y*R+l*R/Y
print('gamma :',simplify(ser(bG,-1)-(2*l+1)))
