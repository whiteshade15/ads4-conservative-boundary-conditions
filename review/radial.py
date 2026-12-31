"""Radial facts with hypergeometric/gamma closed forms (independent of ../scripts), real non-integer w."""
from mpmath import *
import random
mp.dps=30; random.seed(1)
def R(w,l,x): y=sin(x); return y**(l+1)*hyp2f1((l+1-w)/2,(l+1+w)/2,l+mpf(3)/2,y*y)
def dR(w,l,x): return diff(lambda u:R(w,l,u),x)
def Rb(w,l): return sqrt(pi)*gamma(l+mpf(3)/2)*rgamma((l+2+w)/2)*rgamma((l+2-w)/2)
def dRb(w,l): return 2*sqrt(pi)*gamma(l+mpf(3)/2)*rgamma((l+1+w)/2)*rgamma((l+1-w)/2)
e=0
for l in (1,2,3,5):
  for _ in range(4):
    w=mpf(random.uniform(-6,6)); x=mpf(random.uniform(.2,1.4)); y,c=sin(x),cos(x); r,d=R(w,l,x),dR(w,l,x)
    chk=[diff(lambda u:R(w,l,u),x,2)-(l*(l+1)/y**2-w**2)*r,
      y*d+w*c*r-(w+l+1)*R(w+1,l,x), y*d-w*c*r-(l+1-w)*R(w-1,l,x),
      c*d-w*y*r-(l+1)*r/y+(w+l+1)*(w+l+2)/(2*l+3)*R(w+1,l+1,x), c*d-w*y*r+l*r/y-(2*l+1)*R(w+1,l-1,x),
      dRb(w,l)-(w+l+1)*Rb(w+1,l), dRb(w+1,l)-(l-w)*Rb(w,l),
      Rb(w,l)-R(w,l,pi/2-mpf(10)**-25), dRb(w,l)-dR(w,l,pi/2-mpf(10)**-9)*1]
    m=lambda w:dRb(w,l)/Rb(w,l)
    chk.append(m(w)*m(w+1)-(l*(l+1)-w*(w+1)))
    e=[max(abs(a)/(1+abs(r)+abs(d)),b) for a,b in zip(chk,e or [0]*20)]
print('ODE, 2.2a, 2.2b, alpha, gamma, 2.3a, 2.3b, R(b) closed form, R\'(b) (at b-1e-9), 2.4');print([nstr(v,3) for v in e])
