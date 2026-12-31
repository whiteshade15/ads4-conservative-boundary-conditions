"""Outside (H3): Phi_x = -c Phi_tt style (extra boundary energy, no extra field; closability fails). Is it boost-compatible? m(w)=c w^2+k."""
from mpmath import *
import numpy as np
def m(w,l): return 2*gamma((l+2+w)/2)*gamma((l+2-w)/2)*rgamma((l+1+w)/2)*rgamma((l+1-w)/2)
for l in (1,2):
    L=l*(l+1); best=1e9
    for c in np.linspace(-3,3,121):
        for k in np.linspace(-10,10,81):
            d=max(abs((c*w*w+k)*(c*(w+1)**2+k)-L+w*(w+1))/w**2 for w in (l+1.5,l+4.5,l+9.5,l+14.5)); best=min(best,d)
    print('l',l,'min over (c,k) of |m(w)m(w+1)-(L-w(w+1))|/w^2 :',best)
