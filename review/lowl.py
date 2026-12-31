"""s=2, l=1: Z_AB=-(1/2)Z_rr g_AB forces (comp A of div) p'+3cot p = Phi/(2y^4), q'+3cot q=0, with p=Phi'/(L y^2). Leading behaviour a y^2."""
from sympy import *
y,a,C=symbols('y a C'); Phi=a*y**2; p=diff(Phi,y)/(2*y**2)
print('l=1,s=2: lhs-rhs at leading order:',simplify(diff(p,y)+3*p/y-Phi/(2*y**4)),' => a=0;  q=C/y^3 but q=O(1) => q=0 => Phi_t=0')
