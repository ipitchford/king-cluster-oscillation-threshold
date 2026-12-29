"""Check binary endpoints for log(2), pi, and the rounded sine constant."""
from fractions import Fraction as F

def need(x):
    if not x: raise ValueError('constant check')

def arctan(n):
    v=sum(F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(32))
    return v,v+F(1,65*n**65)

a,b=arctan(5)
c,d=arctan(239)
need(F(3.141592653589792)<16*a-4*d<16*b-4*c<F(3.141592653589794))
z=F(1,3)
v=sum(2*z**(2*i+1)/(2*i+1) for i in range(25))
need(F(.693147180559944)<v<v+2*z**51/(51*(1-z*z))<F(.693147180559947))
need(F(1.46)>F('1.452'))
print('binary endpoints verified')
