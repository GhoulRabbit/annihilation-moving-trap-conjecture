"""A certified enclosure of the cost integral at a two-to-one ratio.
Use Python 3 without -O.  The result bounds the explicit variational
upper bound. It does not locate the unknown survival exponent from below.
"""
from fractions import Fraction as F
from math import factorial, isqrt

# atan on (0,1). Consecutive alternating partial sums are exact bounds.
def atan_inv(n):
    lower = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(40))
    return lower, lower+F(1,81*n**81)
def root(x):
    return isqrt(x.numerator*B**2//x.denominator)
B=10**36
s,t=atan_inv(5)
u,v=atan_inv(239)
Alo=root(2/(16*t-4*u))
Ahi=root(2/(16*s-4*v))+1
D=isqrt(2*B*B)
assert 79*B < 100*Alo < 100*Ahi < 80*B
assert D*D <= 2*B*B < (D+1)**2

# At y=i/H, put p=1-q(y)=sqrt(2/pi)*y*integral_0^1 exp(-z x^2) dx.
# z=y^2/2.  Truncating exp(-s) after degrees 125 and 124 gives
# lower and upper bounds for all s>=0 by Taylor's integral remainder.
# Horner with alternating signs. Fractions are rounded outwards at
# every operation. All the arrays are scaled by B.
H=8192
N=8*H
den=[2*H**2*(j+1) for j in range(125)]
lo=[B//(2*j+1) for j in range(126)]
hi=[-((-B)//(2*j+1)) for j in range(126)]
def interval(i):
    i2=i*i
    # Maintain the ordered endpoints after each subtraction.
    l,r=0,hi[125]
    for j in range(124,-1,-1):
        l,r=lo[j]+((-i2*r)//den[j]),hi[j]-(i2*l//den[j])
    l=max(0,Alo*i*l//(B*H))
    r=min(B,-((-Ahi*i*r)//(B*H)))
    assert 0<=l<=r<=B
    # The integrand as a function of p is constant 3/2-sqrt(2) up to
    # p=1/sqrt(2), then nonincreasing 3/2-p-1/(2p).
    below=3*B//2-(D+1) if 2*r*r<=B*B else 3*B//2-r+((-B*B)//(2*r))
    above=3*B//2-D if 2*l*l<=B*B else 3*B//2-l-(B*B//(2*l))
    assert below<=above
    return below,above
L=R=0
for i in range(N+1):
    a,b=interval(i)
    m=1 if i in (0,N) else 2
    L+=m*a
    R+=m*b
# The integrand G on [0,infinity) is continuously differentiable.
# Its derivative has Lipschitz constant <=4: |p'|, |p''|<=1 and
# |dG/dp|<=1/2, |d^2G/dp^2|<=2 sqrt(2) wherever defined on [0,1].
err=F(8*4,12*H**2)
# G <= q/2. Integral from 8 on <= phi(8) <= exp(-32) < 10^-13.
assert sum(F(32**j,factorial(j)) for j in range(60)) > 10**13
lower=2*(F(L,2*B*H)-err)*B/Ahi
upper=2*(F(R,2*B*H)+err+F(1,10**13))*B/Alo
assert F(3770615,10**7)<lower<upper<F(3770618,10**7)
print("Trapezoid subintervals:",N)
print("Lower integer numerator, denominator 10^9:",lower*10**9//1)
print("Upper integer numerator, denominator 10^9:",-((-upper)*10**9//1))
print("Integral divided by the trap cost is in (0.3770615, 0.3770618).")
