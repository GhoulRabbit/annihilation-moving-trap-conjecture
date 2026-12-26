"""Rigorous upper bound from a heat evolution followed by a conditioned phase.

All inequalities in this calculation use integer or rational arithmetic.
Python 3, standard library. Run with assertions enabled.
"""
from fractions import Fraction as F
from math import factorial, comb, isqrt

D=10**36
s=F(17,25)
v=F(9,10)
T=1-s
w=v+s
lam=T/(2*w)

def atan_inv(n):
    lo=sum(F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(40))
    return lo,lo+F(1,81*n**81)
a,b=atan_inv(5)
c,d=atan_inv(239)
pi0,pi1=16*a-4*d,16*b-4*c

def root(q):
    y=isqrt(q.numerator*D**2//q.denominator)
    return F(y,D), F(y+1,D)

def term(coef,lo,hi):
    return coef*(hi if coef>=0 else lo)

# If u=-1/2+x then sqrt(2)*ell''(u)=(1+u^2/2)^(-1/2).
# The Taylor polynomial through degree 6 in u^2/2 is an upper bound.
# Integrate twice from x=0.  The constant and linear coefficients vanish.
coef=[F(0)]*15
for i in range(7):
    val=F((-1)**i*comb(2*i,i),8**i)
    for j in range(2*i+1):
        coef[j+2]+=val*comb(2*i,j)*(-F(1,2))**(2*i-j)/((j+1)*(j+2))
prefactor=pi1*root(F(1,2))[1]
A2=w/(4*v)
initial=prefactor*sum(term(coef[k],*root((A2**k)*v/k)) for k in range(2,len(coef)))
assert initial>0

# At y=i/H use p(y)=erf(y/sqrt(2)), bounded below by the integrated
# degree-125 Taylor polynomial of exp(-z^2/2), rounded outwards.
H=8192
M=8*H
A=int(D*root(2/pi1)[0])
den=[2*H*H*(j+1) for j in range(125)]
lo=[D//(2*j+1) for j in range(126)]
hi=[-((-D)//(2*j+1)) for j in range(126)]
def lower_p(i):
    x=i*i
    l,r=lo[125],hi[125]
    for k in range(124,-1,-1):
        l,r=lo[k]+((-x*r)//den[k]),hi[k]-(x*l//den[k])
    out=A*i*l//(D*H)
    assert 0<out<=D
    return out

def neglog_unit(u):
    # -log(u/D) = 2*atanh((D-u)/(D+u)), where D/2<=u<=D.
    assert D<=2*u<=2*D
    t=-((-D*(D-u))//(D+u))
    z=-((-t*t)//D)
    y=0
    for k in range(13,-1,-1):
        y=-((-D)//(2*k+1))-((-y*z)//D)
    rem=F(2,29*3**29)*F(9,8)
    return -((-2*t*y)//D)-((-rem*D)//1)
log2=neglog_unit(D//2)
def neglog(u):
    add=0
    while 2*u<D:
        u*=2
        add+=log2
    return add+neglog_unit(u)

def upper_factor(i):
    # Bound 1-exp(-lambda*y^2) by its odd-degree Taylor sum.
    num=lam.numerator*i*i
    denom=lam.denominator*H*H
    l=r=D
    for j in range(29,0,-1):
        l,r=D+((-num*r)//(denom*j)),D-(num*l//(denom*j))
    return D-l

# First cell: p(y)>=y/2 and 1-exp(-lambda*y^2)<=lambda*y^2.
assert A*5>3*D and F(A,D)*(1-F(1,2*H**2))>F(1,2)
assert 2*H==2**14
first=lam/H**3*(F(14*log2,3*D)+F(1,9))
# In each later cell use the left endpoint for the decreasing factor
# and the right endpoint for the increasing one.
mid=sum(upper_factor(i+1)*neglog(lower_p(i)) for i in range(1,M))
# Beyond 8, -log p <= 2(1-p) and the integral is at most 4 phi(8).
assert 2*lower_p(M)>D
assert sum(F(32**j,factorial(j)) for j in range(60)) > 10**13
tail=F(1,10**12)
rest=root(pi1*T/2)[1]*(first+F(mid,H*D*D)+tail)
total=initial+rest
def up(x):return -((-x*10**9)//1)
print("Denominator of printed bounds: 1000000000")
print("Initial entropy ratio, upper numerator:",up(initial))
print("Avoidance ratio, upper numerator:",up(rest))
print("Sum, upper numerator:",up(total))
assert total<F(358141,1000000)
print("At a common speed the two-to-one ratio is less than 0.358141.")

