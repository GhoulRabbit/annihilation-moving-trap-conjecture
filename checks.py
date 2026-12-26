"""Small independent tests for the moving-trap paper. Python 3, standard library."""
from fractions import Fraction as F
from itertools import product
from math import erfc, sqrt, log, log1p, pi
import json

out = {}
N = 4
sites = range(N)

def walk(v, r):
    return [(1-r)*v[i] + r*(v[(i-1)%N] + v[(i+1)%N])/2 for i in sites]

def target_test(z, p, a, b):
    # A backward recursion for at least one detected observation.
    f, future, w = [None]*len(z), [F(0)]*N, []
    for j in reversed(range(len(z))):
        skip = walk(future, b)
        f[j] = skip.copy()
        w.insert(0, p[j]*(1-skip[z[j]]))
        f[j][z[j]] += w[0]
        future = f[j]
    # Independent forward propagation of surviving probability, and a
    # last-observation sum without a no-hit constraint before the last hit.
    counter = 0
    for j in range(len(z)):
        for x in sites:
            u = [F(i == x) for i in sites]
            no_hit = u.copy()
            last = 0
            for k in range(j,len(z)):
                last += u[z[k]]*w[k]
                no_hit[z[k]] *= 1-p[k]
                u, no_hit = walk(u, b), walk(no_hit, b)
            assert f[j][x] == 1-sum(no_hit) == last
            counter += 1
        assert sum(f[j]) == sum(w[j:])
        counter += 1

    # Each player may stop at any date, with full observation of both
    # locations. Optimize their product payoff jointly and separately.
    V = [F(1)]*N
    M = [[F(1)]*N for i in sites]
    gain = F(0)
    for j in reversed(range(len(z))):
        cont = walk(V, a)
        wait = list(zip(*(walk(row,a) for row in zip(*(walk(row,a) for row in M)))))
        reward = [1+F(3,2)*u for u in f[j]]
        V = [max(reward[x],cont[x]) for x in sites]
        M = [[max(reward[x]*reward[y], reward[x]*cont[y],
                  cont[x]*reward[y], wait[x][y]) for y in sites] for x in sites]
        for x,y in product(sites, repeat=2):
            assert M[x][y] == V[x]*V[y]
            counter += 1
        for x in sites:
            if a == b:
                assert reward[x] == V[x]
                counter += 1
            gain = max(gain, V[x]-reward[x])
    return counter,gain

def stopping():
    count, cases, improving, gain = 0,0,0,F(0)
    for rest in product(sites, repeat=3):
        for tests in [(F(1),)*4, (F(1,2),F(2,3),F(1,4),F(3,5))]:
            for a,b in [(F(1,4), F(1,4)), (F(1,2),F(1,4)), (F(1,4), F(1,2))]:
                n,g = target_test((0,)+rest,tests,a,b)
                count += n
                cases += 1
                improving += int(g>0)
                gain = max(gain, g)
    assert gain > 0
    return dict(cases=cases, casesWithStrictGain=improving, maximumPayoffGain=str(gain), checks=count)

def reaction(state, event, hard):
    v = list(state)
    if event[0] == 'jump':
        i = event[1]
        if v[i] < 0:
            return state
        v[i] = 1-v[i]
        if hard:
            jlist = [j for j in range(6) if v[j] == v[i] and (j<3)!=(i<3)]
            if jlist:
                v[i] = v[max(jlist)] = -1
    else:
        _,i,j = event
        if v[i] >= 0 and v[i] == v[j]:
            v[i] = v[j] = -1
    return tuple(v)

def discrepant(lo, hi):
    return (sum(i!=j for i,j in zip(lo,hi)) == 1 and
            all(i==j or (i if k<3 else j)==-1 for k,(i,j) in enumerate(zip(lo,hi))))

def coupling():
    result = {}
    for hard in [False, True]:
        checks = 0
        events = [('jump',i) for i in range(6)]
        if not hard:
            events += [('ring',i,j) for i in range(3) for j in range(3,6)]
        for big in product((-1,0,1), repeat=6):
            if hard and any(k in big[:3] and k in big[3:] for k in (0,1)):
                continue
            for i in range(6):
                if big[i] < 0: continue
                little = big[:i]+(-1,)+big[i+1:]
                lo,hi = (little,big) if i<3 else (big,little)
                for e in events:
                    assert discrepant(reaction(lo,e,hard), reaction(hi,e,hard))
                    checks += 1
        result['immediate' if hard else 'pairClocks'] = checks
    return result

def algebra():
    count = 0
    for k in range(1,40):
        r = F(k,40)
        a,b = r*r,F(1)
        for j in range(1,500):
            q = F(j,500)
            cost = b*q-a*q/(1-q) if 1-q>=r else (1-r)**2
            gamma = min(a, 2*r*(1-r))
            assert 0 < cost <= (b-a)*q-gamma*q*q < (b-a)*q
            if 1-q>=r:
                assert (b-a)*q-cost == a*q*q/(1-q)
            count += 1
    return count

def simpson(f, x, y, n):
    step = (y-x)/n
    return (f(x)+f(y)+sum((2+2*(j%2))*f(x+j*step) for j in range(1,n)))*step/3

def cost_check(alpha,beta,b):
    # Integrate in the scaled coordinate x / sqrt(b), up to twelve.
    eq = sqrt(alpha/beta)
    def formula(x):
        q = erfc(x/sqrt(2))
        return ((sqrt(beta)-sqrt(alpha))**2 if 1-q < eq else
                beta*q-alpha*q/(1-q))
    def entropy(x):
        q = erfc(x/sqrt(2))
        if 1-q < eq:
            ap = bp = sqrt(alpha*beta)
            encounter = 0
        else:
            ap,bp = alpha/(1-q),beta*(1-q)
            encounter = -(bp-ap)*log1p(-q)
        return ap*log(ap/alpha)-ap+alpha+bp*log(bp/beta)-bp+beta+encounter
    u,v = 0.,12.
    for _ in range(65):
        mid = (u+v)/2
        if 1-erfc(mid/sqrt(2)) < eq: u=mid
        else: v=mid
    def integrate(f,n):
        return 2*sqrt(b)*(simpson(f,0,u,n)+simpson(f,u,12,n))
    raw = integrate(formula,4096)
    other = integrate(entropy,8192)
    trap = (beta-alpha)*sqrt(8*b/pi)
    gamma=min(alpha,2*sqrt(alpha)*(sqrt(beta)-sqrt(alpha)))
    bound=trap-(2-sqrt(2))*gamma*sqrt(8*b/pi)
    assert abs(raw-other)<1.e-8 and 0 < raw <= bound < trap
    if beta == 2*alpha: assert abs(bound/trap-(9-6*sqrt(2))) < 1.e-14
    return dict(alpha=alpha,beta=beta,b=b,optimizedCost=round(raw,9),
                entropyIntegral=round(other,9),explicitBound=round(bound,9),trapCost=round(trap,9))

out['oneParticle'] = coupling()
out['stopping'] = stopping()
out['algebra'] = algebra()
out['rational'] = out['algebra'] + out['stopping']['checks']
out['integrals'] = [cost_check(*v) for v in
    [(0.01,1,1),(0.25,1,1),(0.5,1,1),(0.9,1,1),(1,2,0.25),(1,2,4)]]
# Version 2, equations for the initial cost and the forced flow.
def extension():
    from math import comb
    checks = 0
    # For a prescribed infinitesimal change z in charge, minimize
    # the Poisson entropy Hessian over the changes x,y with x-y=z.
    for i,j,k,l in product(range(1,7),range(1,8),range(-5,6),range(-3,4)):
        a,b,z,h=F(i,4),F(j,5),F(k,3),F(l,7)
        x,y = a*z/(a+b)+h, -b*z/(a+b)+h
        assert x-y == z
        assert x*x/a+y*y/b == z*z/(a+b)+(1/a+1/b)*h*h
        p = F(i,7)
        assert (z/2)**2*(1/p+1/(1-p)) == z*z/(1-(2*p-1)**2)
        checks += 1

    # Differentiate the products in the weighted current equation.
    # Each tuple contains a function and its first two spatial derivatives.
    for i,j,k,l in product(range(1,6),range(-4,5),range(-3,4),range(-2,3)):
        w,wx,wxx=F(i,7),F(j,3),F(k,5)
        v,vx,vxx=F(l,7),F(j+k,9),F(j-i,2)
        t,tx=F(k-l,6),F(j+l,3)
        r=wx/w
        rx=wxx/w-r*r
        z,zx,zxx=w*v,wx*v+w*vx,wxx*v+2*wx*vx+w*vxx
        rhs=zxx/2-(rx*z+r*zx)-(wx*t+w*tx)+(wxx/w)*z/2+r*w*t
        assert rhs == w*(vxx/2-tx)
        checks += 1

    # The lazy nearest-neighbour heat kernel has variance n/2.
    # At mesh sqrt(2*a/n), the discrete variational value is
    # sqrt(2*a/n)/(2*sum p_n(j)^2). Its square divided by a is rational.
    heat=[]
    for n in (1,4,16,64,256,1024,4096):
        denom=4**n
        norm2=F(comb(4*n,2*n),denom**2)
        if n<=256:
            assert sum(comb(2*n,k)**2 for k in range(2*n+1)) == comb(4*n,2*n)
            checks += 1
        value2 = F(1,2*n)/(norm2**2)
        # Wallis integral bounds from I_(4n+1) < I_(4n) < I_(4n-1)
        # give 1 < value2/pi < 1 + 1/(4n). Enclose pi by Machin's formula.
        def atan(x):
            low=sum(F((-1)**j,(2*j+1)*x**(2*j+1)) for j in range(14))
            return low,low+F(1,29*x**29)
        a0,a1=atan(5)
        b0,b1=atan(239)
        assert 16*a1-4*b0 < value2 < (16*a0-4*b1)*(1+F(1,4*n))
        checks += 1
        heat.append(dict(n=n, coefficientAtRateOne=round(sqrt(float(value2)),10)))
    return dict(rationalChecks=checks,heat=heat)

out['extension'] = extension()
out['rational'] += out['extension']['rationalChecks']
if __name__=='__main__':
    import sys
    if '--verify' in sys.argv:
        from pathlib import Path
        import subprocess
        here=Path(__file__).resolve().parent
        if not __debug__: raise RuntimeError("Assertions must be enabled")
        expected=json.loads((here/'results.json').read_text('utf-8-sig'))
        assert expected == out
        result=subprocess.check_output([sys.executable,str(here/'cost.py')],text=True)
        assert result.strip().splitlines()==(here/'cost.txt').read_text('utf-8-sig').strip().splitlines()
        print('All checks passed.')
        print('One-label transitions',sum(out['oneParticle'].values()))
        print('Rational checks',out['rational'])
        print(result.strip())
    else:
        print(json.dumps(out,indent=2))

