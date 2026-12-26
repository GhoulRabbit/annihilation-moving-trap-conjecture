"""Additional exact finite checks for Sections 12-15. Standard library only."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, comb
from pathlib import Path
import subprocess
import sys

def history(events, reset=None, delete=()):
    """Two sites, three A labels, three B labels, instantaneous reaction."""
    pos = [0, 0, 0, 1, 1, 1]
    alive = set(range(6)).difference(delete)
    red = lambda i: i < 3
    life = [0]*6
    visitors = set()
    blue = []
    for t, i in enumerate(events):
        if t == 1 and reset is not None:
            # Red set aside after the first jump.
            assert reset in alive
            alive.remove(reset)
        if t >= 1:
            visitors.update(j for j in alive if j>=3 and pos[j]==0)
        blue.append(frozenset(j for j in alive if j>=3))
        for j in alive:
            life[j] += 1
        pos[i] ^= 1
        if i in alive:
            if t>=1 and i>=3 and pos[i]==0: visitors.add(i)
            cand = [j for j in alive if red(i)!=red(j) and pos[j]==pos[i]]
            if cand:
                alive.remove(i)
                alive.remove(max(cand))
    return life, visitors, blue

def lifetimes():
    count, rotated, longest = 0, 0, 0
    for events in product(range(6),repeat=6):
        # Select a red known to be alive after the first jump.
        reset = 1 if events[0]==0 else 0
        old, _, live0 = history(events)
        new, visit, live1 = history(events,reset)
        assert all(x<=y and len(y-x)<=1 for x,y in zip(live0,live1))
        delta = [new[j]-old[j] for j in range(3,6)]
        assert min(delta)>=0
        assert sum(delta)==sum(len(y-x) for x,y in zip(live0,live1))<=5
        moved = sum(d>0 for d in delta)
        rotated += int(moved>1)
        longest = max(longest,moved)
        for h in range(1,6):
            assert h*sum(d>h for d in delta)<=5
        # Delete every blue visitor from the initial condition.
        _, remaining, live2 = history(events,reset,visit)
        assert not remaining
        assert all(x<=y for x,y in zip(live2,live1))
        count+=1
    assert longest>1 and rotated>0
    return count,rotated,longest

def phases():
    count = 0
    for ia,ib,k,l,m in product(range(1,5),range(1,5),range(-5,6),range(-5,6),range(-3,4)):
        a,b,u,v,h = Q(ia,3),Q(ib,2),Q(k,4),Q(l,3),Q(m,2)
        psi = lambda x: (a if x>0 else b)*x
        D,W = v-u,abs(v)+abs(u)
        gamma = (abs(psi(u))+abs(psi(v)))/W if W else a
        assert min(a,b)<=gamma<=max(a,b)
        assert gamma*D == psi(v)-psi(u)
        actual = h*min(abs(u),abs(v)) if u*v>0 else 0
        sign = 1 if u>=0 else -1
        J = sign*(actual-h*abs(u))
        H = J/D if D else 0
        assert J == H*D and H*H*W<=2*h*h*abs(u)
        multiplier = min(1,abs(u)/abs(v)) if v else 0
        assert h*h*multiplier**2*abs(v)<=h*h*abs(u)
        count += 1
    return count

def poisson():
    count=0
    for n in range(19):
        for i in range(n+1):
            for beta in [Q(1,3),Q(7,4),Q(4,1)]:
                assert comb(n,i)*beta**n/factorial(n)==(
                    beta**i/factorial(i)*beta**(n-i)/factorial(n-i))
                assert Q(factorial(n),factorial(n-i))/beta**i*beta**n/factorial(n)==(
                    beta**(n-i)/factorial(n-i))
                count+=1
    return count

if __name__=="__main__":
    if not __debug__: raise RuntimeError("Assertions must be enabled.")
    full = "--verify" in sys.argv
    root = Path(__file__).resolve().parent
    if full:
        subprocess.run([sys.executable,str(root/"checks.py"),"--verify"],check=True)
    count, rotated, longest = lifetimes()
    report = "\n".join((
        f"Six-jump histories: {count}",
        f"Histories extending more than one B lifetime: {rotated}",
        f"Maximum number of B lifetimes extended: {longest}",
        f"Paired Poisson change-of-count identities: {poisson()}",
        f"Two-phase and control identities: {phases()}"
    ))
    if full:
        assert report == (root/"fixed.txt").read_text("utf8").strip()
    print(report)

