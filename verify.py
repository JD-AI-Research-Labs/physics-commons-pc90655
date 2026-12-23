"""Exact certificate for the square-lattice Hubbard estimate. Python 3.9+."""
import math
import subprocess
import tempfile
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
R, T = 72, 10**18
U, c = Q(147, 10), Q(64, 1000)
eps = Q(3, 10**8)
E = ((1, 0), (-1, 0), (0, 1), (0, -1))


def sub(a, b):
    return a[0]-b[0], a[1]-b[1]


def orbit(a):
    x, y = map(abs, a)
    return max(x, y), min(x, y)


def pairs(n):
    for x in range(n+1):
        for y in range(x+1):
            yield x, y


def sq(a):
    return sum(x*x for x in a)


def mult(a):
    x, y = a
    return 4 if x == y or not y else 8


def discrete():
    raw = (HERE / 'weights.txt').read_bytes()
    lines = raw.decode('ascii').splitlines()
    assert len(lines) == len(list(pairs(R)))
    assert all(s.isdigit() and len(s) <= 18 for s in lines)
    H = dict(zip(pairs(R), (Q(int(s), T) for s in lines)))
    assert H[(0, 0)] == 0
    assert all(0 < z <= Q(1, 10) for a, z in H.items() if sq(a))
    with tempfile.TemporaryDirectory() as tmp:
        exe = str(Path(tmp) / 'stars')
        subprocess.run(['c++', '-O3', '-std=c++17',
                        str(HERE / 'stars.cpp'), '-o', exe], check=True)
        data = subprocess.run([exe], input=raw, stdout=subprocess.PIPE,
                              check=True).stdout.split()
    points = list(pairs(2*R+1))[1:]
    assert len(data) == len(points)
    assert all(s.isdigit() and 0 <= int(s) < T for s in data)
    return H, dict(zip(points, (Q(int(s), T) for s in data)))


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    # c <= c_v(U) is equivalent to A(U) <= 1/c - 4c.
    w = 1/c-4*c-U/2
    assert w > 0 and w*w >= U*U/4+6
    assert Q(1, 2)-4/U**2 > Q(48, 100)
    H, M = discrete()
    R0 = 180
    lam = Q(R0, R0-1)**2
    B1 = Q(22, 7)*R0**2*lam
    p = 1/lam

    def H0(a):
        return H.get(orbit(a), Q(0))

    def tilde(a):
        return Q(R0**2, R0**2+sq(a))**2

    def h(a):
        return H0(a)+eps*tilde(a) if sq(a) else Q(0)

    def factor(a):
        return lam**(1+math.isqrt(sq(a)-1)) if sq(a) else Q(1)

    h1 = h((1, 0))
    assert p >= c and 1-2*c*h1 > 0
    for a in H:
        for v in E:
            b = sub(a, v)
            if sq(b):
                assert h(b) >= c*h(a)

    def star(a, k, shift):
        ws = []
        for v in E:
            b = sub(a, v)
            if not sq(b):
                continue
            t = H0(a)/(1+h1*(k-2*c+(1+(sq(b) == 1))*H0(b)/H0(a)))
            ws.append(t*(factor(b) if shift else 1))
        return math.ceil(mult(a)*(sum(ws)+max(ws))*T)

    compact = Q(sum(star(a, p, True) for a in H if sq(a)), T)
    endcost = Q(sum(star(a, 1, False) for a in H if sq(a)), T)
    chi = 1/(1+2*h1*(p-c))
    lin = 8+96*lam/R0**2+2*compact
    quad = 80*B1*lam*chi
    eta = U+8*c-lin-eps*quad
    endcost += 5*eps*B1/(1+h1*(1+p-2*c))
    gap = U/2+4*c-4-endcost
    assert gap > Q(41, 100) and eta > Q(338, 1000)
    vals = []
    for a in M:
        lhs = 2*sum(H0(sub(a, v)) for v in E)+(sq(a) == 1)+M[a]
        nu = (lhs-(U+8*c)*H0(a))/(eps*tilde(a))
        vals.append((nu, a))
    worst, site = max(vals)
    assert worst < Q(271, 1000) and worst < eta
    print("Nonzero displacement classes checked:", len(M))
    print("Worst normalized excess at", site)
    print("Tail allowance, lower millionths:", math.floor(eta*10**6))
    print("Compact excess, upper millionths:", math.ceil(worst*10**6))
    print("Endpoint cost, upper millionths:", math.ceil(endcost*10**6))
    print("Charge cost at 14.7, lower millionths:", math.floor(gap*10**6))
    print("PASS: delta_+ and delta_- >= 0.41 + 0.48 (U - 14.7).")


if __name__ == "__main__":
    main()
