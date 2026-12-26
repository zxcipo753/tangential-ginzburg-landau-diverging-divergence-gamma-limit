#!/usr/bin/env python3
"""Finite checks only. Python 3.8+, standard library, one process.
Run python3 verify.py --stress for an extra 60 s search.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
from fractions import Fraction as F
from math import sin, cos, hypot, pi
from random import Random
import sys
from time import monotonic


def sub(p, q):
    return (p[0]-q[0], p[1]-q[1])


def det(p, q):
    return p[0]*q[1]-p[1]*q[0]


def flux(p):
    x, y = p
    return ((2*x**3/3-x, y-2*y**3/3),
            (-2*y**3/3, -2*x**3/3), x*x-y*y, 2*x*y)


def point(t):
    return ((1-t*t)/(1+t*t), 2*t/(1+t*t))


def cost(d2):
    return d2**2/6*(1-d2/6)


def exact():
    # Degree <= 12 in EACH parameter after clearing (1+s^2)^6 (1+t^2)^6.
    pts = [point(F(i, 3)) for i in range(-6, 7)]
    for p in pts:
        x, y = p
        A, B, a, b = flux(p)
        assert x*x+y*y == 1
        assert (-(2*x*x-1)*y, (1-2*y*y)*x) == (-a*y, a*x)
        assert (-2*y*y*x, 2*x*x*y) == (-b*y, b*x)
        for q in pts:
            C, D, c, d = flux(q)
            L, M = sub(C,A), sub(D,B)
            s = sum(v*v for v in sub(p,q))
            assert det(L,M) == cost(s) >= s*s/18
            f2, r2 = F(0), F(0)
            for j in range(2):
                fwd = a*M[j]-b*L[j]
                rev = -c*M[j]+d*L[j]
                f2 += fwd**2
                r2 += (fwd-rev)**2
            z = s/4
            assert f2 == s**2*(1-4*z*(5-3*z)/9) <= s**2
            assert r2 == s**3*(1-2*z)**2/9 <= s**3/9
    # Integral A_i dB_j / pi in the (cos,sin) basis, modes 1 and 3.
    A = [[(-F(1,2),0),(F(1,6),0)],[(0,F(1,2)),(0,F(1,6))]]
    B = [[(0,-F(1,2)),(0,F(1,6))],[(-F(1,2),0),(-F(1,6),0)]]
    for i in range(2):
        for j in range(2):
            assert sum(n*det(u,v) for n,u,v in zip((1,3),A[i],B[j])) == F(i==j,3)
    # Core GL / pi for f(s)=s (0<=s<=1), angular winding one.
    assert 2*F(1,2)+F(1,2)*(F(1,2)-2*F(1,4)+F(1,6)) == F(13,12)
    print("Exact: 13x13 rational determinant grid, tangent derivatives, moments and core OK.")


def refine():
    # Over-approximate the two nonnegative terms of |K|^2/chord^4 separately.
    # Bisect a suspect interval only after testing a concrete midpoint exactly.
    # At 12 bisections use the joint polynomial to remove interval dependence.
    todo = [(F(0),F(1),0)]
    splits = eliminated = 0
    while todo:
        lo,hi,depth = todo.pop()
        ub = hi*max((1-2*lo)**2,(1-2*hi)**2)/9 + (1-lo)*(1-2*lo/3)**2
        if ub <= 1:
            continue
        z = (lo+hi)/2
        val = z*(1-2*z)**2/9 + (1-z)*(1-2*z/3)**2
        assert val == 1-4*z*(5-3*z)/9 <= 1
        if depth < 12:
            todo.extend([(lo,z,depth+1),(z,hi,depth+1)])
            splits += 1
        else:
            assert 1-4*lo*(5-3*hi)/9 <= 1
            eliminated += 1
    print("Exact interval refinement: %d splits, %d joint bounds, no counterexample." %
          (splits,eliminated))


def translation_test():
    # A periodic test of the integrated interaction identity (3.3). For a normalized average
    # on [0,2*pi]^2 use centered translates of cos(k.x) and its derivative.
    # z=(cos(k1*t),sin(k1*t)) is sampled on the rational circle. For a cosine
    # mode the coefficients of T_t are (0,2*(z[0]-1)/k1), against (cos,sin).
    for k1 in (-7,-1,0,2,3):
        for k2 in (-4,0,1,8):
            for P in [(3,-5),(0,1),(1,0)]:
                for H in [(-2,7),(1,0),(0,1)]:
                    for i in range(-3,4):
                        c,s = point(F(i,3)) if k1 else (F(1),F(0))
                        lhs = ((c-1)**2+s*s)*det(P,H)/2
                        a = -(k1*P[0]+k2*P[1])
                        b = -(k1*H[0]+k2*H[1])
                        T = 2*(c-1)/k1 if k1 else F(0)
                        assert lhs == (a*H[1]-b*P[1])*T/2
    print("Exact: periodic translation test on individual modes OK.")


def vortex(n):
    # Midpoint quadrature in polar coordinates, r=t and r=1/t.
    # Evaluate det from A,B directly, with q=e_theta and translation (1,0).
    total = 0.
    for i in range(2*n):
        a = pi*(i+.5)/n
        x,y = cos(a),sin(a)
        A,B,_,_ = flux((-y,x))
        for j in range(n):
            t = (j+.5)/n
            for r,w in ((t,t),(1/t,1/t**3)):
                z = hypot(1+r*x,r*y)
                C,D,_,_ = flux((-r*y/z,(1+r*x)/z))
                total += w*det(sub(C,A),sub(D,B))
    return total*pi/n**2


def rational_near(p):
    # Choose the stereographic chart with denominator >=1 to avoid the pole.
    x,y = map(F,p)
    s = 1 if x >= 0 else -1
    u,v = point(y/(1+s*x))
    return (s*u,v)


def replay(p,q):
    # Floating trigonometric pairs need not be exactly on the circle.
    # Reconstruct nearby unit points rationally and recompute from the fluxes.
    p,q = rational_near(p),rational_near(q)
    A,B,a,b = flux(p)
    C,D,c,d = flux(q)
    L,M = sub(C,A),sub(D,B)
    s = sum(h*h for h in sub(p,q))
    assert s > 0 and det(L,M) == cost(s) >= s*s/18
    f2 = sum((a*M[j]-b*L[j])**2 for j in range(2))/s**2
    r2 = sum(((a+c)*M[j]-(b+d)*L[j])**2 for j in range(2))/s**3
    assert f2 <= 1 and r2 <= F(1,9)
    return (float(s)**.5,float(f2)**.5,float(r2)**.5)


def stress():
    # Counterexample search: try to break the signed source cancellation,
    # the fourth-power lower bound or straight-jump exclusion. Skip very small
    # chords for ratios in floating point. The grid and refinement are separate.
    rng = Random(20261226)
    start = monotonic()
    count = 0
    worst = [0.,0.,0.]
    samples = [None,None]
    while monotonic()-start < 60:
        for i in range(4096):
            t = rng.uniform(-pi,pi)
            gap = (rng.uniform(-pi,pi), pi-10**rng.uniform(-8,-1),
                   10**rng.uniform(-3,-.2), pi-2*t)[i%4]
            p = (cos(t),sin(t))
            q = (cos(t+gap),sin(t+gap))
            A,B,a,b = flux(p)
            C,D,c,d = flux(q)
            L,M = sub(C,A),sub(D,B)
            dist = hypot(*sub(p,q))
            err = abs(det(L,M)-cost(dist*dist))
            assert err < 2e-14
            if dist < .0001:
                continue
            dif = [a*M[j]-b*L[j] for j in range(2)]
            rem = [(a+c)*M[j]-(b+d)*L[j] for j in range(2)]
            f,r = hypot(*dif)/dist**2,hypot(*rem)/dist**3
            assert hypot(*dif) <= dist**2+2e-14
            assert hypot(*rem) <= dist**3/3+2e-14
            if f>worst[1]:
                samples[0]=(p,q)
            if r>worst[2]:
                samples[1]=(p,q)
            if i%4 == 3:  # normal e2, equal normal components
                assert hypot(L[1],M[1])+1e-13 >= dist**3/18
            worst = [max(worst[0],err), max(worst[1],f), max(worst[2],r)]
            count += 1
    print("Stress: %.2fs, %d pairs, floating maxima (abs error, quadratic ratio, cubic ratio) =" %
          (monotonic()-start,count),worst)
    for pair in samples:
        print("Exact replay on nearby rational circle points (chord, quadratic ratio, cubic ratio):",
              replay(*pair))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    exact()
    refine()
    translation_test()
    for n in [48,96,192]:
        val = vortex(n)
        print("Vortex n=%d: %.10f, absolute error %.3g" % (n,val,abs(val-pi/3)))
    assert abs(val-pi/3)<.001
    if "--stress" in sys.argv:
        stress()
    print("PASS. No verification of compactness, limits or PDE arguments by this script.")
