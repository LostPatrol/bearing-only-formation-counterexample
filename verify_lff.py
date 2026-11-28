#!/usr/bin/env python3
"""Exact certificate for the five-agent BOFC counterexample."""
import itertools
import sympy as s

P = {i: s.Matrix(x) for i,x in enumerate([(1,-2),(-2,-1),(-2,1),(1,2),(-1,1)],1)}
LFF = [(2,1),(3,1),(3,2),(4,1),(4,3),(5,4),(5,2)]
EDGES = LFF + [(3,5)]

def matrix(edges):
    J = s.zeros(6)
    for i,j in edges:
        if i < 3:
            continue
        d = P[j]-P[i]
        r2 = d.dot(d)
        M = (s.eye(2)-d*d.T/r2)/s.sqrt(r2)
        a = 2*(i-3)
        J[a:a+2,a:a+2] -= M
        if j >= 3:
            b = 2*(j-3)
            J[a:a+2,b:b+2] += M
    return J.applyfunc(s.simplify)

assert len({tuple(p) for p in P.values()}) == 5
for i in (3,4,5):
    old = [j for k,j in LFF if k == i]
    assert len(old)==2 and all(j<i for j in old)
    neighbors = [j for k,j in EDGES if k == i]
    for j,k in itertools.combinations(neighbors,2):
        assert s.det(s.Matrix.hstack(P[j]-P[i], P[k]-P[i])) != 0
J0 = matrix(LFF)
J = matrix(EDGES)
for i in range(0,6,2):
    D = J0[i:i+2,i:i+2]
    assert D[0,0] < 0 and s.simplify(D.det()) > 0
cert = -27*s.sqrt(10)/100000-3*s.sqrt(5)/40000
actual = s.simplify(J.det())
assert s.simplify(actual-cert)==0 and actual < 0
print('All target noncollinearity checks passed.')
print('Original LFF: diagonal blocks negative definite; block lower triangular.')
print('Augmented Jacobian:'); print(J)
print('Exact determinant:',actual)
print('Six-dimensional characteristic polynomial has a positive real root: det(-J)<0 and leading coefficient +1.')
print('PASS')
try:
    import numpy as np
    print('Floating-point eigenvalues (illustration only):',np.linalg.eigvals(np.array(J,float)))
except ImportError:
    pass
