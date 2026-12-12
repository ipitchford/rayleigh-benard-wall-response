# Supplied with the original submission; reproduced unchanged apart from this header.
# SPDX-License-Identifier: MIT
"""Reproducible local checks for the wall response and spectral-gap construction.
Run python3 check.py in evidence/. No network, RNG or external data.
"""
from collections import Counter
from fractions import Fraction as Q
from math import log
import platform
import mpmath as m
import sympy as sp

m.mp.dps = 70
print("Python",platform.python_version(),"mpmath",m.__version__,"SymPy",sp.__version__)
print("Numerical precision",m.mp.dps,"decimal digits")

def p(d,z,H):
    return m.sinh(d*(H-z))/m.sinh(d*H)

def divdiff(func,a,b):
    if a == b:
        return m.diff(func,a)
    return (func(b)-func(a))/(b-a)

def moment_matrix(H,a,b):
    diag=divdiff(lambda d:d*m.coth(d*H),a,b)
    off=-divdiff(lambda d:d/m.sinh(d*H),a,b)
    return m.matrix([[diag,off],[off,diag]])

def moment_integrals(H,a,b):
    """Check both entries and the two source kernels in the first row."""
    M=moment_matrix(H,a,b)
    for j in (0,1):
        direct=(a+b)*m.quad(lambda z:p(a,z,H)*p(b,z if j==0 else H-z,H),[0,H])
        yield abs(M[0,j]-direct)
    for y in (m.mpf('0.0001'),H*m.mpf('0.66')):
        for derivative in (False,True):
            def piece(z):
                if z < y:
                    g=m.sinh(b*z)
                    h=-b*m.cosh(b*(H-y)) if derivative else m.sinh(b*(H-y))
                else:
                    g=m.sinh(b*(H-z))
                    h=b*m.cosh(b*y) if derivative else m.sinh(b*y)
                return p(a,z,H)*g*h/(b*m.sinh(b*H))
            def trace(d):
                if derivative:
                    return -d*m.cosh(d*(H-y))/m.sinh(d*H)
                return p(d,y,H)
            target=-divdiff(trace,a,b)
            direct=(a+b)*m.quad(piece,[0,y,H])
            yield abs(target-direct)

errors=[]
for H in (6,24):
    for a in map(m.mpf,('0.5','2')):
        for b in (a,a+m.mpf('1e-14'),m.mpf(30)):
            errors.extend(moment_integrals(H,a,b))
print("Real moment and source quadratures:",len(errors),"max absolute error",m.nstr(max(errors),8))
assert len(errors)==72 and max(errors)<m.mpf("1e-40")

def responses(H,a,s,j,component):
    """A vertical sine or horizontal cosine force. Two different inversions."""
    b=m.sqrt(a*a+s)
    l=m.pi*j/H
    amp=a*a if component=='vertical' else -1j*a*l
    # Solve the two harmonic moment equations for q.
    q0=amp/(b*b+l*l)
    moment=l/(a*a+l*l)
    rhs=-(a+b)*q0*m.matrix([moment,(-1)**(j+1)*moment])
    g=m.lu_solve(moment_matrix(H,a,b),rhs)
    def via_moments(z):
        def corr(y):
            return -divdiff(lambda d:p(d,y,H),a,b)/(a+b)
        return q0*m.sin(l*z)/(a*a+l*l)+g[0]*corr(z)+g[1]*corr(H-z)

    # Direct fourth-order solution from the two roots, using both endpoints.
    # At a double root the second exponential is replaced by z exp(-a z).
    def particular(z):
        return amp*m.sin(l*z)/((a*a+l*l)*(b*b+l*l))
    def basis(z):
        f=lambda y:m.exp(-a*y)
        h=(lambda y:y*m.exp(-a*y)) if s==0 else (lambda y:m.exp(-b*y))
        return [f(z),h(z),f(H-z),h(H-z)]
    mat=[]
    target=[]
    for z in (0,H):
        mat.extend([basis(z),[m.diff(lambda r:basis(r)[i],z) for i in range(4)]])
        target.extend([-particular(z),-m.diff(particular,z)])
    c=m.lu_solve(m.matrix(mat),m.matrix(target))
    def direct(z):
        return particular(z)+sum(x*y for x,y in zip(c,basis(z)))
    return [abs(via_moments(z)-direct(z)) for z in
            (m.mpf(0),m.mpf("1e-4"),m.mpf(H)/7,H*m.mpf('0.71'),H-m.mpf('0.02'),m.mpf(H))]

comparisons=[]
for H in (8,21):
    for a in map(m.mpf,('0.5','1.75')):
        for s in (m.mpf(0),m.mpf('1e-12'),m.mpf(15),m.mpc(1,3),m.mpc('0.01',-100)):
            for j in (3,4):
                for component in ('vertical','horizontal'):
                    comparisons.extend(responses(H,a,s,j,component))
print("Clamped solutions: 80 cases at 6 heights,",len(comparisons),
      "values, max absolute discrepancy",m.nstr(max(comparisons),8))
assert len(comparisons)==480 and max(comparisons)<m.mpf("1e-40")

# Signed ordered quadruples by convolution, including both signs in every slot.
for J in range(1,33):
    terms=[sgn*5**j for j in range(1,J+1) for sgn in (-1,1)]
    pairs=Counter(a+b for a in terms for b in terms)
    fourth=Q(sum(v*pairs[-i] for i,v in pairs.items()),16)
    assert Q(pairs[0],4)==Q(J,2)
    assert fourth==Q(3*J,8)+Q(3*J*(J-1),4)
print("Exact lacunary second and fourth moments verified for 1 <= J <= 32.")

x,y,z=sp.symbols('X Y Z',real=True)
def zero(expr):
    assert sp.simplify(expr)==0,expr
B=z*sp.sinh(z)
zero(B.subs(z,0))
zero(sp.diff(B,z).subs(z,0))
zero(sp.diff(B,z,4)-2*sp.diff(B,z,2)+B)
W=sp.Function("W")(x)
f=sp.Function("f")(y)
G=sp.Function("G")(y)
al=sp.Function("alpha")(z)
H=f+al*G.diff(y)
U=[sp.Integer(0),-W*al.diff(z)*G,W*H]
axes=(x,y,z)
def div(vec):
    return sum(u.diff(i) for i,u in zip(axes,vec))
def adv(vec,phi):
    return sum(u*phi.diff(i) for i,u in zip(axes,vec))
zero(div(U))
zero(adv(U,W))
zero(adv(U,U[2])-W**2*al.diff(z)*(H*G.diff(y)-G*H.diff(y)))
phi=sp.Function("phi")(x,y,z)
zero(div([phi.diff(z),sp.Integer(0),-phi.diff(x)]))
# A general diagonal affine motion, tested on arbitrary smooth entry data.
sx,sy,tx,ty=[sp.Function(name)(z) for name in ('sx','sy','tx','ty')]
X=(x-tx)/sx
Y=(y-ty)/sy
w=sp.Function('w')(X,Y)/(sx*sy)
xi=sp.Function('xi')(X,Y)
V=[(tx.diff(z)+sx.diff(z)*X)*w,(ty.diff(z)+sy.diff(z)*Y)*w,w]
zero(div(V))
zero(adv(V,xi))
print("Symbolic identities verified for the clamped profile, redistribution, solenoidal test and affine transport.")

R=10**15
print("R=10^15. CNO crossover expression %.6f, manuscript balance %.6f." %
      ((R*log(R))**(1/3),(R/log(R+2))**(1/3)))
print("These are expressions without unknown inequality constants.")
print("PASS. Local checks only. No trajectory, asymptotic law or universal estimate is certified.")

