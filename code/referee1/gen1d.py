# Referee: deterministic check (Gauss-Legendre in r on panels x trapezoid in theta, float64, about 1e-12)
# of the one-plane adjoint identity INCLUDING the boundary term at w = 0, for non-polynomial, phase-dependent f(w),
# and of its smoothed version (direction i w / sqrt(|w|^2+delta)).
#   (1/pi) int [ (v/2) d_t^2 f - (kappa/2) w.grad f ] e^{-|w|^2} d^2w  =  - v f(0) + (1/pi) int f (v + kappa (1-|w|^2)) e^{-|w|^2} d^2w
#   smoothed (noise variance v X/(X+delta)): rhs_delta = (1/pi) int f [ v X/(X+delta) - v delta/(X+delta)^2 + kappa(1-X) ] e^{-X} d^2w
import numpy as np, sympy as sp
xr, xi = sp.symbols('x y', real=True)
tests = {
 'exp(0.7x-0.4y)cos(1.3x+0.2)': sp.exp(sp.Rational(7,10)*xr-sp.Rational(2,5)*xi)*sp.cos(sp.Rational(13,10)*xr+sp.Rational(1,5)),
 '1/(1+(x-0.6)^2+(y+0.9)^2)': 1/(1+(xr-sp.Rational(3,5))**2+(xi+sp.Rational(9,10))**2),
 'tanh(x+2y) + x^3 y': sp.tanh(xr+2*xi)+xr**3*xi,
 'sin(2x) exp(-y^2) + 1': sp.sin(2*xr)*sp.exp(-xi**2)+1,
 'x (odd, phase sensitive)': xr+0*xi,
 'cos(3 atan-free: x^2-y^2)+x y^2': sp.cos(xr**2-xi**2)+xr*xi**2,
}
kap = 0.75
gx, gw = np.polynomial.legendre.leggauss(60)
edges = [0, 1e-3, 1e-2, 0.1, 0.3, 0.6, 1, 1.5, 2, 3, 4, 5, 6.5, 8]
rr = np.concatenate([(b-a)/2*gx+(a+b)/2 for a, b in zip(edges[:-1], edges[1:])]); rw = np.concatenate([(b-a)/2*gw for a, b in zip(edges[:-1], edges[1:])])
NT = 256; th = 2*np.pi*np.arange(NT)/NT
Rg, Tg = np.meshgrid(rr, th, indexing='ij'); X, Y = Rg*np.cos(Tg), Rg*np.sin(Tg)
W = (rw*rr*np.exp(-rr*rr))[:, None]*np.ones(NT)[None, :]*(2*np.pi/NT)/np.pi
for name, f in tests.items():
    L = lambda e: sp.lambdify((xr, xi), e, 'numpy')
    F, Fx, Fy, Fxx, Fxy, Fyy = [L(e) for e in (f, sp.diff(f, xr), sp.diff(f, xi), sp.diff(f, xr, 2), sp.diff(f, xr, xi), sp.diff(f, xi, 2))]
    b = lambda g: np.broadcast_to(g, X.shape)
    c, s = np.cos(Tg), np.sin(Tg)
    tang = s*s*b(Fxx(X, Y))-2*s*c*b(Fxy(X, Y))+c*c*b(Fyy(X, Y)); rad = X*b(Fx(X, Y))+Y*b(Fy(X, Y)); fv = b(F(X, Y)); f0 = float(F(0.0, 0.0)); R2 = Rg*Rg
    for v in (0.25, 1.7):
        lhs = np.sum(W*(v/2*tang-kap/2*rad)); rhs = -v*f0+np.sum(W*fv*(v+kap*(1-R2)))
        out = '%-34s v=%-5g singular: lhs %.12f rhs %.12f diff %.1e (without boundary term the diff would be %.3f)' % (name, v, lhs, rhs, lhs-rhs, -v*f0)
        for dl in (0.3, 0.01):
            l2 = np.sum(W*(v*R2/(R2+dl)/2*tang-kap/2*rad)); r2 = np.sum(W*fv*(v*R2/(R2+dl)-v*dl/(R2+dl)**2+kap*(1-R2)))
            out += ' | delta=%g diff %.1e' % (dl, l2-r2)
        print(out, flush=True)
from scipy import integrate
for d in (0.5, 0.01, 1e-4):
    m = integrate.quad(lambda X: d*(1/(X+d)+1/(X+d)**2)*np.exp(-X), 0, 60, points=[d, 10*d, 1], limit=400)[0]
    mx = integrate.quad(lambda X: X*d*(1/(X+d)+1/(X+d)**2)*np.exp(-X), 0, 60, points=[d, 10*d, 1], limit=400)[0]
    print('h_delta: mass %.12f  mean X %.6f  (delta = %g)' % (m, mx, d))
