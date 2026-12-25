"""Symbolic checks for the appendix (degree-6 monic g = l^6 + c1 l^5 + ... + c6):
(i) Hurwitz minors D2..D5 equal the expansions used; (ii) D2*D5 = (c5 D2 - c1^2 c6) D4 - c6 D3^2;
(iii) at an imaginary root i*w (W = w^2): D5 = 0 and D3 W = c5 D2 - c1^2 c6;
(iv) P6 D5 = (N6 P5 - N5 P6) D4 + c6 (T + N5 B2) with c5 = P5 - N5, c6 = P6 - N6;
(v) BT: for G = (l+b) p + a r with p, r monic of degree s, (c0, c1) at a0 = p0^2/W, b0 = -p0 r0/W vanish and
    det d(c0,c1)/d(a,b) = W.  (vi) Q3 identity p + k l r_X = (1+k) p|_{h_X -> h_X/(1+k)} for p = l r_X - h_X D_X."""
import sympy as sp
c1, c2, c3, c4, c5, c6, P5, N5, P6, N6, W = sp.symbols('c1:7 P5 N5 P6 N6 W')
c = [1, c1, c2, c3, c4, c5, c6]
def H(k):
    return sp.expand(sp.Matrix(k, k, lambda i, j: c[2*(j+1)-(i+1)] if 0 <= 2*(j+1)-(i+1) <= 6 else 0).det())
D2 = c1*c2 - c3; D3 = c3*D2 - c1**2*c4 + c1*c5
D4 = c4*(D3 - c1*c5) - c5*(c2*D2 - 2*c1*c4) - c5**2 + c1*c6*D2
B1 = c3*D3 - c1*c5*D2 + c1**3*c6; D5 = c5*D4 - c6*B1
ok = all(sp.expand(H(k) - e) == 0 for k, e in ((2, D2), (3, D3), (4, D4), (5, D5)))
ok &= sp.expand(D2*D5 - ((c5*D2 - c1**2*c6)*D4 - c6*D3**2)) == 0
rs = {c5: c3*W - c1*W**2, c6: W**3 - c2*W**2 + c4*W}
ok &= sp.expand(D5.subs(rs)) == 0 and sp.expand((D3*W - (c5*D2 - c1**2*c6)).subs(rs)) == 0
B2 = P5*(c2*D2 - 2*c1*c4 + P5 + c5) - c1*P6*(c1*c2 - 2*c3)
T = P5*D4 - P6*B1 - N5*B2
sub = {c5: P5 - N5, c6: P6 - N6}
ok &= sp.expand((P6*D5 - ((N6*P5 - N5*P6)*D4 + c6*(T + N5*B2))).subs(sub)) == 0
print('Hurwitz identities:', ok)
# (v)
l, a, b, p0, p1, r0, r1 = sp.symbols('l a b p0 p1 r0 r1')
c0e = b*p0 + a*r0; c1e = p0 + b*p1 + a*r1; Wd = p1*r0 - p0*r1
a0, b0 = p0**2/Wd, -p0*r0/Wd
okv = sp.simplify(c0e.subs({a: a0, b: b0})) == 0 and sp.simplify(c1e.subs({a: a0, b: b0})) == 0
okv &= sp.expand(sp.Matrix([[sp.diff(c0e, a), sp.diff(c0e, b)], [sp.diff(c1e, a), sp.diff(c1e, b)]]).det() - Wd) == 0
print('BT coefficient map:', okv)
# (vi)
k, h, rX, D = sp.symbols('k h rX D')
pp = l*rX - h*D
print('Q3 identity:', sp.cancel(pp + k*l*rX - (1+k)*(l*rX - (h/(1+k))*D)) == 0)
