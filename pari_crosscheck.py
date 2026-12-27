#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
pari_crosscheck.py -- PARI/GP (cypari) + mpmath + sympy re-implementation of the
verification chain for Theorem 9.1 (Josephus A-type {1,2,3} triple collision, L = 54).

This file is an INDEPENDENT RE-IMPLEMENTATION of the same formulas used by the SageMath
Script A / Script B (it is not an independent derivation).  It uses no Sage code.
It reproduces: Pell seed completeness + Pell scan, structure/saturation/absolute heights,
the intermediate constants (Kx, c_Sil, C_elem, C_lip, h_D, lambda_min, M0), the LLL
reduction (PARI qflll), exact exhaustive box scans, and the meet-in-the-middle filter.

Requirements : pip install cypari sympy mpmath numpy        (Python >= 3.9)
Usage        : python3 pari_crosscheck.py [stage ...]
Stages       : pell struct ledger lll box12 box3 all
Env          : PELL_EXP (default 10)  -> scan Pell orbits up to Y <= 2*10^PELL_EXP + 20
Typical run  : each stage finishes in a few minutes on a laptop; run stages separately.
"""
import sys, os, time, itertools
sys.set_int_max_str_digits(0)
from math import gcd, log, ceil, pi, e as E_
import sympy as sp
import mpmath as mp
from cypari import pari

pari.allocatemem(3 * 10**9)

# --------------------------------------------------------------------------------------
# Input data (same six cases as Section 9.1 of the paper)
# --------------------------------------------------------------------------------------
CASES = [
 dict(name="(0,0,0)", dl=(0,0,0), D=-7,  f=[260,-648,536,-156,9],  t0="0",   y0="3",
      ain=[0,-1,0,-252,1764],   gens=[("0","42"),("14","28"),("42","252")], satB=36),
 dict(name="(0,0,1)", dl=(0,0,1), D=-7,  f=[292,-648,504,-156,17], t0="1",   y0="3",
      ain=[0,0,0,-215,1146],    gens=[("5","14"),("-3","42")],               satB=4),
 dict(name="(0,1,0)", dl=(0,1,0), D=1,   f=[-28,-8,56,4,-15],      t0="1",   y0="3",
      ain=[0,-1,0,-172,-732],   gens=[("232/9","2870/27")],                  satB=5),
 dict(name="(0,1,1)", dl=(0,1,1), D=1,   f=[4,-8,24,4,-7],         t0="-1",  y0="5",
      ain=[0,0,0,-7,42],        gens=[("1","6"),("-3","6")],                 satB=5),
 dict(name="(1,0,0)", dl=(1,0,0), D=-23, f=[132,-440,440,-68,-7],  t0="4/3", y0="23/3",
      ain=[0,-1,0,-1932,35972], gens=[("-128/9","6634/27")],                 satB=8),
 dict(name="(1,0,1)", dl=(1,0,1), D=-23, f=[164,-440,408,-68,1],   t0="0",   y0="1",
      ain=[0,0,0,-1639,27114],  gens=[("5","138"),("51","276"),("-30","222")], satB=20),
]
# Published SageMath values (Kx, c_Sil, C_elem, C_lip, h_D, lambda_min, max h_David(2P_inf), log10 M0)
SAGE = {
 "(0,0,0)": (594.674053,3.767062,13.922137,1.246619,22.6607,0.311385, 9.931172,87.8886),
 "(0,0,1)": (827.271631,3.380460,13.479053,1.253156,22.1803,0.497977,10.916937,63.5464),
 "(0,1,0)": (297.213923,3.671731,13.037915,1.109093,21.5167,4.823541,12.886591,42.9446),
 "(0,1,1)": (382.556546,2.524278,10.995432,0.816833, 8.0143,0.811600,11.057359,61.9405),
 "(1,0,0)": (65926.346340,4.275995,19.648283,0.307399,23.9721,5.339362,13.845072,43.0639),
 "(1,0,1)": (271.757129,3.888261,13.381430,0.307373,28.2740,1.075426,12.422507,88.0813),
}
SAGE_M = {"(0,0,0)":50.6,"(0,0,1)":29.3,"(0,1,0)":6.0,"(0,1,1)":22.6,"(1,0,0)":5.8,"(1,0,1)":27.3}
RES = {}   # results shared between stages when several stages run in one invocation

# --------------------------------------------------------------------------------------
# Josephus recursion and legality filter (identical logic to the Sage script)
# --------------------------------------------------------------------------------------
def run_jos(N, cap=200000):
    r, C, j, jumps = 2, 0, 0, []
    while j < cap:
        v = r + j + 3 + C; w = v // N; r = v - N * w
        if w: jumps.append((j, w))
        C += w; j += 1
        if r < 2: return j, C, r, N + 2 + j + C, jumps
    return None

def legal(d1, d2, d3, X, Y, Z):
    """Return a verdict string; 'LEGAL' only if the full Josephus simulation matches."""
    if X % 2 != 1 or Y % 2 != 0 or Z % 2 != 1: return "parity"
    s = (Y - 8) // 2; i2 = (X - 11) // 2; i3 = (Z - 15) // 2
    if s < 6 or i2 < 1 or i3 < 1: return "range"
    if s > 10000: return "LARGE_S_CANDIDATE"
    N1 = (s + 1) * (s + 4) // 2 - d1; L = N1 + s + 3; N2 = L - i2 - 4; N3 = L - i3 - 5
    if min(N1, N2, N3) < 3: return "N<3"
    a, b, c = run_jos(N1), run_jos(N2), run_jos(N3)
    ok = (a and b and c and a[:4] == (s,1,d1,L) and b[:4] == (i2,2,d2,L)
          and c[:4] == (i3,3,d3,L) and c[4] == [(s-1,1),(i2-1,1),(i3-1,1)])
    return "LEGAL" if ok else "sim-fail"

# --------------------------------------------------------------------------------------
# Per-case preparation: quartic -> cubic E_w -> minimal model (PARI), generators, omega
# --------------------------------------------------------------------------------------
def prep(c, digits=60):
    pari.set_real_precision(digits); mp.mp.dps = max(50, digits + 200)
    t0 = sp.Rational(c["t0"]); y0 = sp.Rational(c["y0"])
    t, xw, h = sp.symbols("t xw h")
    f = sum(sp.Rational(cf) * t**(4 - i) for i, cf in enumerate(c["f"]))
    fh = sp.Poly(sp.expand(f.subs(t, t0 + h)), h)
    a, b, cq, d, e2 = [fh.coeff_monomial(h**k) for k in (4, 3, 2, 1, 0)]
    assert e2 == y0**2
    Ax = xw**2 - 4*a*y0**2; Bx = -2*d*xw - 4*b*y0**2; Cx = d**2 - 4*y0**2*xw - 4*cq*y0**2
    cub = sp.Poly(sp.cancel((Bx**2 - 4*Ax*Cx) / (16*y0**2)), xw)
    k3, k2, k1, k0 = [cub.coeff_monomial(xw**k) for k in (3, 2, 1, 0)]
    assert k3 == 1
    gl = "[" + ",".join("[%s,%s]" % g for g in c["gens"]) + "]"
    pari("Ew=ellinit([0,%s,0,%s,%s]);Em=ellminimalmodel(Ew,&VV);E=ellinit(%s);GG=%s;"
         % (k2, k1, k0, c["ain"], gl))
    assert str(pari("Em[1..5]")) == str(pari("E[1..5]")), "PARI minimal model differs from the stated one"
    pari("om=real(E.omega[1]);modom(z)=z-floor(z/om)*om;")
    return dict(t0=t0, y0=y0, f=f, t=t, a=a, b=b, c=cq, d=d,
                u=sp.Rational(str(pari("VV[1]"))), r=sp.Rational(str(pari("VV[2]"))))

def point_to_triple(P, Q="Q"):
    """Point Q (GP variable) on E_min -> (X,Y,Z) rationals via the conic parametrisation."""
    Qw = pari("ellchangepointinv(%s,VV)" % Q)
    xc = sp.Rational(str(Qw[0])); yc = sp.Rational(str(Qw[1]))
    a, b, d, y0, t0 = P["a"], P["b"], P["d"], P["y0"], P["t0"]
    Av = xc**2 - 4*a*y0**2; Bv = -2*d*xc - 4*b*y0**2
    if Av == 0: return None
    hv = (4*y0*yc - Bv) / (2*Av); tv = t0 + hv
    yv = (xc*hv**2 - d*hv) / (2*y0) - y0; dn = 2*tv**2 - 1
    if dn == 0: return None
    return tv, yv, dn

def XYZ(D, tv, yv, dn):
    if D == 1:    X, Y = (2*tv**2 + 1) / dn, 2*tv / dn
    elif D == -7: X, Y = (10*tv**2 - 16*tv + 5) / dn, (-8*tv**2 + 10*tv - 4) / dn
    else:         X, Y = (6*tv**2 - 16*tv + 3) / dn, (-8*tv**2 + 6*tv - 4) / dn
    return X, Y, yv / dn

# --------------------------------------------------------------------------------------
# Stage 1: Pell seed completeness and Pell scan (6 <= s <= (Ymax-8)/2)
# --------------------------------------------------------------------------------------
def stage_pell():
    print("== Stage pell ==")
    from math import isqrt
    for D, Y0 in ((-7, 5), (-23, 10)):
        seeds = [(isqrt(2*Y*Y + D), Y) for Y in range(0, Y0 + 1)
                 if 2*Y*Y + D > 0 and isqrt(2*Y*Y + D)**2 == 2*Y*Y + D]
        print("  base seeds D=%d (Y0<=%d): %s" % (D, Y0, seeds))
    for D, seeds in ((-7, [(1,2),(5,4)]), (-23, [(3,4),(7,6)])):   # descent sanity check
        for X, Y in seeds:
            for _ in range(60): X, Y = 3*X + 4*Y, 2*X + 3*Y
            while Y > (9*abs(D)/2)**.5:
                X, Y = 3*X - 4*Y, 3*Y - 2*X
                assert X > 0 and Y > 0 and X*X - 2*Y*Y == D
    print("  descent property verified")
    ymax = 2 * 10**int(os.environ.get("PELL_EXP", "10")) + 20
    seedmap = {1: [(1,0)], -7: [(1,2),(5,4)], -23: [(3,4),(7,6)]}
    for c in CASES:
        d1, d2, d3 = c["dl"]; hits = []
        for X0, Y0 in seedmap[c["D"]]:
            X, Y = X0, Y0
            while Y <= ymax:
                if X % 2 == 1 and Y % 2 == 0 and Y >= 20:
                    s = (Y - 8)//2; i2 = (X - 11)//2
                    Zs = 12*s*s + 92*s + 8*i2 + 209 - 24*d1 + 8*d3
                    if Zs > 0 and isqrt(Zs)**2 == Zs and isqrt(Zs) % 2 == 1:
                        v = legal(d1, d2, d3, X, Y, isqrt(Zs))
                        hits.append((s, i2, (isqrt(Zs) - 15)//2, v))
                X, Y = 3*X + 4*Y, 2*X + 3*Y
        print("  %s: Pell scan Y<=2e%s -> %s" % (c["name"], os.environ.get("PELL_EXP", "10"), hits))

# --------------------------------------------------------------------------------------
# Helper: the limit points P_inf over K = Q(sqrt2, sqrt3); absolute heights; x(2P_inf) not in Q
# --------------------------------------------------------------------------------------
def pinf_K(c, P):
    pari("T=x^4-10*x^2+1;nf=nfinit(T);r2=Mod((x^3-9*x)/2,T);r3=Mod((11*x-x^3)/2,T);EK=ellinit(%s,nf);" % c["ain"])
    D = c["D"]; out = []; ok = True
    for s1 in (1, -1):
        pari("s1=%d;tinf=s1/r2;" % s1)
        pari("yb=%s;" % {1: "r2*r3", -7: "8*r3-5*s1*r2*r3", -23: "8*r3-3*s1*r2*r3"}[D])
        ok &= bool(pari("yb^2==%s" % str(P["f"]).replace("**", "^").replace("t", "tinf")))
        pari("hh=tinf-(%s);xc=(2*(%s)*(yb+(%s))+(%s)*hh)/hh^2;" % (P["t0"], P["y0"], P["y0"], P["d"]))
        pari("Ax=xc^2-4*(%s)*(%s)^2;Bx=-2*(%s)*xc-4*(%s)*(%s)^2;yc=(2*Ax*hh+Bx)/(4*(%s));"
             % (P["a"], P["y0"], P["d"], P["b"], P["y0"], P["y0"]))
        pari("Pm=ellchangepoint([xc,yc],VV);")
        ok &= bool(pari("ellisoncurve(EK,Pm)"))
        irr = int(pari("poldegree(lift(ellmul(EK,Pm,2)[1]))")) > 0       # x(2P_inf) not in Q
        ok &= irr
        # PARI returns the K-height multiplied by [K:Q]=4 ; divide by 4 for the absolute height.
        out.append(float(pari("ellheight(EK,ellmul(EK,Pm,2))")) / 4.0)
    ratio = float(pari("ellheight(EK,GG[1])")) / float(pari("ellheight(E,GG[1])"))
    return out, ok, ratio

# --------------------------------------------------------------------------------------
# Stage 2: structure (rank, torsion, saturation, regulator, absolute heights, x(2P_inf) not in Q)
# --------------------------------------------------------------------------------------
def stage_struct():
    print("== Stage struct ==")
    for c in CASES:
        P = prep(c, 60); r = len(c["gens"])
        pari("EM=ellminimalmodel(E);")
        cond = pari("ellglobalred(E)[1]"); rk = pari("ellrank(E)")
        tors = pari("elltors(E)[1]")
        pari("S=ellsaturation(E,GG,%d);" % c["satB"])
        nsat = int(pari("#S"))
        H = mp.matrix(r, r); hs = [float(pari("ellheight(E,GG[%d])" % (i+1))) for i in range(r)]
        for i in range(r):
            H[i, i] = hs[i]
            for j in range(i + 1, r):
                hij = float(pari("ellheight(E,elladd(E,GG[%d],GG[%d]))" % (i+1, j+1)))
                H[i, j] = H[j, i] = (hij - hs[i] - hs[j]) / 2
        reg = float(mp.det(H))
        hinf, ok, ratio = pinf_K(c, P)
        print("  %s conductor=%s ellrank[lo,hi]=%s torsion=%s saturation(B=%d): #gens %d->%d | regulator=%.6f"
              % (c["name"], cond, list(rk[:2]), tors, c["satB"], r, nsat, reg))
        print("      PARI K-height / Q-height of a rational point = %.4f (=[K:Q]); x(2P_inf) irrational & points on curve: %s"
              % (ratio, ok))

# --------------------------------------------------------------------------------------
# Stage 3: intermediate constants and David's M0 (compare with the Sage ledger)
# --------------------------------------------------------------------------------------
def ledger_compute(c):
    iv = mp.iv; iv.dps = 40
    P = prep(c, 60); r = len(c["gens"]); D = c["D"]; ain = c["ain"]
    a, b, d, y0, t0, f = P["a"], P["b"], P["d"], P["y0"], P["t0"], P["f"]
    hinf, okpt, _ = pinf_K(c, P); assert okpt
    hinf = [1.5 * hh for hh in hinf]      # h_David = (3/2) * h_Sage  (height on P^2 of (1:wp:wp'))
    # Kx, c_Sil, C_elem  (rigorous integral-representation bound for h(x_min(P)) <= 2 log q + log Kx)
    Mf = float(sum(abs(float(cv)) for cv in c["f"])) ** .5
    M0d = sp.ilcm(sp.ilcm(y0.q**2, d.q * t0.q), t0.q**2)
    u2 = P["u"]**2; rr = P["r"]
    top = float(M0d) * (2*abs(float(y0))*Mf + 2*float(y0)**2 + abs(float(d))*(1 + abs(float(t0))))
    bot = float(M0d) * (1 + abs(float(t0)))**2
    Kx = max(abs(u2.q*rr.q)*top + abs(u2.q*rr.p)*bot, abs(u2.p*rr.q)*bot)
    disc = abs(int(pari("E.disc"))); j = sp.Rational(str(pari("E.j"))); b2 = 4*ain[1]
    cS = (log(disc)/12 + max(0, log(abs(float(j))))/12 + (max(0, log(abs(b2)/12)) if b2 else 0)/2
          + (log(2 if b2 else 1))/2 + 1.07)
    Celem = log(Kx) + 2*cS
    # C_lip by interval arithmetic
    lip = 0.0; fc = c["f"]
    for s1 in (1, -1):
        tinf = iv.mpf(s1) / iv.sqrt(iv.mpf(2)); ti = tinf + iv.mpf([-1e-6, 1e-6])
        fi = sum(iv.mpf(sp.Rational(cf).p)/iv.mpf(sp.Rational(cf).q) * ti**(4-i) for i, cf in enumerate(fc))
        fpi = sum((4-i)*iv.mpf(sp.Rational(cf).p)/iv.mpf(sp.Rational(cf).q) * ti**(3-i) for i, cf in enumerate(fc[:4]))
        for s2 in (1, -1):
            yi = s2 * iv.sqrt(fi); ypi = fpi / (2*yi)
            Y0 = iv.mpf(y0.p)/iv.mpf(y0.q); dd = iv.mpf(d.p)/iv.mpf(d.q); hi_ = ti - iv.mpf(t0.p)/iv.mpf(t0.q)
            aa = iv.mpf(a.p)/iv.mpf(a.q); bb = iv.mpf(b.p)/iv.mpf(b.q)
            N = 2*Y0*(yi + Y0) + dd*hi_; xci = N / hi_**2; dx = ((2*Y0*ypi + dd)*hi_ - 2*N) / hi_**3
            Axi = xci**2 - 4*aa*Y0**2; Bxi = -2*dd*xci - 4*bb*Y0**2
            yw = (2*Axi*hi_ + Bxi) / (4*Y0)
            lip = max(lip, float((abs(iv.mpf(float(P["u"])) * dx / yw)).b))
    Dc = {1: 4, -7: 28, -23: 92}[D]; Cup = log(lip * (Dc / 2.8)) + Celem
    # h_D = max{1, h(1,g2,g3), h(j)}   (David, Mem. SMF 62, p.10; absolute logarithmic Weil height)
    a2, a4, a6 = [sp.Rational(v) for v in (ain[1], ain[3], ain[4])]
    ash = a4 - a2**2/3; bsh = a6 - a2*a4/3 + 2*a2**3/27; g2 = -ash/4; g3 = -bsh/16
    den = sp.ilcm(g2.q, g3.q); vec = [int(den), int(g2*den), int(g3*den)]
    g = gcd(gcd(abs(vec[0]), abs(vec[1])), abs(vec[2]))
    hg = log(max(abs(v) for v in vec) / g)
    hj = log(max(abs(j.p), abs(j.q))); hD = max(1.0, hg, hj)
    # height matrix (Sage normalisation: hhat(sum m_i G_i) = m^T H m) and lambda_min
    hs = [float(pari("ellheight(E,GG[%d])" % (i+1))) for i in range(r)]
    H = mp.matrix(r, r)
    for i in range(r):
        H[i, i] = hs[i]
        for jx in range(i + 1, r):
            hij = float(pari("ellheight(E,elladd(E,GG[%d],GG[%d]))" % (i+1, jx+1)))
            H[i, jx] = H[jx, i] = (hij - hs[i] - hs[jx]) / 2
    lam = float(min(mp.eigsy(H)[0]))
    # doubled period lattice reduced to the fundamental domain (Re tau in [-1/2,1/2], |tau|>=1)
    def Cx_(z): return mp.mpc(str(pari("real(%s)" % z)), str(pari("imag(%s)" % z)))
    w1 = Cx_("E.omega[1]"); w2 = Cx_("E.omega[2]"); om = w1.real
    W1, W2 = 2*w1, 2*w2
    if (W2/W1).imag < 0: W2 = -W2
    for _ in range(60):
        tau = W2/W1; W2 = W2 - mp.nint(tau.real)*W1; tau = W2/W1
        if abs(tau) >= 1 - mp.mpf(10)**-40: break
        W1, W2 = -W2, W1
    if (W2/W1).imag < 0: W2 = -W2
    tau = W2/W1; om_den = float(abs(W1)**2 * tau.imag * 4)             # |w1|^2 Im(tau) D, D=4
    th = [Cx_("ellpointtoz(E,ellmul(E,GG[%d],2))" % (i+1)).real % om for i in range(r)]
    nom = float(3*mp.pi*(2*om)**2 / om_den)
    V = ([max(0.0, hD, nom)] + [max(1.5*4*hs[i], hD, float(3*mp.pi*(2*th[i])**2 / om_den)) for i in range(r)]
         + [max(max(hinf), hD, nom)])
    k = r + 2; Dg = 4.0
    Cd = 2.9 * 10.0**(6+6*k) * 4.0**(2*k*k) * (k+1)**(2*k*k + 9*k + 12.3)    # David Th.2.1 (p.10)
    pref = mp.mpf(Cd) * Dg**(2*k+2) * mp.fprod(V)
    def rhs(lm):
        lB = max(log(4) + lm, E_*hD, max(V)/Dg); lD = log(Dg) + 1
        return log(2) + Cup + pref * (lB + lD) * (mp.log(lB) + hD + lD)**(k + 1)
    lo, hi = 10.0, 500.0
    while lam * mp.e**(2*hi) <= rhs(hi): hi *= 2
    for _ in range(100):
        mid = (lo + hi) / 2
        if lam * mp.e**(2*mid) > rhs(mid): hi = mid
        else: lo = mid
    return dict(Kx=float(Kx), cS=cS, Celem=Celem, lip=lip, hD=hD, lam=lam, hinf=max(hinf),
                log10M0=float(hi/log(10)), Cup=Cup, V=V, u=P["u"], r=P["r"])

def stage_ledger():
    print("== Stage ledger (PARI vs published Sage numbers) ==")
    labs = ["Kx", "c_Sil", "C_elem", "C_lip", "h_D", "lam_min", "h_David(2Pinf)", "log10 M0"]
    for c in CASES:
        R = ledger_compute(c); RES[c["name"]] = R
        mine = (R["Kx"], R["cS"], R["Celem"], R["lip"], R["hD"], R["lam"], R["hinf"], R["log10M0"])
        print("  %s  (u,r)=(%s,%s)  logV=%s" % (c["name"], R["u"], R["r"], [round(v, 4) for v in R["V"]]))
        for lab, m, s in zip(labs, mine, SAGE[c["name"]]):
            print("      %-15s PARI %-14.6f Sage %-14.6f rel.diff %.1e" % (lab, m, s, abs(m - s)/abs(s)))

# --------------------------------------------------------------------------------------
# Stage 4: LLL reduction with PARI qflll (scale C = 10^((r+1)(ceil(log10 M0)+25)))
# --------------------------------------------------------------------------------------
def theta_data(c, P, digits):
    r = len(c["gens"]); f = P["f"]; D = c["D"]
    th = [pari("modom(real(ellpointtoz(E,ellmul(E,GG[%d],2))))" % (i+1)) for i in range(r)]
    poles = []
    for s1 in (1, -1):
        pari("tinf=%d/sqrt(2);" % s1); pari("ff=%s;" % str(f).replace("**", "^").replace("t", "tinf"))
        assert pari("ff>0")
        for s2 in (1, -1):
            pari("yv=%d*sqrt(ff);hh=tinf-(%s);xc=(2*(%s)*(yv+(%s))+(%s)*hh)/hh^2;" % (s2, P["t0"], P["y0"], P["y0"], P["d"]))
            pari("Ax=xc^2-4*(%s)*(%s)^2;Bx=-2*(%s)*xc-4*(%s)*(%s)^2;yc=(2*Ax*hh+Bx)/(4*(%s));"
                 % (P["a"], P["y0"], P["d"], P["b"], P["y0"], P["y0"]))
            pari("Pm=ellchangepoint([xc,yc],VV);")
            ain = c["ain"]
            err = pari("abs(Pm[2]^2-(Pm[1]^3+(%d)*Pm[1]^2+(%d)*Pm[1]+(%d)))" % (ain[1], ain[3], ain[4]))
            assert bool(pari("%s<10^(-%d)" % (err, digits - 50)))
            poles.append(pari("modom(real(ellpointtoz(E,ellmul(E,Pm,2))))"))
    return th, poles

def stage_lll():
    print("== Stage lll (PARI qflll, 1300 digits) ==")
    for c in CASES:
        R = RES.get(c["name"]) or ledger_compute(c); RES[c["name"]] = R
        P = prep(c, 1300); mp.mp.dps = 1500
        th, poles = theta_data(c, P, 1300); r = len(c["gens"])
        l10 = R["log10M0"]; M0 = 10**(ceil(l10) + 1); Cexp = (r + 1)*(ceil(l10) + 25); C = 10**Cexp
        cols = []
        for i in range(r):
            col = [0]*r + [int(pari("round(10^%d*%s)" % (Cexp, th[i])))]; col[i] = 1; cols.append(col)
        cols.append([0]*r + [int(pari("round(10^%d*om)" % Cexp))])
        Mx = pari.matrix(r + 1, r + 1, [cols[j][i] for i in range(r + 1) for j in range(r + 1)])
        B = Mx * pari.qflll(Mx)
        Bm = [[mp.mpf(int(B[i, j])) for i in range(r + 1)] for j in range(r + 1)]
        GS = []
        for v in Bm:
            w = list(v)
            for u in GS:
                cc = mp.fsum(x*y for x, y in zip(w, u)) / mp.fsum(y*y for y in u)
                w = [x - cc*y for x, y in zip(w, u)]
            GS.append(w)
        gn = [mp.sqrt(mp.fsum(x*x for x in w)) for w in GS]
        worst = 0.0
        for p in poles:
            yv = pari.matrix(r + 1, 1, [0]*r + [int(pari("round(10^%d*%s)" % (Cexp, p)))])
            xi = pari.matsolve(B, yv)
            nz = []
            for j in range(r + 1):
                q = xi[j, 0]
                num = int(pari("numerator(%s-round(%s))" % (q, q))); den = int(pari("denominator(%s-round(%s))" % (q, q)))
                nz.append(abs(mp.mpf(num) / mp.mpf(den)))
            j0 = max(j for j in range(r + 1) if nz[j] != 0)
            dist = min([nz[j0] * gn[j0]] + [gn[j] for j in range(j0 + 1, r + 1)])
            SM = (2*r + 2)*mp.mpf(M0) + 2; rad2 = dist**2 - r*mp.mpf(M0)**2
            assert rad2 > SM**2, "scale too small"
            dl = (mp.sqrt(rad2) - SM) / mp.mpf(C)
            worst = max(worst, float(mp.sqrt(max(0, (-mp.log(dl) + R["Cup"]) / R["lam"]))))
        R["Mest"] = worst
        print("  %s rank %d  C=10^%d  M0=10^%d | PARI M_final=%.2f | Sage %.1f | sweep bound %d"
              % (c["name"], r, Cexp, ceil(l10) + 1, worst, SAGE_M[c["name"]], ceil(worst) + 3))

# --------------------------------------------------------------------------------------
# Stage 5: exact exhaustive boxes (rank 1,2 and |m_i|<=10 for rank 3) and the MITM filter
# --------------------------------------------------------------------------------------
def exhaustive(c, P, B, label):
    r = len(c["gens"]); d1, d2, d3 = c["dl"]
    for i in range(r):
        pari("T%d=vector(%d,k,ellmul(E,GG[%d],k-%d));" % (i+1, 2*B+1, i+1, B+1))   # T[k] = (k-B-1)*G
    assert str(pari("T1[%d]" % (B+1))) == "[0]" and bool(pari("T1[%d]==ellmul(E,GG[1],1)" % (B+2))), "table index shifted"
    ints = 0; verdicts = {}; found = []
    def test(ms):
        nonlocal ints
        if str(pari("Q"))== "[0]": return
        tr = point_to_triple(P)
        if tr is None: return
        X, Y, Z = XYZ(c["D"], *tr)
        if X.q == 1 and Y.q == 1 and Z.q == 1:
            ints += 1; v = legal(d1, d2, d3, int(X), int(Y), int(Z))
            verdicts[v] = verdicts.get(v, 0) + 1
            if v == "LEGAL": found.append((ms, int(X), int(Y), int(Z), (int(Y) - 8)//2))
    rng = range(-B, B + 1)
    if r == 1:
        for i in rng: pari("Q=T1[%d];" % (i+B+1)); test((i,))
    elif r == 2:
        for i in rng:
            for j in rng: pari("Q=elladd(E,T1[%d],T2[%d]);" % (i+B+1, j+B+1)); test((i, j))
    else:
        for i in rng:
            for j in rng:
                pari("S=elladd(E,T1[%d],T2[%d]);" % (i+B+1, j+B+1))
                for k in rng: pari("Q=elladd(E,S,T3[%d]);" % (k+B+1)); test((i, j, k))
    print("  %s exact exhaustive |m_i|<=%d (%s): integer triples %d, verdicts %s, LEGAL %s" % (c["name"], B, label, ints, verdicts, found))

def mitm(c, P, Bsw):
    import numpy as np
    r = len(c["gens"]); d1, d2, d3 = c["dl"]
    th, poles = theta_data(c, P, 60)
    om = float(pari("om")); thf = [float(x) for x in th]; pf = [float(x) for x in poles]
    rng = np.arange(-Bsw, Bsw + 1); g1, g2 = np.meshgrid(rng, rng, indexing="ij")
    v12 = np.mod(g1*thf[0] + g2*thf[1], om).ravel(); idx = np.stack([g1.ravel(), g2.ravel()], 1)
    order = np.argsort(v12); vs = v12[order]; ids = idx[order]
    cut = 1e-6; hits = set()
    for m3 in rng:
        for p in pf:
            tgt = (p - m3*thf[2]) % om
            for sh in (-om, 0.0, om):
                lo = np.searchsorted(vs, tgt + sh - cut); hi = np.searchsorted(vs, tgt + sh + cut, side="right")
                for k in range(lo, hi): hits.add((int(ids[k][0]), int(ids[k][1]), int(m3)))
    verdicts = []
    for ms in sorted(hits):
        pari("Q=[0];")
        for i, m in enumerate(ms): pari("Q=elladd(E,Q,ellmul(E,GG[%d],%d));" % (i+1, m))
        tr = None if str(pari("Q")) == "[0]" else point_to_triple(P)
        if tr is None: verdicts.append("zero"); continue
        X, Y, Z = XYZ(c["D"], *tr)
        verdicts.append(legal(d1, d2, d3, int(X), int(Y), int(Z)) if (X.q == 1 and Y.q == 1 and Z.q == 1) else "non-integer")
    print("  %s MITM |m_i|<=%d (float64 filter, cut=1e-6): hits %d -> %s" % (c["name"], Bsw, len(hits), verdicts))

def stage_box12():
    print("== Stage box12 (exact exhaustive, rank 1 and 2) ==")
    for c in CASES:
        r = len(c["gens"])
        if r <= 2:
            exhaustive(c, prep(c, 60), 30 if r == 1 else 35, "rank %d" % r)

def stage_box3():
    print("== Stage box3 (rank 3: exact |m_i|<=10, then MITM up to the LLL sweep bound) ==")
    for c in CASES:
        if len(c["gens"]) != 3: continue
        exhaustive(c, prep(c, 60), 10, "rank 3")
        Bsw = ceil(RES[c["name"]]["Mest"]) + 3 if c["name"] in RES and "Mest" in RES[c["name"]] else {"(0,0,0)": 54, "(1,0,1)": 31}[c["name"]]
        mitm(c, prep(c, 60), Bsw)

STAGES = [("pell", stage_pell), ("struct", stage_struct), ("ledger", stage_ledger),
          ("lll", stage_lll), ("box12", stage_box12), ("box3", stage_box3)]

if __name__ == "__main__":
    want = sys.argv[1:] or ["all"]
    for name, fn in STAGES:
        if "all" in want or name in want:
            t = time.time(); fn(); print("   [%s finished in %.0fs]\n" % (name, time.time() - t), flush=True)
