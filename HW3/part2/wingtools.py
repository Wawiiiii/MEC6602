"""Shared tools for HW3 Part 2 (wing design with the course NL-VLM).

Contents
  - flight conditions (sea level M 0.2, 38 000 ft M 0.78)
  - Design: planform/twist parametrization (cranked trapezoid, straight leading edge)
  - polar tools: read, Mach interpolation, simple-sweep transformation to streamwise
    quantities (course slide 32: tan a_s = tan a_n cos L, cl_s = cl_n cos^2 L, cd_s = cd_n cos^3 L)
  - NLVLM: subclass of the course VLM (nlvlm/vlm.py, unchanged) with
      * a vectorized calcA (same Biot-Savart formula, checked identical to 1e-12, ~20x faster)
      * a point-by-point driver (warm start, no solution files) that repeats the steps of
        VLM.run() for one angle of attack or one target CL
      * coupling = 'course' (vlm.py: a_e = cl/(2 pi) - da) or 'slides' (a_e = cl/(2 pi cos L) - da,
        used consistently in the coupling, the wave drag and the flag test)
  - evaluation helpers: iso-AoA point, iso-CL point, onset search (first strip flagged)
"""
import os, sys, io, re, math, json, time, contextlib
# single-threaded BLAS: the 100x100 solves are ~50x slower with the default thread pool on Windows
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "nlvlm"))

import Polar                      # noqa: E402  (course code, copied unchanged)
from vlm import VLM               # noqa: E402

# --------------------------------------------------------------------------- flight
G = 9.81
SEA_LEVEL = dict(name="sea level", rho=1.225, a=340.294, mu=1.7894e-5)   # ISA 0 ft
FL380 = dict(name="38 000 ft", rho=0.331985, a=295.070, mu=1.43226e-5)   # runIsoCl.py values


def flight(mach, atm):
    V = mach * atm["a"]
    return dict(mach=mach, rho=atm["rho"], mu=atm["mu"], V=V, q=0.5 * atm["rho"] * V * V,
                atm=atm["name"])


LOWSPEED = flight(0.2, SEA_LEVEL)
CRUISE = flight(0.78, FL380)
WEIGHT = 40000.0 * G

# --------------------------------------------------------------------------- constraints
SPAN_MAX, CROOT_MIN, SWEEP_MAX, AREA_MAX = 25.0, 2.5, 25.0, 75.0


# --------------------------------------------------------------------------- design
class Design:
    """Cranked trapezoid, straight leading edge swept by `sweep` (LE sweep, as meshed by the VLM).

    b      full span [m]                       S      reference (= gross trapezoidal) area [m2]
    sweep  leading-edge sweep [deg]            etak   crank station 2y/b
    cr, ct root and tip chords [m]             ck     crank chord, derived from S
    twk, twt  geometric twist at crank / tip [deg], positive nose up (washout < 0), root 0,
              linear in eta between stations, rotation about the local quarter chord
    """
    keys = ["b", "S", "sweep", "etak", "cr", "ct", "twk", "twt"]

    def __init__(self, b=25.0, S=75.0, sweep=0.0, etak=0.35, cr=4.0, ct=1.5, twk=0.0, twt=0.0, name=""):
        self.b, self.S, self.sweep, self.etak = float(b), float(S), float(sweep), float(etak)
        self.cr, self.ct, self.twk, self.twt = float(cr), float(ct), float(twk), float(twt)
        self.name = name

    def copy(self, **kw):
        d = {k: getattr(self, k) for k in self.keys}
        d["name"] = self.name
        d.update(kw)
        return Design(**d)

    @property
    def ck(self):
        # S = b/2 [(cr+ck) etak + (ck+ct)(1-etak)]  =>  ck = 2S/b - cr etak - ct (1-etak)
        return 2.0 * self.S / self.b - self.cr * self.etak - self.ct * (1.0 - self.etak)

    @property
    def AR(self):
        return self.b ** 2 / self.S

    def chord(self, eta):
        return np.interp(eta, [0.0, self.etak, 1.0], [self.cr, self.ck, self.ct])

    @property
    def mac(self):
        eta = np.linspace(0, 1, 2001)
        c = self.chord(eta)
        return float(np.trapezoid(c * c, eta) / np.trapezoid(c, eta))

    def sweep_line(self, xc):
        """sweep [deg] of the x/c line, inboard and outboard panels"""
        t = math.tan(math.radians(self.sweep))
        yk, yt = self.etak * self.b / 2, self.b / 2
        sin_ = math.degrees(math.atan(t - xc * (self.cr - self.ck) / yk))
        sout = math.degrees(math.atan(t - xc * (self.ck - self.ct) / (yt - yk)))
        return sin_, sout

    def violations(self):
        """list of violated constraints (empty = feasible)"""
        v = []
        if self.b > SPAN_MAX + 1e-9: v.append("span")
        if self.cr < CROOT_MIN - 1e-9: v.append("root chord")
        if self.sweep > SWEEP_MAX + 1e-9 or self.sweep < -1e-9: v.append("sweep")
        if self.S > AREA_MAX + 1e-9: v.append("area")
        ck = self.ck
        # sensible planform: no reverse taper, positive chords
        if not (self.ct > 0.3 and ck >= self.ct - 1e-9 and ck <= self.cr + 1e-9): v.append("taper")
        if not (0.1 <= self.etak <= 0.9): v.append("crank")
        return v

    def asdict(self):
        d = {k: getattr(self, k) for k in self.keys}
        d.update(ck=self.ck, AR=self.AR, mac=self.mac, name=self.name,
                 taper=self.ct / self.cr, sweep_c4=self.sweep_line(0.25), sweep_te=self.sweep_line(1.0))
        return d

    def label(self):
        return ("b=%.2f S=%.2f LE=%.1f etak=%.2f cr=%.2f ck=%.2f ct=%.2f twk=%.2f twt=%.2f"
                % (self.b, self.S, self.sweep, self.etak, self.cr, self.ck, self.ct, self.twk, self.twt))


# --------------------------------------------------------------------------- polars
def read_polar(fn):
    a = np.loadtxt(fn, skiprows=1, ndmin=2)
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3]


def onset_of(aoa, flag):
    i = np.where(flag > 0)[0]
    return float(aoa[i[0]]) if len(i) else float("inf")


def mach_of(fn):
    m = re.search(r"_M(\d+\.\d+)", os.path.basename(fn))
    return float(m.group(1)) if m else None


def build_streamwise_polar(sources, mach_n, sweep, out, korn_dtc=0.0):
    """Write a streamwise NL-VLM polar for a strip at normal Mach `mach_n` (+ Korn shift korn_dtc).

    sources : {Mach: 2D polar file} (2D results normal to the leading edge)
    The 2D data are linearly interpolated in Mach between the two bracketing polars at the
    effective normal Mach Me = mach_n + korn_dtc (clamped to the available range: reported),
    then converted to streamwise quantities by simple sweep theory (course slide 32).
    Returns an info dict.
    """
    Ms = sorted(sources)
    Me = mach_n + korn_dtc
    if Me <= Ms[0]:
        M0 = M1 = Ms[0]
    elif Me >= Ms[-1]:
        M0 = M1 = Ms[-1]
    else:
        M1 = min(m for m in Ms if m >= Me)
        M0 = max(m for m in Ms if m <= Me)
    clamped = (Me < Ms[0] - 1e-9) or (Me > Ms[-1] + 1e-9)
    a0, l0, d0, f0 = read_polar(sources[M0])
    if M1 == M0:
        aoa, cl, cd = a0, l0, d0
        ons = onset_of(a0, f0)
        w = 0.0
    else:
        a1, l1, d1, f1 = read_polar(sources[M1])
        w = (Me - M0) / (M1 - M0)
        lo, hi = max(a0.min(), a1.min()), min(a0.max(), a1.max())
        aoa = np.unique(np.concatenate([a0[(a0 >= lo) & (a0 <= hi)], a1[(a1 >= lo) & (a1 <= hi)]]))
        # drop near-duplicates (quadratic spline of Polar.py would wiggle)
        keep = [0]
        for i in range(1, len(aoa)):
            if aoa[i] - aoa[keep[-1]] > 0.2: keep.append(i)
        aoa = aoa[keep]
        cl = (1 - w) * np.interp(aoa, a0, l0) + w * np.interp(aoa, a1, l1)
        cd = (1 - w) * np.interp(aoa, a0, d0) + w * np.interp(aoa, a1, d1)
        o0, o1 = onset_of(a0, f0), onset_of(a1, f1)
        if math.isinf(o0) or math.isinf(o1):
            ons = min(o0, o1)
        else:
            ons = (1 - w) * o0 + w * o1
    # insert the onset angle as a tabulated point so that the step is at the right angle
    if not math.isinf(ons) and aoa.min() < ons < aoa.max():
        j = np.argmin(abs(aoa - ons))
        if abs(aoa[j] - ons) < 0.2:
            aoa = aoa.copy(); aoa[j] = ons
        else:
            aoa = np.sort(np.append(aoa, ons))
    if M1 == M0:
        cl = np.interp(aoa, a0, l0); cd = np.interp(aoa, a0, d0)
    else:
        cl = (1 - w) * np.interp(aoa, a0, l0) + w * np.interp(aoa, a1, l1)
        cd = (1 - w) * np.interp(aoa, a0, d0) + w * np.interp(aoa, a1, d1)
    flag = (aoa >= ons - 1e-9).astype(int)
    cL = math.cos(math.radians(sweep))
    a_s = np.degrees(np.arctan(np.tan(np.radians(aoa)) * cL))
    with open(out, "w") as f:
        f.write("aoa cl cd buffet/stall  (streamwise, sweep %.2f deg, Mn %.4f, Me %.4f from %s)\n"
                % (sweep, mach_n, Me, ", ".join("M%.2f" % m for m in sorted({M0, M1}))))
        for a, l, d, g in zip(a_s, cl * cL ** 2, cd * cL ** 3, flag):
            f.write("%.6f %.10e %.10e %d\n" % (a, l, d, g))
    Polar._splines.cache_clear(); Polar.flagOnset.cache_clear()
    return dict(file=out, Mn=mach_n, Me=Me, M0=M0, M1=M1, w=w, clamped=clamped,
                onset_n=ons, onset_s=math.degrees(math.atan(math.tan(math.radians(ons)) * cL)) if not math.isinf(ons) else ons,
                sources={str(k): os.path.relpath(v, HERE) for k, v in sources.items()})


def polar_cl_onset(fn):
    a, l, d, f = read_polar(fn)
    o = onset_of(a, f)
    return float(np.interp(o, a, l)) if not math.isinf(o) else float("nan"), o


# --------------------------------------------------------------------------- fast influence
def _seg_vel(P, A, B, rcut=1.0e-12):
    """velocity induced at points P (N,3) by unit segments A->B (M,3): (N,M,3), same formula
    and same cut-off as vortexRing.influence"""
    r1 = P[:, None, :] - A[None, :, :]
    r2 = P[:, None, :] - B[None, :, :]
    c = np.cross(r1, r2)
    n1 = np.sqrt((r1 * r1).sum(-1)); n2 = np.sqrt((r2 * r2).sum(-1))
    sq = (c * c).sum(-1)
    r0 = (B - A)[None, :, :]
    r0r1 = (r0 * r1).sum(-1); r0r2 = (r0 * r2).sum(-1)
    bad = (n1 < rcut) | (n2 < rcut) | (sq < rcut)
    with np.errstate(divide="ignore", invalid="ignore"):
        coef = np.where(bad, 0.0, (r0r1 / n1 - r0r2 / n2) / (4.0 * math.pi * sq))
    return c * coef[..., None]


def _vel_sym(P, A, B, sym):
    v = _seg_vel(P, A, B)
    if sym:
        Pm = P.copy(); Pm[:, 1] *= -1.0
        vm = _seg_vel(Pm, A, B)
        vm[..., 1] *= -1.0
        v = v + vm
    return v


def _pts(panels, name):
    return np.array([[getattr(p, name).x, getattr(p, name).y, getattr(p, name).z] for p in panels])


# --------------------------------------------------------------------------- NL-VLM
class NLVLM(VLM):
    def __init__(self, *a, coupling="course", **kw):
        super().__init__(*a, **kw)
        self.coupling = coupling
        self.kc = 1.0  # set in setup (needs self.sweep)

    # --- vectorized influence matrix (identical to VLM.calcA)
    def calcA(self):
        P = _pts(self.panels, "center")
        nrm = _pts(self.panels, "normal")
        p1, p2, p3, p4 = (_pts(self.panels, k) for k in ("p1", "p2", "p3", "p4"))
        w1, w2, w3, w4 = (_pts(self.wakePanels, k) for k in ("p1", "p2", "p3", "p4"))
        N = self.size
        edges = [(p1, p4), (p4, p3), (p3, p2), (p2, p1)]
        Vb = sum(_vel_sym(P, a, b, self.sym) for a, b in edges)                # (N,N,3)
        Vd = sum(_vel_sym(P, a, b, self.sym) for a, b in (edges[1], edges[3]))
        wedges = [(w1, w4), (w4, w3), (w3, w2), (w2, w1)]
        Wb = sum(_vel_sym(P, a, b, self.sym) for a, b in wedges)               # (N,nj,3)
        Wd = sum(_vel_sym(P, a, b, self.sym) for a, b in (wedges[1], wedges[3]))
        te = np.arange(self.nj) * self.ni + self.ni - 1
        Vb[:, te, :] += Wb; Vd[:, te, :] += Wd
        self.A = np.einsum("nmk,nk->nm", Vb, nrm)
        for k in range(3):
            self.inducedDownwash[k] = Vd[:, :, k].copy()

    def calcA_course(self):
        VLM.calcA(self)

    # --- coupling variants
    def nonLinearCoupling(self):
        if self.kc == 1.0:
            rms = VLM.nonLinearCoupling(self)
        else:
            rms = self._coupling_k(self.kc)
        self.lastRms = rms
        return rms

    def _coupling_k(self, k):
        # course nonLinearCoupling with 2 pi -> 2 pi k (slides, slide 29-30: k = cos L)
        rms = 0.0
        aMin, aMax = Polar.polarRange()
        self.lowerExtrapolated = False; self.upperExtrapolated = False
        for j in range(self.nj):
            clInv = self.cl_sec[j]
            aDeg = (clInv / (2. * math.pi * k) - self.alphaCor[j]) * 180.0 / math.pi
            if aDeg < aMin: self.lowerExtrapolated = True
            if aDeg > aMax: self.upperExtrapolated = True
            self.dAlpha[j] = (Polar.ClPolar(aDeg) - clInv) / (2. * math.pi * k)
        if self.sym:
            self.dAlpha[0] += self.mu * 2.0 * (self.alphaCor[1] - self.alphaCor[0])
        for j in range(1, self.nj - 1):
            self.dAlpha[j] += self.mu * (self.alphaCor[j - 1] - 2.0 * self.alphaCor[j] + self.alphaCor[j + 1])
        self.dAlpha[self.nj - 1] += self.mu * (self.alphaCor[self.nj - 2] - self.alphaCor[self.nj - 1])
        for j in range(self.nj):
            self.dAlpha[j] *= self.omega
            self.alphaCor[j] += self.dAlpha[j]
            rms += self.dAlpha[j] ** 2
            for i in range(self.ni):
                ia = self.ni * j + i
                self.panels[ia].normal = self.panels[ia].normal.rotate(0.0, self.dAlpha[j] * 180. / math.pi, 0.0)
        return math.sqrt(rms) / float(self.nj)

    def alphaEff(self):
        return (self.cl_sec / (2. * math.pi * self.kc) - self.alphaCor) * 180.0 / math.pi

    def computeForcesAndMoment(self):
        if self.kc == 1.0:
            return VLM.computeForcesAndMoment(self)
        # same as course, with the effective angle of the 'slides' coupling
        VLM.computeForcesAndMoment(self)  # CL, CM, CDp (CDw/test overwritten below)
        ae = self.alphaEff()
        area = np.array([sum(self.panels[self.ni * j + i].Area() for i in range(self.ni)) for j in range(self.nj)])
        self.CDw[-1] = float(sum(Polar.CdPolar(a) * s for a, s in zip(ae, area)) / self.Sref)
        self.test[-1] = float(sum(Polar.getTestCriterion(a) for a in ae))

    # --- driver
    def setup(self):
        Polar.setPolarFile(self.polarFile)
        Polar._splines.cache_clear(); Polar.flagOnset.cache_clear()
        self.kc = math.cos(self.sweep) if self.coupling == "slides" else 1.0
        self.initializeWingCosine()
        for j in range(self.nj):
            for i in range(self.ni):
                ang = 1.0e-6 * math.sin(math.pi / self.nj * j)
                ia = self.ni * j + i
                self.panels[ia].normal = self.panels[ia].normal.rotate(0.0, ang, 0.0)
        for j in range(self.nj):
            self.centerChord[j] = 0.5 * (self.localChord[j] + self.localChord[j + 1])
        self.initializeWake()
        self.points = []
        return self

    def point(self, alpha):
        """one converged NL-VLM point at wing angle alpha (same steps as VLM.run)"""
        Polar.setPolarFile(self.polarFile)
        self.AOA.append(alpha)
        self.lowerExtrapolated = False; self.upperExtrapolated = False
        self.updateFreeStream(alpha); self.updateWake(); self.calcA()
        it, rms = 0, 1.0
        while (rms > self.tol and it < self.maxIter) or it < self.minIter:
            it += 1
            self.calcRHS(); self.solve(); self.postProcess(); self.getSpanload()
            rms = self.nonLinearCoupling() if self.nonLinear else 0.0
            if rms != rms:
                raise FloatingPointError("viscous coupling failed")
        self.postProcess()
        self.computeForcesAndMoment()
        self.computeInducedDragLiftingLine()
        ae = self.alphaEff()
        aMin, aMax = Polar.polarRange()
        ons = Polar.flagOnset(self.polarFile)
        q = 0.5 * self.density_dim * self.speed_dim ** 2
        S = 2.0 * self.Sref
        r = dict(alpha=float(alpha), CL=float(self.CL[-1]), CM=float(self.CM[-1]),
                 CDw=float(self.CDw[-1]), CDp=float(self.CDp[-1]), CDi=float(self.CDi_LL[-1]),
                 oswald=float(self.Oswald[-1]), nflag=int(self.test[-1]),
                 margin=float(ons - ae.max()), eta_crit=float(self.ypos[np.argmax(ae)] / self.span),
                 extrap_lo=bool(ae.min() < aMin - 1e-9), extrap_hi=bool(ae.max() > aMax + 1e-9),
                 iters=it, rms=float(rms), converged=bool(rms <= self.tol),
                 eta=(self.ypos / self.span).tolist(), alpha_e=ae.tolist(), cl=self.cl_sec.tolist(),
                 chord=self.centerChord.tolist(), dalpha=(np.array(self.alphaCor) * 180 / math.pi).tolist(),
                 root_moment=float(self.rootBendingMoment()))
        r["CD"] = r["CDw"] + r["CDp"] + r["CDi"]
        r["L"] = q * S * r["CL"]; r["D"] = q * S * r["CD"]
        r["Dw"], r["Dp"], r["Di"] = q * S * r["CDw"], q * S * r["CDp"], q * S * r["CDi"]
        self.points.append(r)
        return r

    def isocl(self, clt, alpha0=3.0, tol=1e-4, maxit=25):
        """course iso-CL loop: alpha0, alpha0+0.1, then secant on CL(alpha)"""
        hist = []
        alpha = alpha0
        for k in range(maxit):
            if k == 1:
                alpha += 0.1
            elif k > 1:
                a1, a2 = hist[-1], hist[-2]
                alpha -= (a1["CL"] - clt) / ((a1["CL"] - a2["CL"]) / (a1["alpha"] - a2["alpha"]))
            r = self.point(alpha)
            hist.append(r)
            if abs(r["CL"] - clt) <= tol:
                r["isocl_iters"] = k + 1
                return r
        r["isocl_iters"] = maxit
        r["isocl_failed"] = True
        return r


def make_vlm(d, fl, polar_file, ni=4, nj=25, coupling="course", mu=0.01, omega=0.5, maxIter=100, tol=1e-5):
    return NLVLM(ni=ni, nj=nj, span=d.b / 2.0, sweep=d.sweep, Sref=d.S / 2.0, Sym=True, nonLinear=True,
                 wingType="cosine", alphaRange=[0.0], mu=mu,
                 twistEta=[0.0, d.etak, 1.0], twist=[0.0, -d.twk, -d.twt],   # VLM twist > 0 = nose down
                 chordEta=[0.0, d.etak, 1.0], chordVal=[d.cr, d.ck, d.ct],
                 omega=omega, maxIter=maxIter, tol=tol, prefix="x",
                 viscosity=fl["mu"], density=fl["rho"], speed=fl["V"],
                 polarFile=polar_file, coupling=coupling).setup()


@contextlib.contextmanager
def quiet():
    with contextlib.redirect_stdout(io.StringIO()):
        yield


# --------------------------------------------------------------------------- searches
def onset_search(d, fl, polar_file, a_lo=None, a_hi=None, tol_a=0.02, **kw):
    """Wing angle at which the first strip reaches the flag onset (margin = 0), by secant /
    bisection on margin(alpha) (margin is continuous in alpha). Returns (point at onset, all points).
    Used for wing 1 (CL_max, critical-section method) and wing 2 (buffet-onset CL)."""
    with quiet():
        v = make_vlm(d, fl, polar_file, **kw)
        pts = []
        def ev(a):
            r = v.point(a); pts.append(r); return r
        a = 0.0 if a_lo is None else a_lo
        r = ev(a)
        # bracket: step up in alpha until margin < 0
        step = max(1.0, 0.8 * r["margin"])
        lo, hi = (r, None) if r["margin"] > 0 else (None, r)
        n = 0
        while (lo is None or hi is None) and n < 30:
            n += 1
            if hi is None:
                a = lo["alpha"] + max(0.25, min(4.0, 0.9 * lo["margin"] + 0.25))
                r = ev(a)
                if r["margin"] > 0: lo = r
                else: hi = r
            else:
                a = hi["alpha"] - 2.0
                r = ev(a)
                if r["margin"] > 0: lo = r
                else: hi = r
        if lo is None or hi is None:
            return None, pts
        # regula falsi with bisection safeguard
        for k in range(30):
            if hi["alpha"] - lo["alpha"] < tol_a:
                break
            t = lo["margin"] / (lo["margin"] - hi["margin"])
            t = min(max(t, 0.15), 0.85)
            a = lo["alpha"] + t * (hi["alpha"] - lo["alpha"])
            r = ev(a)
            if r["margin"] > 0: lo = r
            else: hi = r
        # onset point: interpolate linearly between the bracketing points (margin = 0)
        t = lo["margin"] / (lo["margin"] - hi["margin"])
        on = dict(lo)
        for k in ("alpha", "CL", "CDw", "CDp", "CDi", "CD", "L", "D"):
            on[k] = lo[k] + t * (hi[k] - lo[k])
        on["margin"] = 0.0
        on["bracket"] = [lo["alpha"], hi["alpha"]]
        on["last_valid"] = lo
        return on, pts


def isocl_eval(d, fl, polar_file, clt, alpha0=2.0, **kw):
    with quiet():
        v = make_vlm(d, fl, polar_file, **kw)
        return v.isocl(clt, alpha0=alpha0)


def strip_arrays(r):
    return {k: np.array(r[k]) for k in ("eta", "alpha_e", "cl", "chord")}
