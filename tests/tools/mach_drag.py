"""The Mach-dependent drag laws as docs/theory/physics/exchange/drag.md states them (Carlson-Hoglund, Henderson as
his 1976 paper prints it, eqs. (1)-(3), Crowe and Hermsen after Shimada 2006 eqs. 23-24; Wen-Yu the incompressible
base), vectorised with numpy, and the slope of the drag force along the slip: 1 + dln(Cd Re)/dln w with Re and Ma
both proportional to the slip w at a fixed gas state (gamma and Tr = Tp/Tg fixed), by central differences.
eps = 1e-20 where the page puts it. Independent of src/lib/Lib_Drag.f90: written from the page's formulas."""
import numpy as np

EPS = 1e-20
LAWS = ("Carlson-Hoglund", "Henderson", "Crowe", "Hermsen")


def wen_yu(Re):
    return np.where(Re <= 1000.0, 24.0 / (Re + EPS) * (1.0 + 0.15 * Re ** 0.687), 0.43)


def carlson_hoglund(Re, Ma, G, Tr):
    return wen_yu(Re) * (1.0 + np.exp(-0.427 / (Ma ** 4.63 + EPS) - 3.0 / (Re ** 0.88 + EPS))) / \
        (1.0 + Ma / (Re + EPS) * (3.82 + 1.28 * np.exp(-1.25 * Re / (Ma + EPS))))


def _henderson_sub(Re, Ma, G, Tr):
    s = Ma * np.sqrt(G / 2.0)
    q = 0.03 * Re + 0.48 * np.sqrt(Re)
    return (24.0 / (Re + s * (4.33 + (3.65 - 1.53 * Tr) / (1.0 + 0.353 * Tr) * np.exp(-0.247 * Re / (s + EPS))) + EPS)
            + np.exp(-0.5 * Ma / (np.sqrt(Re) + EPS)) * ((4.5 + 0.38 * q) / (1.0 + q) + 0.1 * Ma ** 2 + 0.2 * Ma ** 8)
            + 0.6 * s * (1.0 - np.exp(-Ma / (Re + EPS))))


def _henderson_sup(Re, Ma, G, Tr):
    s = Ma * np.sqrt(G / 2.0)
    r = 1.86 * np.sqrt(Ma / (Re + EPS))
    return (0.9 + 0.34 / (Ma ** 2 + EPS) + r * (2.0 + 2.0 / (s ** 2 + EPS) + 1.058 * np.sqrt(Tr) / (s + EPS)
                                                 - 1.0 / (s ** 4 + EPS))) / (1.0 + r)


def henderson(Re, Ma, G, Tr):
    Re, Ma, G, Tr = np.broadcast_arrays(*(np.asarray(x, dtype=float) for x in (Re, Ma, G, Tr)))
    c1 = _henderson_sub(Re, np.ones_like(Ma), G, Tr)
    c2 = _henderson_sup(Re, np.full_like(Ma, 1.75), G, Tr)
    return np.where(Ma <= 1.0, _henderson_sub(Re, np.minimum(Ma, 1.0), G, Tr),
                    np.where(Ma >= 1.75, _henderson_sup(Re, np.maximum(Ma, 1.75), G, Tr),
                             c1 + 4.0 / 3.0 * (Ma - 1.0) * (c2 - c1)))


def _crowe_form(Re, Ma, G, g, h):
    return 2.0 + (wen_yu(Re) - 2.0) * np.exp(-3.07 * np.sqrt(G) * Ma * g / (Re + EPS)) + \
        h / (Ma * np.sqrt(G) + EPS) * np.exp(-Re / (2.0 * Ma + EPS))


def crowe(Re, Ma, G, Tr):
    g = 10.0 ** (1.25 * (1.0 + np.tanh(0.77 * np.log10(Re + EPS) - 1.92)))
    h = 2.3 + 1.7 * np.sqrt(Tr) - 2.3 * np.tanh(1.17 * np.log10(Ma + EPS))
    return _crowe_form(Re, Ma, G, g, h)


def hermsen(Re, Ma, G, Tr):
    g = (1.0 + Re * (12.278 + 0.548 * Re)) / (1.0 + 11.278 * Re)
    h = 5.6 / (1.0 + Ma) + 1.7 * np.sqrt(Tr)
    return _crowe_form(Re, Ma, G, g, h)


CD = {"Carlson-Hoglund": carlson_hoglund, "Henderson": henderson, "Crowe": crowe, "Hermsen": hermsen}


def cd(law, Re, Ma, G=1.4, Tr=1.0):
    with np.errstate(all="ignore"):
        return CD[law](np.asarray(Re, dtype=float), np.asarray(Ma, dtype=float), G, Tr)


def slope(law, Re, Ma, G=1.4, Tr=1.0, h=1e-6):
    """1 + dln(Cd Re)/dln w along the slip, central differences of relative step h (nan where not finite)"""
    Re, Ma = np.asarray(Re, dtype=float), np.asarray(Ma, dtype=float)
    with np.errstate(all="ignore"):
        lp = np.log(cd(law, Re * (1 + h), Ma * (1 + h), G, Tr) * Re * (1 + h))
        lm = np.log(cd(law, Re * (1 - h), Ma * (1 - h), G, Tr) * Re * (1 - h))
        s = 1.0 + (lp - lm) / (np.log1p(h) - np.log1p(-h))
    return np.where(np.isfinite(s), s, np.nan)


def slope_mach0(law, Re, G=1.4, Tr=1.0, h=1e-6):
    """1 + dln(Cd Re)/dln Re at Ma = 0: the slope the Reynolds table of the other laws takes"""
    return slope(law, Re, np.zeros_like(np.asarray(Re, dtype=float)), G, Tr, h)


def drag_rate(law, d, w, gas, Tr=1.0, rho_p=2950.0):
    """the secant drag rate [1/s] of a parcel of diameter d at slip w (Re floored at 1e-6, as the offer)"""
    Re = max(gas["rho"] * abs(w) * d / gas["mu"], 1e-6)
    Ma = abs(w) / np.sqrt(gas["gam"] * gas["R"] * gas["T"])
    return 0.75 * float(cd(law, Re, Ma, gas["gam"], Tr)) * Re * gas["mu"] / (rho_p * d * d)


def one_step(law, d, w, dt, p, gas, Tr=1.0):
    """the slip after one shared step of p stages (Shu-Osher rows, the drag at each stage's slip)"""
    w0 = w
    for c in {1: (1.0,), 2: (1.0, 0.5), 3: (1.0, 0.25, 2.0 / 3.0)}[p]:
        w = w0 + c * (w - w0 - dt * drag_rate(law, d, w, gas, Tr) * w)
    return w


def exact_slip(law, d, w, dt, gas, Tr=1.0, n=2000):
    """the slip after dt, RK4 on n substeps"""
    h = dt / n
    f = lambda x: -drag_rate(law, d, x, gas, Tr) * x
    for _ in range(n):
        k1 = f(w); k2 = f(w + 0.5 * h * k1); k3 = f(w + 0.5 * h * k2); k4 = f(w + h * k3)
        w += h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return w
