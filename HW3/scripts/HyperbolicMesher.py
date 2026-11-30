import sys
import warnings

import numpy as np
from scipy.interpolate import CubicSpline


# ----------------------------------------------------------------------------
# Small geometric helpers
# ----------------------------------------------------------------------------
#
# Conventions used throughout:
#   * Wall points are ordered CLOCKWISE: TE (lower) -> LE -> TE (upper).
#     With this ordering, the outward normal is the tangent rotated by +90 deg,
#     n = (-ty, tx), and the (i, j) grid has a positive Jacobian.
#   * The first and last points of every i-line are the SAME physical point
#     (the trailing-edge seam / wake cut of the O-grid). Their true neighbours
#     are therefore i = 1 and i = N-2, not each other.

def _signed_area(coords: np.ndarray) -> float:
    """Shoelace formula. > 0 for a counter-clockwise contour, < 0 for clockwise."""
    x, y = coords[:, 0], coords[:, 1]
    return 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)


def _seam_neighbors(a: np.ndarray):
    """
    Previous/next neighbours along an i-line whose first and last entries
    are the same physical point (O-grid seam). Works on arrays of shape
    (N, ...) along axis 0.
    """
    prev = np.empty_like(a)
    nxt = np.empty_like(a)
    prev[1:] = a[:-1]
    prev[0] = a[-2]
    nxt[:-1] = a[1:]
    nxt[-1] = a[1]
    return prev, nxt


def _close_seam(p: np.ndarray):
    """Force the two seam points to coincide exactly (in place)."""
    avg = 0.5 * (p[0] + p[-1])
    p[0] = avg
    p[-1] = avg


def _normalize(v: np.ndarray) -> np.ndarray:
    norm = np.linalg.norm(v, axis=-1, keepdims=True)
    return v / np.maximum(norm, 1e-14)


# ----------------------------------------------------------------------------
# Airfoil geometry
# ----------------------------------------------------------------------------

def _surface_distribution(n_side: int, cosine_spacing: bool) -> np.ndarray:
    """Fraction in [0, 1] with n_side points, clustered at both ends if cosine."""
    if cosine_spacing:
        beta = np.linspace(0.0, np.pi, n_side)
        return 0.5 * (1.0 - np.cos(beta))
    return np.linspace(0.0, 1.0, n_side)


def _assemble_clockwise(xu, yu, xl, yl):
    """Upper and lower surfaces given LE -> TE; returns TE(lower) -> LE -> TE(upper)."""
    X = np.concatenate((np.flip(xl), xu[1:]))
    Y = np.concatenate((np.flip(yl), yu[1:]))
    return np.vstack((X, Y)).T


def naca4_generator(naca_code: str, num_points: int, cosine_spacing: bool = True,
                    closed_te: bool = True):
    """
    Generates the coordinates of a NACA 4-digit airfoil (closed trailing edge).

    Args:
        naca_code (str): The 4-digit NACA code (e.g., '2412').
        num_points (int): Total number of points on the surface (odd -> point at LE).
        cosine_spacing (bool): If True, clusters points at the leading and trailing edges.
        closed_te (bool): True: modified coefficient, closed TE. False: original
                          NACA definition, blunt TE (the two TE points differ).

    Returns:
        np.ndarray: (num_points, 2) array ordered TE (lower) -> LE -> TE (upper).
                    The first and last points coincide when closed_te is True.
    """
    if len(naca_code) != 4 or not naca_code.isdigit():
        raise ValueError("NACA code must be a 4-digit string.")
    if num_points % 2 == 0:
        print("Warning: num_points should be odd for a point at the leading edge. Incrementing by 1.")
        num_points += 1

    m = float(naca_code[0]) / 100.0
    p = float(naca_code[1]) / 10.0
    t = float(naca_code[2:]) / 100.0

    if m > 0.0 and p == 0.0:
        raise ValueError(f"NACA {naca_code}: non-zero camber requires a non-zero camber position.")

    n_side = (num_points + 1) // 2
    x = _surface_distribution(n_side, cosine_spacing)

    # Thickness distribution: last coefficient -0.1036 closes the TE (default);
    # the original NACA value -0.1015 gives a blunt TE of thickness 0.021 t.
    a4 = -0.1036 if closed_te else -0.1015
    yt = 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 + a4 * x**4)

    yc = np.zeros_like(x)
    dyc_dx = np.zeros_like(x)
    if m > 0.0:
        front = x < p
        back = ~front
        yc[front] = (m / p**2) * (2 * p * x[front] - x[front]**2)
        dyc_dx[front] = (2 * m / p**2) * (p - x[front])
        yc[back] = (m / (1 - p)**2) * ((1 - 2 * p) + 2 * p * x[back] - x[back]**2)
        dyc_dx[back] = (2 * m / (1 - p)**2) * (p - x[back])

    theta = np.arctan(dyc_dx)
    xu, yu = x - yt * np.sin(theta), yc + yt * np.cos(theta)
    xl, yl = x + yt * np.sin(theta), yc - yt * np.cos(theta)

    return _assemble_clockwise(xu, yu, xl, yl)


def naca5_generator(naca_code: str, num_points: int, cosine_spacing: bool = True,
                    closed_te: bool = True):
    """
    Generates the coordinates of a standard (non-reflex) NACA 5-digit airfoil,
    e.g. '23012'. Digits: L P Q TT
        L  : design lift coefficient = 0.15 * L
        P  : position of max camber = 0.05 * P
        Q  : 0 = standard camber (reflex Q = 1 not supported)
        TT : thickness in percent of chord

    Returns:
        np.ndarray: (num_points, 2) array ordered TE (lower) -> LE -> TE (upper).
    """
    if len(naca_code) != 5 or not naca_code.isdigit():
        raise ValueError("NACA code must be a 5-digit string.")
    if num_points % 2 == 0:
        print("Warning: num_points should be odd for a point at the leading edge. Incrementing by 1.")
        num_points += 1

    L = int(naca_code[0])
    p_key = int(naca_code[1])
    q = int(naca_code[2])
    t = float(naca_code[3:]) / 100.0

    if q != 0:
        raise NotImplementedError("NACA 5-digit reflex camber (e.g., '23112') is not supported. Only standard 'LP0TT' series.")
    if L == 0:
        raise ValueError("First digit L must be >= 1 (design Cl = 0.15 L).")

    # Tabulated constants for the standard series at design Cl = 0.3 (L = 2)
    p_map = {
        1: (0.05, 0.0580, 361.4),
        2: (0.10, 0.1260, 51.64),
        3: (0.15, 0.2025, 15.957),
        4: (0.20, 0.2900, 6.643),
        5: (0.25, 0.3910, 3.230),
    }
    if p_key not in p_map:
        raise ValueError(f"Invalid camber parameter 'P={p_key}'. Must be in [1, 2, 3, 4, 5].")
    _, m, k1 = p_map[p_key]

    # The camber line scales linearly with the design lift coefficient
    cl_scale = L / 2.0

    n_side = (num_points + 1) // 2
    x = _surface_distribution(n_side, cosine_spacing)

    # Thickness distribution: last coefficient -0.1036 closes the TE (default);
    # the original NACA value -0.1015 gives a blunt TE of thickness 0.021 t.
    a4 = -0.1036 if closed_te else -0.1015
    yt = 5 * t * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 + a4 * x**4)

    yc = np.zeros_like(x)
    dyc_dx = np.zeros_like(x)
    front = x < m
    back = ~front
    yc[front] = (k1 / 6.0) * (x[front]**3 - 3 * m * x[front]**2 + m**2 * (3 - m) * x[front])
    dyc_dx[front] = (k1 / 6.0) * (3 * x[front]**2 - 6 * m * x[front] + m**2 * (3 - m))
    yc[back] = (k1 * m**3 / 6.0) * (1 - x[back])
    dyc_dx[back] = -(k1 * m**3 / 6.0)
    yc *= cl_scale
    dyc_dx *= cl_scale

    theta = np.arctan(dyc_dx)
    xu, yu = x - yt * np.sin(theta), yc + yt * np.cos(theta)
    xl, yl = x + yt * np.sin(theta), yc - yt * np.cos(theta)

    return _assemble_clockwise(xu, yu, xl, yl)


def _load_coordinates(filename: str) -> np.ndarray:
    """
    Reads an airfoil .dat file in either Selig or Lednicer format.
    Non-numeric lines (title, blank lines) are skipped.

    Returns the contour as a single (N, 2) array (orientation not yet fixed).
    """
    rows = []
    with open(filename, "r") as f:
        for line in f:
            parts = line.replace(",", " ").split()
            if len(parts) < 2:
                continue
            try:
                rows.append((float(parts[0]), float(parts[1])))
            except ValueError:
                continue
    if len(rows) < 5:
        raise ValueError(f"Could not find airfoil coordinates in {filename}.")
    data = np.array(rows)

    # Lednicer: first numeric line holds the point counts (e.g. "103.  103.")
    nu, nl = data[0]
    if nu > 1.5 and nl > 1.5 and nu == int(nu) and nl == int(nl):
        nu, nl = int(nu), int(nl)
        upper = data[1:1 + nu]            # LE -> TE
        lower = data[1 + nu:1 + nu + nl]  # LE -> TE
        if len(upper) != nu or len(lower) != nl:
            raise ValueError(f"Inconsistent Lednicer point counts in {filename}.")
        return np.vstack((lower[::-1], upper[1:]))  # TE(lower) -> LE -> TE(upper)

    # Two surfaces given LE -> TE one after the other, without the count line:
    # detected by a jump back from the TE to the LE in the middle of the data.
    chord = np.ptp(data[:, 0])
    jumps = np.where(np.diff(data[:, 0]) < -0.5 * chord)[0]
    if len(jumps) == 1:
        k = jumps[0] + 1
        s1, s2 = data[:k], data[k:]
        if np.mean(s1[:, 1]) < np.mean(s2[:, 1]):
            s1, s2 = s2, s1                       # s1 = upper, s2 = lower
        if np.linalg.norm(s1[0] - s2[0]) < 1e-9 * max(chord, 1.0):
            s2 = s2[1:]                           # shared LE point
        return np.vstack((s2[::-1], s1))          # TE(lower) -> LE -> TE(upper)

    return data  # Selig (or similar single-loop) format


def _stretched_distribution(n: int, ds_start: float, ds_end: float, max_ratio: float = 1.1) -> np.ndarray:
    """
    n points on [0, 1] with prescribed first and last intervals (as fractions
    of the length). The spacing grows geometrically (ratio max_ratio) away
    from each end and is capped at a uniform value in the middle, chosen so
    the intervals add up to 1:

        d_i = min(ds_start * r**i, ds_end * r**(N-1-i), d_max)

    If n points cannot cover the length with this ratio, the ratio is
    increased (with a warning): add points or increase the end spacings.
    """
    N = n - 1
    if ds_start * N >= 1.0 or ds_end * N >= 1.0:
        warnings.warn("End spacing too large for the number of points; using uniform spacing.")
        return np.linspace(0.0, 1.0, n)

    i = np.arange(N)
    r = max_ratio

    def spacings(r, d_max):
        return np.minimum(np.minimum(ds_start * r**i, ds_end * r**(N - 1 - i)), d_max)

    while spacings(r, np.inf).sum() < 1.0:
        r *= 1.005
    if r > max_ratio * 1.0001:
        warnings.warn(f"Surface stretching ratio raised to {r:.3f} (> {max_ratio}) to fit {n} points; "
                      "add points or increase the end spacings.")

    lo, hi = min(ds_start, ds_end), 1.0       # sum(lo) < 1 <= sum(hi)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if spacings(r, mid).sum() < 1.0:
            lo = mid
        else:
            hi = mid
    d = spacings(r, hi)
    s = np.concatenate(([0.0], np.cumsum(d)))
    return s / s[-1]


def repanel_airfoil(coords: np.ndarray, num_points: int, le_spacing: float = None,
                    te_spacing: float = None, max_ratio: float = 1.1,
                    n_te_cells: int = 4, te_gap_tol: float = 1e-5, verbose: bool = True):
    """
    Re-panels an airfoil contour and orders it for the O-grid.

    * The orientation is detected from the signed area, so contours ordered
      upper-first (counter-clockwise) or lower-first both work.
    * The contour is split at the true leading edge (minimum x of a cubic
      spline through the data), and each surface is re-panelled separately in
      arc length.
    * Surface distribution:
        - le_spacing is None: cosine spacing (clusters equally at LE and TE,
          with large stretching ratios next to both ends);
        - otherwise: first cell le_spacing (in chords, along the surface) at the
          LE, te_spacing at the TE, geometric growth limited to max_ratio, and
          uniform spacing in between (mid-chord, where shocks sit).
          te_spacing = None uses the blunt-TE base cell size (gap / n_te_cells)
          so the surface and the base cells match, or le_spacing for a sharp TE.
    * A blunt trailing edge (gap > te_gap_tol * chord) is closed with
      n_te_cells cells along the base; the seam is placed at its midpoint.

    Args:
        coords (np.ndarray): (N, 2) contour, either orientation.
        num_points (int): Number of points on the airfoil surface (odd).
        le_spacing (float or None): Surface spacing at the LE, in chords.
        te_spacing (float or None): Surface spacing at the TE, in chords.
        max_ratio (float): Maximum ratio between adjacent surface intervals.
        n_te_cells (int): Number of cells across a blunt TE base (even).
        te_gap_tol (float): TE gap, relative to chord, below which the TE is
                            considered closed.

    Returns:
        np.ndarray: (M, 2) array ordered TE -> lower -> LE -> upper -> TE, with
                    the first and last points coincident. M = num_points for a
                    sharp TE and num_points + n_te_cells for a blunt TE.
    """
    if num_points % 2 == 0:
        print("Warning: num_points should be odd for a point at the leading edge. Incrementing by 1.")
        num_points += 1
    if n_te_cells % 2 != 0 or n_te_cells < 2:
        raise ValueError("n_te_cells must be an even number >= 2.")

    coords = np.array(coords, dtype=float)

    # Remove consecutive duplicate points (they break the arc-length spline)
    keep = np.r_[True, np.linalg.norm(np.diff(coords, axis=0), axis=1) > 1e-12]
    coords = coords[keep]

    # Enforce clockwise ordering: TE(lower) -> LE -> TE(upper)
    if _signed_area(coords) > 0.0:
        coords = coords[::-1]

    chord = coords[:, 0].max() - coords[:, 0].min()
    te_gap = np.linalg.norm(coords[0] - coords[-1])
    blunt_te = te_gap > te_gap_tol * chord
    if not blunt_te:
        _close_seam(coords)

    # Arc-length parametrisation and a single spline through the LE
    s = np.concatenate(([0.0], np.cumsum(np.linalg.norm(np.diff(coords, axis=0), axis=1))))
    spl_x = CubicSpline(s, coords[:, 0])
    spl_y = CubicSpline(s, coords[:, 1])

    # Locate the true LE (min x of the spline) near the data minimum
    i_le = int(np.argmin(coords[:, 0]))
    s_lo = s[max(i_le - 2, 0)]
    s_hi = s[min(i_le + 2, len(s) - 1)]
    s_fine = np.linspace(s_lo, s_hi, 4001)
    s_le = s_fine[np.argmin(spl_x(s_fine))]

    # Re-panel each surface separately
    n_side = (num_points + 1) // 2
    len_lower, len_upper = s_le, s[-1] - s_le
    if le_spacing is None:
        f_lower = f_upper = _surface_distribution(n_side, cosine_spacing=True)
    else:
        if te_spacing is None:
            te_spacing = te_gap / n_te_cells if blunt_te else le_spacing
        le_sp, te_sp = le_spacing * chord, te_spacing * chord
        f_lower = _stretched_distribution(n_side, le_sp / len_lower, te_sp / len_lower, max_ratio)
        f_upper = _stretched_distribution(n_side, le_sp / len_upper, te_sp / len_upper, max_ratio)
    s_lower = s_le * (1.0 - f_lower[::-1])     # TE(lower) -> LE
    s_upper = s_le + len_upper * f_upper       # LE -> TE(upper)
    s_new = np.concatenate((s_lower, s_upper[1:]))

    wall = np.vstack((spl_x(s_new), spl_y(s_new))).T

    if not blunt_te:
        _close_seam(wall)
        return wall

    # Blunt TE: discretise the base, seam at its midpoint
    k = n_te_cells // 2
    te_lower, te_upper = wall[0], wall[-1]
    mid = 0.5 * (te_lower + te_upper)
    a = np.arange(k) / k                                  # 0, 1/k, ..., (k-1)/k
    base_lower = mid + (te_lower - mid) * a[:, None]      # mid -> TE lower (excl.)
    base_upper = te_upper + (mid - te_upper) * (a[:, None] + 1.0 / k)  # TE upper (excl.) -> mid
    if verbose:
        print(f"Blunt trailing edge detected (gap = {te_gap / chord:.2e} c): "
              f"adding {n_te_cells} cells across the base.")
    return np.vstack((base_lower, wall, base_upper))


def _data_resolution(coords: np.ndarray, max_decimals: int = 9) -> float:
    """Smallest decimal unit in which all coordinates are written (e.g. 1e-4 for '0.0092')."""
    for d in range(1, max_decimals + 1):
        scaled = coords * 10.0**d
        if np.allclose(scaled, np.round(scaled), atol=1e-3):
            return 10.0**(-d)
    return 10.0**(-max_decimals)


def smooth_contour(coords: np.ndarray, resolution: float = None, degree: int = 5,
                   factor: float = 0.5, n_out: int = 8001, verbose: bool = True) -> np.ndarray:
    """
    Removes the noise that coordinate rounding puts in the curvature of an
    airfoil contour, using a parametric smoothing spline (FITPACK splprep).

    Tabulated airfoils are usually written with 4-6 decimals. An interpolating
    spline reproduces that rounding exactly, which shows up as curvature
    oscillations along the surface (e.g. many sign changes on a surface that
    should be convex), and in an Euler solution as spurious
    expansion/compression waves. The smoothing spline instead fits the data
    within its precision:

        sum_i w_i**2 |P(u_i) - P_i|**2 <= factor * m,   w_i = 1 / sigma,
        sigma = resolution / sqrt(12)   (std of a uniform rounding error)

    The two end points (trailing edge) are given very large weights so the
    TE position and thickness are kept.

    Args:
        coords (np.ndarray): (m, 2) contour, single loop TE -> LE -> TE.
        resolution (float or None): Rounding unit of the data. None detects it
            from the number of decimals in the coordinates.
        degree (int): Spline degree (5 gives a smooth curvature derivative).
        factor (float): Smoothing level relative to the statistically expected
            residual (1.0); 0.5 keeps the curve within the rounding error.
        n_out (int): Number of points of the dense, smoothed contour returned.

    Returns:
        np.ndarray: (n_out, 2) smoothed contour, same orientation and end points.
    """
    from scipy.interpolate import splprep, splev

    c = np.array(coords, dtype=float)
    keep = np.r_[True, np.linalg.norm(np.diff(c, axis=0), axis=1) > 1e-12]
    c = c[keep]

    if resolution is None:
        resolution = _data_resolution(c)
    sigma = resolution / np.sqrt(12.0)

    d = np.concatenate(([0.0], np.cumsum(np.linalg.norm(np.diff(c, axis=0), axis=1))))
    u = d / d[-1]
    w = np.full(len(c), 1.0 / sigma)
    w[0] = w[-1] = 1.0e3 / sigma

    tck, _ = splprep([c[:, 0], c[:, 1]], u=u, w=w, s=factor * len(c), k=degree)
    uu = np.linspace(0.0, 1.0, n_out)
    out = np.vstack(splev(uu, tck)).T
    out[0], out[-1] = c[0], c[-1]

    if verbose:
        dev = np.linalg.norm(np.vstack(splev(u, tck)).T - c, axis=1)
        print(f"Geometry smoothing: data resolution {resolution:.0e}, "
              f"max deviation from data {dev.max():.1e} (rms {np.sqrt(np.mean(dev**2)):.1e}).")
    return out


def read_airfoil_file(filename: str, num_points: int, le_spacing: float = None,
                      te_spacing: float = None, max_ratio: float = 1.1,
                      n_te_cells: int = 4, te_gap_tol: float = 1e-5,
                      smooth: bool = True, smoothing_factor: float = 0.5):
    """
    Reads an airfoil coordinate file (Selig, Lednicer, or two LE -> TE surfaces
    without a header), optionally smooths it (see smooth_contour) and
    re-panels it with repanel_airfoil (see its docstring for the other
    arguments).
    """
    coords = _load_coordinates(filename)
    if smooth:
        coords = smooth_contour(coords, factor=smoothing_factor)
    return repanel_airfoil(coords, num_points, le_spacing, te_spacing,
                           max_ratio, n_te_cells, te_gap_tol)


def generate_airfoil(naca_code: str, num_points: int, cosine_spacing: bool = True,
                     closed_te: bool = True):
    """Selects the correct NACA generator based on the code length."""
    if len(naca_code) == 4:
        print(f"Generating NACA {naca_code} (4-digit) airfoil geometry...")
        return naca4_generator(naca_code, num_points, cosine_spacing, closed_te)
    elif len(naca_code) == 5:
        print(f"Generating NACA {naca_code} (5-digit) airfoil geometry...")
        return naca5_generator(naca_code, num_points, cosine_spacing, closed_te)
    raise ValueError(f"Invalid NACA code '{naca_code}'. Must be 4 or 5 digits.")


# ----------------------------------------------------------------------------
# Grid generation
# ----------------------------------------------------------------------------

def hyperbolic_mesher(wall_points: np.ndarray, n_layers: int, initial_step: float, growth_factor: float,
                      smoothing_factor: float = 0.3, smoothing_iterations: int = 2,
                      smoothing_ramp_layers: int = 10, blend_distance: float = 1.0,
                      max_smoothing_iterations: int = 50, te_direction=None):
    """
    Generates a 2D O-type grid around an airfoil by marching outwards along
    smoothed normals (normal extrusion + explicit layer smoothing).

    Each layer j+1 is obtained from layer j by
        1. computing the outward normal from seam-aware central differences,
        2. filtering the normals with a symmetric 1-2-1 filter and renormalising
           them, so the step length is exactly the requested one,
        3. using the TE bisector (or te_direction, if given) at the seam,
        4. blending the normal towards the radial direction from the airfoil
           centre, with weight beta = min(1, d / (blend_distance * chord))**2,
           where d is the distance already marched. beta ~ 0 near the wall
           (orthogonal cells), beta = 1 beyond blend_distance chords: radial
           lines cannot cross, which protects concave regions (aft-loaded /
           supercritical lower surfaces) and gives a circular farfield,
        5. stepping by initial_step * growth_factor**j,
        6. applying Laplacian smoothing to the new layer. Its strength ramps
           linearly from 0 at the wall to smoothing_factor at layer
           smoothing_ramp_layers, and the number of passes grows with the ratio
           step / (median spacing along the layer), because a single explicit
           pass cannot keep up once the marching step exceeds the i-spacing.

    Args:
        wall_points (np.ndarray): (I_max, 2) airfoil coordinates ordered
            TE(lower) -> LE -> TE(upper), first and last points coincident.
            A counter-clockwise input is flipped automatically.
        n_layers (int): Number of grid lines in the marching direction (J_max).
        initial_step (float): Wall-normal spacing of the first cell.
        growth_factor (float): Geometric growth of the marching step.
        smoothing_factor (float): Laplacian smoothing coefficient (0 to 0.5).
        smoothing_iterations (int): Minimum smoothing passes per layer.
        smoothing_ramp_layers (int): Number of layers over which the smoothing
            ramps up from 0 (0 = full smoothing from the first layer).
        blend_distance (float): Distance, in chords, after which the marching
            direction is purely radial (None or 0 disables the blending).
        max_smoothing_iterations (int): Cap on the adaptive number of passes.
        te_direction (tuple or None): Marching direction imposed at the seam.
            None uses the TE bisector (recommended for cambered airfoils);
            (1.0, 0.0) aligns the wake cut with the x axis.

    Returns:
        np.ndarray: Grid of shape (I_max, J_max, 2).
    """
    if not 0.0 <= smoothing_factor <= 0.5:
        raise ValueError("smoothing_factor must be in [0, 0.5] (explicit Laplacian stability).")

    pts = np.array(wall_points, dtype=float)
    scale = np.ptp(pts, axis=0).max()
    if np.linalg.norm(pts[0] - pts[-1]) > 1e-8 * scale:
        raise ValueError("wall_points[0] and wall_points[-1] must coincide (closed O-grid seam).")
    _close_seam(pts)
    if _signed_area(pts[:-1]) > 0.0:
        warnings.warn("Wall points are counter-clockwise; reversing to TE(lower) -> LE -> TE(upper).")
        pts = pts[::-1].copy()

    te_dir = None if te_direction is None else _normalize(np.asarray(te_direction, dtype=float))

    chord = np.ptp(pts[:, 0])
    centre = np.array([0.5 * (pts[:, 0].min() + pts[:, 0].max()), pts[:, 1].mean()])
    d_blend = blend_distance * chord if blend_distance else None

    i_max = pts.shape[0]
    mesh = np.zeros((i_max, n_layers, 2))
    mesh[:, 0, :] = pts
    marched = 0.0

    for j in range(n_layers - 1):
        p = mesh[:, j, :]

        # 1. Outward normals (clockwise ordering -> rotate tangent by +90 deg)
        prev, nxt = _seam_neighbors(p)
        t = nxt - prev
        n = _normalize(np.stack((-t[:, 1], t[:, 0]), axis=1))

        # 2. Symmetric 1-2-1 filter (smooths the fan at the TE corners), renormalised
        n_prev, n_next = _seam_neighbors(n)
        n = _normalize(0.25 * (n_prev + 2.0 * n + n_next))

        # 3. Wake-cut direction at the seam (both seam entries use the same neighbours,
        #    so n[0] is already the TE bisector)
        if te_dir is not None:
            n[0] = te_dir
        n[-1] = n[0]

        # 4. Blend towards the radial direction away from the wall
        if d_blend:
            beta = min(1.0, marched / d_blend)**2
            if beta > 0.0:
                n = _normalize((1.0 - beta) * n + beta * _normalize(p - centre))
                n[-1] = n[0]

        # 5. March
        step = initial_step * growth_factor**j
        new = p + step * n
        _close_seam(new)
        marched += step

        # 6. Ramped, step-adaptive Laplacian smoothing of the new layer
        if smoothing_ramp_layers > 0:
            eps = smoothing_factor * min(1.0, j / smoothing_ramp_layers)
        else:
            eps = smoothing_factor
        if eps > 0.0:
            ds = np.median(np.linalg.norm(np.diff(p, axis=0), axis=1))
            n_iter = int(np.clip(np.ceil(smoothing_iterations * step / ds),
                                 smoothing_iterations, max(smoothing_iterations, max_smoothing_iterations)))
            for _ in range(n_iter):
                q_prev, q_next = _seam_neighbors(new)
                new = new + eps * (q_prev - 2.0 * new + q_next)
                _close_seam(new)

        mesh[:, j + 1, :] = new

    return mesh


def elliptic_smoother(mesh: np.ndarray, iterations: int, omega: float = 1.0):
    """
    Laplacian smoothing of the interior grid points (weighted Jacobi).
    The wall (j = 0) and farfield (j = J_max-1) are held fixed.

    The relaxation weight is modulated by w_j = ((j-1)/(J_max-3))**2: zero at
    j = 1 (near-wall cells untouched) and full strength at the farfield.

    Notes:
        * Weighted Jacobi on the 5-point Laplacian is stable only for
          0 < omega <= 1. Over-relaxation (omega > 1) requires Gauss-Seidel/SOR.
        * Without source terms (P, Q), this tends to equalise the spacing and
          therefore removes part of the geometric stretching in j.

    Args:
        mesh (np.ndarray): Grid of shape (I_max, J_max, 2).
        iterations (int): Number of Jacobi iterations.
        omega (float): Relaxation factor, 0 < omega <= 1.

    Returns:
        np.ndarray: The smoothed grid (a new array).
    """
    if not 0.0 < omega <= 1.0:
        warnings.warn(f"omega = {omega} is unstable for weighted Jacobi; using omega = 1.0.")
        omega = 1.0

    m = np.array(mesh, dtype=float)
    i_max, j_max, _ = m.shape

    jj = np.arange(j_max, dtype=float)
    w = np.clip((jj - 1.0) / max(j_max - 3.0, 1.0), 0.0, 1.0)**2
    w[0] = 0.0
    w[-1] = 0.0
    w = (omega * w)[None, :, None]

    for _ in range(iterations):
        prev_i, next_i = _seam_neighbors(m)
        target = m.copy()
        target[:, 1:-1] = 0.25 * (prev_i[:, 1:-1] + next_i[:, 1:-1] + m[:, 2:] + m[:, :-2])
        m = m + w * (target - m)
        # Seam points use identical neighbours, but enforce exact coincidence
        avg = 0.5 * (m[0] + m[-1])
        m[0] = avg
        m[-1] = avg

    return m


# ----------------------------------------------------------------------------
# Quality check
# ----------------------------------------------------------------------------

def mesh_quality(mesh: np.ndarray, initial_step: float = None, verbose: bool = True) -> dict:
    """
    Basic quality metrics for an O-grid of shape (I_max, J_max, 2).

    * Corner Jacobians: for each cell, the cross product of the two edges at
      each of its four corners. All must be > 0 for a valid (convex, positively
      oriented) cell. The minimum is also reported normalised (= sin of the
      smallest corner angle).
    * Wall orthogonality: deviation from 90 deg between the wall tangent and the
      first j-edge, excluding the 3 points on each side of the TE seam.
    * First cell height, max j-stretching ratio, farfield radius.
    """
    p00 = mesh[:-1, :-1]
    p10 = mesh[1:, :-1]
    p11 = mesh[1:, 1:]
    p01 = mesh[:-1, 1:]

    def cross(a, b):
        return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]

    def ncross(a, b):
        return cross(a, b) / np.maximum(np.linalg.norm(a, axis=-1) * np.linalg.norm(b, axis=-1), 1e-300)

    corners = [(p10 - p00, p01 - p00), (p11 - p10, p00 - p10),
               (p01 - p11, p10 - p11), (p00 - p01, p11 - p01)]
    jac = np.min([cross(a, b) for a, b in corners], axis=0)
    jac_n = np.min([ncross(a, b) for a, b in corners], axis=0)
    n_invalid = int(np.sum(jac <= 0.0))

    wall = mesh[:, 0]
    prev, nxt = _seam_neighbors(wall)
    t = nxt - prev
    e = mesh[:, 1] - mesh[:, 0]
    cosang = np.abs(np.sum(t * e, axis=1)) / (np.linalg.norm(t, axis=1) * np.linalg.norm(e, axis=1))
    dev = np.degrees(np.arcsin(np.clip(cosang, 0.0, 1.0)))
    dev_wall = dev[3:-3].max()

    h1 = np.linalg.norm(e, axis=1)
    dj = np.linalg.norm(np.diff(mesh, axis=1), axis=2)
    stretch = (dj[:, 1:] / np.maximum(dj[:, :-1], 1e-300)).max()

    centre = 0.5 * (wall[:, 0].min() + wall[:, 0].max())
    r_far = np.hypot(mesh[:, -1, 0] - centre, mesh[:, -1, 1])

    q = {
        "n_cells": int(jac.size),
        "n_invalid": n_invalid,
        "min_sin_corner_angle": float(jac_n.min()),
        "max_wall_orthogonality_dev_deg": float(dev_wall),
        "first_cell_min": float(h1.min()),
        "first_cell_max": float(h1.max()),
        "max_j_stretching": float(stretch),
        "farfield_radius_min": float(r_far.min()),
        "farfield_radius_max": float(r_far.max()),
    }

    if verbose:
        print("Mesh quality:")
        print(f"  cells                         : {q['n_cells']}")
        print(f"  invalid cells (Jacobian <= 0) : {q['n_invalid']}")
        print(f"  min sin(corner angle)         : {q['min_sin_corner_angle']:.3f}")
        print(f"  max wall orthogonality dev.   : {q['max_wall_orthogonality_dev_deg']:.2f} deg (TE excluded)")
        target = f" (target {initial_step:.2e})" if initial_step is not None else ""
        print(f"  first cell height             : {q['first_cell_min']:.2e} .. {q['first_cell_max']:.2e}{target}")
        print(f"  max stretching ratio in j     : {q['max_j_stretching']:.3f}")
        print(f"  farfield radius               : {q['farfield_radius_min']:.1f} .. {q['farfield_radius_max']:.1f} chords")
        if n_invalid > 0:
            print("  WARNING: the mesh contains invalid cells.")

    return q


# ----------------------------------------------------------------------------
# Output
# ----------------------------------------------------------------------------

def write_plot3d(mesh: np.ndarray, filename: str = "grid.xyz"):
    """
    Writes the mesh as a 2D, single-block, ASCII Plot3D file:
        line 1 : number of blocks (1)
        line 2 : I_max J_max
        then all x (i fastest, one j-line per row), then all y.
    No z coordinate is written (2D Plot3D).
    """
    i_max, j_max, _ = mesh.shape

    print(f"Writing Plot3D file: {filename}")
    print(f"Grid dimensions (I, J): ({i_max}, {j_max})")

    try:
        with open(filename, "w") as f:
            f.write("1\n")
            f.write(f"{i_max} {j_max}\n")
            for c in range(2):
                for j in range(j_max):
                    f.write(" ".join(f"{v:.10e}" for v in mesh[:, j, c]))
                    f.write("\n")
        print(f"Successfully wrote {filename}")
    except IOError as e:
        print(f"Error: Could not write file {filename}: {e}")
        sys.exit(1)


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------

if __name__ == '__main__':
    # --- Geometry ---
    # GEOMETRY_SOURCE:
    # - a 4 or 5-digit string (e.g., '2412', '23012') for the NACA generators;
    # - a filename (e.g., 'sc20712.dat') to read a Selig or Lednicer file.
    GEOMETRY_SOURCE = 'sc20712.dat'  # <-- CHANGE THIS
    OUTPUT_FILENAME = "sc20712.x"

    NUM_POINTS_ON_AIRFOIL = 201  # Points along the airfoil surface (I-direction)
    NUM_LAYERS = 129             # Grid lines marching away from the wall (J-direction)
    NACA_CLOSED_TE = True        # NACA only: False = original definition with a blunt TE
    N_TE_CELLS = 4               # Cells across a blunt TE base (even)

    # --- Surface distribution ---
    # LE_SPACING = None -> cosine spacing (old behaviour).
    LE_SPACING = 0.001           # Surface spacing at the LE (chords); 0.0005 = finer LE, coarser mid-chord
    TE_SPACING = None            # Surface spacing at the TE (None: blunt-TE base cell, or LE_SPACING)
    MAX_SURFACE_RATIO = 1.1      # Max ratio between adjacent surface intervals

    # --- Input geometry smoothing (files only) ---
    SMOOTH_GEOMETRY = True       # Smoothing spline within the precision of the data
    GEOMETRY_SMOOTHING = 0.5     # Relative smoothing level (1.0 = statistically expected residual)

    # --- Marching parameters ---
    INITIAL_STEP_SIZE = 0.002    # First cell height
    GROWTH_RATE = 1.06           # Geometric growth of the marching step

    # --- Layer smoothing ---
    SMOOTHING_FACTOR = 0.3       # Laplacian smoothing coefficient (0 to 0.5)
    SMOOTHING_ITERATIONS = 2     # Minimum passes per layer (increased automatically far out)
    SMOOTHING_RAMP_LAYERS = 10   # Smoothing ramps from 0 at the wall to full at this layer
    BLEND_DISTANCE = 1.0         # Chords after which the marching direction is purely radial
    TE_DIRECTION = None          # None = TE bisector; (1.0, 0.0) = wake cut along x

    # --- Elliptic smoothing (optional) ---
    DO_ELLIPTIC_SMOOTHING = False
    ELLIPTIC_ITERATIONS = 50
    ELLIPTIC_OMEGA = 1.0         # Weighted Jacobi: 0 < omega <= 1

    # Geometry
    try:
        if GEOMETRY_SOURCE.endswith('.dat') or GEOMETRY_SOURCE.endswith('.txt'):
            print(f"Reading geometry from file: {GEOMETRY_SOURCE}...")
            airfoil_wall = read_airfoil_file(GEOMETRY_SOURCE, NUM_POINTS_ON_AIRFOIL,
                                             le_spacing=LE_SPACING, te_spacing=TE_SPACING,
                                             max_ratio=MAX_SURFACE_RATIO, n_te_cells=N_TE_CELLS,
                                             smooth=SMOOTH_GEOMETRY, smoothing_factor=GEOMETRY_SMOOTHING)
        else:
            # Dense analytic geometry, then the same re-panelling as for files
            # (cosine spacing if LE_SPACING is None; base cells for a blunt TE)
            dense = generate_airfoil(GEOMETRY_SOURCE, 2001, closed_te=NACA_CLOSED_TE)
            airfoil_wall = repanel_airfoil(dense, NUM_POINTS_ON_AIRFOIL, le_spacing=LE_SPACING,
                                           te_spacing=TE_SPACING, max_ratio=MAX_SURFACE_RATIO,
                                           n_te_cells=N_TE_CELLS)
    except (ValueError, NotImplementedError, FileNotFoundError) as e:
        print(f"Error generating airfoil: {e}")
        sys.exit(1)
    print(f"Wall points: {airfoil_wall.shape[0]}")

    # Grid
    print("Generating hyperbolic mesh...")
    grid = hyperbolic_mesher(
        wall_points=airfoil_wall,
        n_layers=NUM_LAYERS,
        initial_step=INITIAL_STEP_SIZE,
        growth_factor=GROWTH_RATE,
        smoothing_factor=SMOOTHING_FACTOR,
        smoothing_iterations=SMOOTHING_ITERATIONS,
        smoothing_ramp_layers=SMOOTHING_RAMP_LAYERS,
        blend_distance=BLEND_DISTANCE,
        te_direction=TE_DIRECTION,
    )
    print(f"Mesh dimensions (I x J x XY): {grid.shape}")

    if DO_ELLIPTIC_SMOOTHING:
        print(f"Applying elliptic smoothing ({ELLIPTIC_ITERATIONS} iterations, omega = {ELLIPTIC_OMEGA})...")
        grid = elliptic_smoother(grid, ELLIPTIC_ITERATIONS, ELLIPTIC_OMEGA)

    quality = mesh_quality(grid, INITIAL_STEP_SIZE)
    if quality["n_invalid"] > 0:
        print("Mesh NOT written: fix the parameters (smoothing, growth, number of points).")
        sys.exit(1)

    write_plot3d(grid, OUTPUT_FILENAME)
