"""n > 0 harmonics of a 3D JOREK model-711 restart on the GORILLA vertex mesh.

JOREK's non-axisymmetric vector potential is dominated by gauge parts that grow
during the run (up to ~10^4 times larger than needed for B_n).  Interpolated
linearly on triangles, their curl does not cancel and swamps B_n.  Only B_n is
therefore taken from JOREK, and a new potential is computed on the mesh: the
nodal values of the piecewise-linear A_n that minimise

    sum_triangles R area |curl_h A_n - B_n|^2  +  eps^2 sum_vertices R area |A_n|^2 ,

with curl_h the exact curl of the piecewise-linear poloidal dependence (toroidal
dependence exp(i n phi), taken at the triangle centroid) and B_n evaluated with
the JOREK finite elements at the centroids.  The weak second term fixes the gauge.

All fields are returned in GORILLA's right-handed (R, phi, Z):
f(phi) = sum_n [ f_cos(n) cos(n phi) + f_sin(n) sin(n phi) ].
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

FIELDS = ("A3/psi", "AR", "AZ", "BR", "BZ", "B_phi")


def single_mode_bases(n_tor: int, n_period: int, pair: int, toroidal_basis):
    """JOREK Fourier bases containing only mode pair ``pair`` at n phi = 0 and pi/2."""
    n = pair * n_period
    selected = slice(2 * pair - 1, 2 * pair + 1)
    bases = []
    for phi in (0.0, 0.5 * np.pi / n):
        value, derivative = toroidal_basis(n_tor, n_period, phi)
        only = (np.zeros(n_tor), np.zeros(n_tor))
        only[0][selected] = value[selected]
        only[1][selected] = derivative[selected]
        bases.append(only)
    return bases


def mode_fields(reader, restart, pair: int, s, t):
    """Complex amplitudes c of one mode, field = Re(c exp(i n phi_JOREK)), shape (element, point)."""
    parts = []
    basis = reader.basis_functions(restart["order"], s, t)
    for fourier_basis in single_mode_bases(restart["n_tor"], restart["n_period"], pair, reader.toroidal_basis):
        geometry = reader.calculate_geometry(restart, basis, fourier_basis)
        parts.append(reader.calculate_fields(restart, basis, fourier_basis, geometry, include_equilibrium=False))
    shape = geometry["R"].shape
    return {name: (parts[0][name] - 1j * parts[1][name]).reshape(shape) for name in FIELDS}


def local_triangles(n_div: int) -> np.ndarray:
    """Sample indices of the sub-triangles of one element, in the order of build_triangles."""
    n_side = n_div + 1
    i, j = np.meshgrid(np.arange(n_div), np.arange(n_div), indexing="ij")
    p00 = (i * n_side + j).ravel()
    p10, p01, p11 = p00 + n_side, p00 + 1, p00 + n_side + 1
    return np.concatenate((np.column_stack((p00, p10, p11)), np.column_stack((p00, p11, p01))))


class PotentialSolver:
    """Least-squares vector potential of one toroidal mode (JOREK left-handed phi, SI units)."""

    def __init__(self, R, Z, triangles):
        self.n_vertices, self.n_triangles = len(R), len(triangles)
        r, z = R[triangles], Z[triangles]
        det = (r[:, 1] - r[:, 0]) * (z[:, 2] - z[:, 0]) - (r[:, 2] - r[:, 0]) * (z[:, 1] - z[:, 0])
        d_R = np.column_stack((z[:, 1] - z[:, 2], z[:, 2] - z[:, 0], z[:, 0] - z[:, 1])) / det[:, None]
        d_Z = np.column_stack((r[:, 2] - r[:, 1], r[:, 0] - r[:, 2], r[:, 1] - r[:, 0])) / det[:, None]
        row = np.repeat(np.arange(self.n_triangles), 3)

        def matrix(coefficients):
            return sp.csr_matrix((coefficients.ravel(), (row, triangles.ravel())),
                                 (self.n_triangles, self.n_vertices))

        self.R_centroid = r.mean(axis=1)
        inverse_R = sp.diags(1.0 / self.R_centroid)
        self.d_R, self.d_Z = matrix(d_R), matrix(d_Z)
        self.d_R_over_R, self.d_Z_over_R = inverse_R @ self.d_R, inverse_R @ self.d_Z
        self.mean_over_R = inverse_R @ matrix(np.full((self.n_triangles, 3), 1.0 / 3.0))
        self.volume = 0.5 * np.abs(det) * self.R_centroid
        self.R0 = float(np.average(self.R_centroid, weights=self.volume))
        self.vertex_volume = np.bincount(triangles.ravel(), weights=np.repeat(self.volume, 3) / 3.0,
                                         minlength=self.n_vertices)

    def solve(self, n: int, B_R, B_Z, B_phi, eps: float):
        """Return nodal (A_R, A_Z, A_3) and the curl residuals at the centroids."""
        # B_R = (d_Z A3 - i n A_Z)/R, B_Z = (i n A_R - d_R A3)/R, B_phi = d_R A_Z - d_Z A_R.
        # With A_R = P/i, A_Z = Q/i, A3 = R0 a the system for (P, Q, a) is real.
        system = sp.bmat([
            [None, -n * self.mean_over_R, self.R0 * self.d_Z_over_R],
            [n * self.mean_over_R, None, -self.R0 * self.d_R_over_R],
            [-self.d_Z, self.d_R, None],
        ]).tocsr()
        target = np.concatenate((B_R, B_Z, 1j * B_phi))
        weight = sp.diags(np.tile(self.volume, 3))
        normal = (system.T @ weight @ system + eps**2 * sp.diags(np.tile(self.vertex_volume, 3))).tocsc()
        factor = splu(normal, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                      options={"SymmetricMode": True})
        rhs = system.T @ (weight @ target)
        solution = factor.solve(rhs.real) + 1j * factor.solve(rhs.imag)
        residual = (system @ solution - target).reshape(3, -1)
        P, Q, a = solution.reshape(3, -1)
        return (P / 1j, Q / 1j, self.R0 * a), residual

    def rms(self, values, mask=slice(None)):
        return np.sqrt(np.sum(np.abs(values[mask]) ** 2 * self.volume[mask]) / np.sum(self.volume[mask]))


def toroidal_harmonics(reader, restart, n_div, n_max, eps, sample_grid, vertex_of_sample, R, Z,
                       axis_offset, psin_vertex):
    """Harmonics of A and B at the vertices in right-handed (R, phi, Z), SI units.

    Returns (mode numbers, {name: (cos, sin)}) with arrays (mode, vertex); B components are physical.
    """
    n_pairs = min((restart["n_tor"] - 1) // 2, n_max // restart["n_period"])
    s, t = sample_grid
    n_elements = restart["vertex"].shape[1]
    local = local_triangles(n_div)
    samples = local[None] + (np.arange(n_elements) * len(s))[:, None, None]
    triangles = vertex_of_sample[samples]
    valid = ((triangles[..., 0] != triangles[..., 1]) & (triangles[..., 1] != triangles[..., 2])
             & (triangles[..., 0] != triangles[..., 2]))
    solver = PotentialSolver(R, Z, triangles[valid])
    s_centroid, t_centroid = s[local].mean(axis=1), t[local].mean(axis=1)
    s_vertex = np.clip(s, axis_offset, 1.0)          # the Jacobian is singular on the collapsed axis side
    counts = np.bincount(vertex_of_sample, minlength=len(R))
    psin_triangle = psin_vertex[triangles[valid]].mean(axis=1)

    names = ("A_R", "A_phi", "A_Z", "B_R", "B_phi", "B_Z")
    cosine = {name: np.empty((n_pairs, len(R))) for name in names}
    sine = {name: np.empty((n_pairs, len(R))) for name in names}
    modes = []
    print("n > 0 harmonics: rms |B_n| and rms curl error of the least-squares A_n [T], psi_N bands "
          "0-0.1, 0.1-0.4, 0.4-0.8")
    for pair in range(1, n_pairs + 1):
        n = pair * restart["n_period"]
        modes.append(n)
        centroid = mode_fields(reader, restart, pair, s_centroid, t_centroid)
        target = [centroid[name][valid] for name in ("BR", "BZ", "B_phi")]
        (A_R, A_Z, A_3), residual = solver.solve(n, *target, eps)

        at_vertices = mode_fields(reader, restart, pair, s_vertex, t)

        def nodal(name):
            flat = at_vertices[name].ravel()
            return (np.bincount(vertex_of_sample, weights=flat.real, minlength=len(R))
                    + 1j * np.bincount(vertex_of_sample, weights=flat.imag, minlength=len(R))) / counts

        # right-handed phi = -phi_JOREK: Re(c exp(-i n phi)) = Re(c) cos(n phi) + Im(c) sin(n phi)
        amplitudes = {"A_R": A_R, "A_Z": A_Z, "A_phi": -A_3,
                      "B_R": nodal("BR"), "B_Z": nodal("BZ"), "B_phi": -nodal("B_phi")}
        for name, c in amplitudes.items():
            cosine[name][pair - 1], sine[name][pair - 1] = c.real, c.imag
        for label, reference, error in zip(("B_R", "B_Z", "B_phi"), target, residual):
            bands = [(psin_triangle >= lo) & (psin_triangle < hi) for lo, hi in ((0, 0.1), (0.1, 0.4), (0.4, 0.8))]
            print(f"  n={n} {label:5s} |B_n| " + " ".join(f"{solver.rms(reference, m):.2e}" for m in bands)
                  + "   error " + " ".join(f"{solver.rms(error, m):.2e}" for m in bands))
        print(f"  n={n} max |A_n| {max(abs(A_R).max(), abs(A_Z).max()):.2e} T m (JOREK "
              f"{max(abs(at_vertices['AR']).max(), abs(at_vertices['AZ']).max()):.2e})")
    return np.array(modes, dtype=np.int32), {name: (cosine[name], sine[name]) for name in names}
