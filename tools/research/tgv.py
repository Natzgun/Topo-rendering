"""Second-order Total Generalized Variation denoising on the GPU (PyTorch).

    min_{u, w}  1/2 ||u - f||^2 + alpha1 ||grad u - w||_1 + alpha0 ||E(w)||_1

(Bredies, Kunisch and Pock 2010), solved with the primal-dual algorithm of Chambolle and
Pock (2011). Unlike TV it favours piecewise-affine fields, so slow enhancement ramps inside
tissue stay ramps (no staircasing) while sharp jumps between structures are preserved.

Discretization: forward differences in millimetres with Neumann boundaries; E(w) is the
symmetrized gradient of w with the same operator. Arrays are (x, y, z) as nibabel returns them.
"""
import numpy as np
import torch

SYMMETRIC = ((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))  # xx, yy, zz, xy, xz, yz


def _forward(u, axis, h):
    out = torch.zeros_like(u)
    n = u.shape[axis]
    if n > 1:
        out.narrow(axis, 0, n - 1).copy_((u.narrow(axis, 1, n - 1) - u.narrow(axis, 0, n - 1)) / h)
    return out


def _forward_adjoint(p, axis, h):
    """Adjoint of _forward: <D u, p> = <u, D^T p>."""
    out = torch.zeros_like(p)
    n = p.shape[axis]
    if n > 1:
        valid = p.narrow(axis, 0, n - 1)
        out.narrow(axis, 0, n - 1).sub_(valid)
        out.narrow(axis, 1, n - 1).add_(valid)
    return out / h


def gradient(u, spacing):
    return torch.stack([_forward(u, a, spacing[a]) for a in range(3)])


def divergence(p, spacing):
    """-grad^T, so <grad u, p> = -<u, div p>."""
    return -sum(_forward_adjoint(p[a], a, spacing[a]) for a in range(3))


def symmetric_gradient(w, spacing):
    out = []
    for i, j in SYMMETRIC:
        if i == j:
            out.append(_forward(w[i], i, spacing[i]))
        else:
            out.append(0.5 * (_forward(w[i], j, spacing[j]) + _forward(w[j], i, spacing[i])))
    return torch.stack(out)


def symmetric_inner(a, b):
    """Frobenius inner product of symmetric 3x3 fields stored as 6 components."""
    return (a[:3] * b[:3]).sum() + 2 * (a[3:] * b[3:]).sum()


def symmetric_adjoint(q, spacing):
    """E^T q with respect to symmetric_inner."""
    out = torch.zeros((3, *q.shape[1:]), dtype=q.dtype, device=q.device)
    for k, (i, j) in enumerate(SYMMETRIC):
        if i == j:
            out[i] += _forward_adjoint(q[k], i, spacing[i])
        else:
            out[i] += _forward_adjoint(q[k], j, spacing[j])
            out[j] += _forward_adjoint(q[k], i, spacing[i])
    return out


def device():
    return torch.device("cuda" if torch.cuda.is_available() else "cpu")


@torch.no_grad()
def tgv_denoise(field, alpha1, spacing, iterations=500, alpha0=None, target=None):
    """TGV^2 denoising of a 3D array; returns float32 numpy. alpha0 defaults to 2 * alpha1."""
    alpha0 = 2.0 * alpha1 if alpha0 is None else alpha0
    target = target or device()
    spacing = [float(h) for h in spacing]
    f = torch.as_tensor(np.ascontiguousarray(field, dtype=np.float32), device=target)
    u, u_bar = f.clone(), f.clone()
    w = torch.zeros((3, *f.shape), dtype=f.dtype, device=target)
    w_bar = torch.zeros_like(w)
    p = torch.zeros_like(w)
    q = torch.zeros((6, *f.shape), dtype=f.dtype, device=target)
    # ||K||^2 <= max(2 ||grad||^2, 2 + ||E||^2) with ||grad||^2, ||E||^2 <= 4 sum 1/h^2.
    s = sum(1.0 / h**2 for h in spacing)
    step = 0.99 / np.sqrt(max(8.0 * s, 2.0 + 4.0 * s))
    for _ in range(iterations):
        p.add_(step * (gradient(u_bar, spacing) - w_bar))
        p.div_(torch.clamp(torch.sqrt((p * p).sum(0)) / alpha1, min=1.0))
        q.add_(step * symmetric_gradient(w_bar, spacing))
        norm = torch.sqrt((q[:3] * q[:3]).sum(0) + 2 * (q[3:] * q[3:]).sum(0))
        q.div_(torch.clamp(norm / alpha0, min=1.0))
        u_old = u
        u = (u + step * divergence(p, spacing) + step * f) / (1.0 + step)
        w_old = w
        w = w + step * (p - symmetric_adjoint(q, spacing))
        u_bar = 2 * u - u_old
        w_bar = 2 * w - w_old
    return u.float().cpu().numpy()


def tgv_denoise_slabs(field, alpha1, spacing, iterations=500, slab=128, overlap=16, alpha0=None):
    """TGV on fixed z slabs with overlap: bounded GPU memory, deterministic result.

    Each slab is solved with `overlap` context slices on both sides and only its core
    is kept. A whole 41 M-voxel CT needs more than 8 GB; a 128-slice slab of a
    311x311 grid needs about 2 GB.
    """
    field = np.asarray(field, np.float32)
    out = np.empty_like(field)
    depth = field.shape[2]
    for start in range(0, depth, slab):
        end = min(start + slab, depth)
        low, high = max(0, start - overlap), min(depth, end + overlap)
        block = tgv_denoise(field[:, :, low:high], alpha1, spacing, iterations, alpha0)
        out[:, :, start:end] = block[:, :, start - low:end - low]
        if torch.cuda.is_available():
            torch.cuda.empty_cache()
    return out
