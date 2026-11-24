"""Second-order TGV denoising (the analysis field that replaces BM4D)."""
import json
import pathlib
import sys

import numpy as np
import pytest

torch = pytest.importorskip("torch")
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import denoise  # noqa: E402
import tgv  # noqa: E402

SPACING = (1.0, 1.5, 2.0)  # Anisotropic on purpose.


def random_tensor(*shape, seed=0):
    return torch.from_numpy(np.random.default_rng(seed).normal(size=shape)).double()


def test_gradient_and_divergence_are_adjoint():
    u, p = random_tensor(7, 6, 5), random_tensor(3, 7, 6, 5, seed=1)
    lhs = (tgv.gradient(u, SPACING) * p).sum()
    rhs = -(u * tgv.divergence(p, SPACING)).sum()
    assert float(lhs) == pytest.approx(float(rhs), rel=1e-10)


def test_symmetric_gradient_is_adjoint_in_the_symmetric_inner_product():
    w, q = random_tensor(3, 7, 6, 5, seed=2), random_tensor(6, 7, 6, 5, seed=3)
    lhs = tgv.symmetric_inner(tgv.symmetric_gradient(w, SPACING), q)
    rhs = (w * tgv.symmetric_adjoint(q, SPACING)).sum()
    assert float(lhs) == pytest.approx(float(rhs), rel=1e-10)


def ramp(shape=(40, 12, 10), slope=3.0):
    return np.broadcast_to(slope * np.arange(shape[0], dtype=np.float32)[:, None, None], shape).copy()


def test_constant_volume_stays_constant():
    out = tgv.tgv_denoise(np.full((10, 9, 8), 42.0, np.float32), alpha1=10, spacing=(1, 1, 1), iterations=50)
    assert np.allclose(out, 42.0, atol=1e-3)


def test_clean_linear_ramp_is_preserved_where_tv_would_flatten_it():
    # Calibrated so that plain TV (w frozen at 0) deviates by ~18 HU with ~40 % flat steps.
    clean = ramp()
    out = tgv.tgv_denoise(clean, alpha1=200, spacing=(1, 1, 1), iterations=1500)
    interior = (slice(5, -5), slice(None), slice(None))
    assert np.abs(out - clean)[interior].max() < 3.0
    assert np.mean(np.abs(np.diff(out, axis=0))[interior] < 0.3) < 0.02, "no terraces"


def test_noisy_ramp_has_no_terraces():
    # Calibrated so that plain TV shows ~12 % flat steps and RMSE ~1.9 on the same input.
    clean = ramp(slope=3.0)
    noisy = clean + np.random.default_rng(4).normal(0, 6, clean.shape).astype(np.float32)
    out = tgv.tgv_denoise(noisy, alpha1=50, spacing=(1, 1, 1), iterations=1500)
    interior = (slice(3, -3), slice(2, -2), slice(2, -2))
    slope = np.diff(out, axis=0)[interior]
    assert np.mean(np.abs(slope) < 0.6) < 0.02, "a staircase would show many flat steps (slope ~ 0)"
    assert np.sqrt(np.mean((out - clean)[interior] ** 2)) < 1.0


def test_noisy_step_keeps_its_edge_and_loses_noise():
    clean = np.zeros((40, 14, 12), np.float32)
    clean[20:] = 100
    noisy = clean + np.random.default_rng(5).normal(0, 10, clean.shape).astype(np.float32)
    out = tgv.tgv_denoise(noisy, alpha1=20, spacing=(1, 1, 1), iterations=600)
    assert out[24:36].mean() - out[4:16].mean() > 85, "the barrier height survives"
    assert out[4:16].std() < 10 / 3, "noise in flat tissue drops at least threefold"


def test_deterministic():
    noisy = (ramp() + np.random.default_rng(6).normal(0, 5, (40, 12, 10))).astype(np.float32)
    a = tgv.tgv_denoise(noisy, alpha1=8, spacing=(1, 1, 1), iterations=30)
    b = tgv.tgv_denoise(noisy, alpha1=8, spacing=(1, 1, 1), iterations=30)
    assert np.array_equal(a, b)


def test_cli_records_the_tgv_parameters(tmp_path):
    import nibabel as nib

    data = (30 + np.random.default_rng(7).normal(0, 10, (16, 15, 9))).round().astype(np.int16)
    image = nib.Nifti1Image(data, np.diag([1.5, 1.5, 1.5, 1.0]))
    nib.save(image, tmp_path / "ct.nii.gz")
    out = tmp_path / "field-tgv1.nii.gz"
    denoise.main(["--ct", str(tmp_path / "ct.nii.gz"), "--method", "tgv", "--tgv-weight", "1",
                  "--iterations", "40", "--out", str(out)])
    manifest = json.loads((tmp_path / "field-tgv1.json").read_text())
    parameters = manifest["parameters"]
    assert manifest["method"] == "tgv" and parameters["iterations"] == 40
    assert parameters["alpha1"] == pytest.approx(manifest["noise_input"]["sigma_hat"])
    assert parameters["alpha0"] == pytest.approx(2 * parameters["alpha1"])
    assert parameters["device"] in ("cuda", "cpu")
    assert np.asarray(nib.load(out).dataobj).std() < data.std()


def test_slabs_match_the_whole_volume():
    # Fixed-size z slabs bound GPU memory (a 41 M-voxel CT ran out of 8 GB); with
    # enough overlap TGV is local enough that the seams vanish.
    random = np.random.default_rng(8)
    clean = np.zeros((24, 20, 60), np.float32)
    clean[:, :, 30:] = 80
    clean += np.linspace(0, 40, 24, dtype=np.float32)[:, None, None]
    noisy = clean + random.normal(0, 8, clean.shape).astype(np.float32)
    whole = tgv.tgv_denoise(noisy, alpha1=8, spacing=(1, 1, 1), iterations=300)
    tiled = tgv.tgv_denoise_slabs(noisy, alpha1=8, spacing=(1, 1, 1), iterations=300, slab=20, overlap=10)
    assert np.abs(tiled - whole).max() < 0.5
    assert np.abs(tiled - whole).mean() < 0.05


def test_slab_size_depends_only_on_the_grid():
    # About 2.5 GB of GPU state: a 311x311 TotalSegmentator plane fits 128 slices,
    # a 512x512 CT-ORG plane fewer; never below the overlap needed for clean seams.
    assert denoise.tgv_slab_slices((311, 311, 431)) == 128
    small = denoise.tgv_slab_slices((512, 512, 541))
    assert 32 <= small < 128
    assert denoise.tgv_slab_slices((4096, 4096, 10)) == 32
