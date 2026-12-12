"""WP2: analysis fields. Run: micromamba run -n topology-research pytest tools/research/tests"""
import json
import pathlib
import sys

import nibabel as nib
import numpy as np
import pytest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]))
import denoise  # noqa: E402


def write_ct(path, data, spacing=(1.0, 1.0, 2.0), dtype=np.int16):
    affine = np.diag([*spacing, 1.0])
    affine[:3, 3] = (-12.5, 30.25, 7.0)
    image = nib.Nifti1Image(data.astype(dtype), affine)
    image.header.set_xyzt_units(0)  # TotalSegmentator v2 leaves units unset.
    image.header.set_sform(affine, code=2)
    nib.save(image, path)
    return path


def test_gaussian_has_the_physical_width_on_anisotropic_grids(tmp_path):
    impulse = np.zeros((41, 41, 21), np.float32)
    impulse[20, 20, 10] = 1000
    field = denoise.gaussian(impulse, sigma_mm=2.0, spacing=np.array([1.0, 1.0, 2.0]))
    for axis, step in enumerate((1.0, 1.0, 2.0)):
        profile = field.sum(axis=tuple(a for a in range(3) if a != axis))
        x = (np.arange(profile.size) - profile.size // 2) * step
        variance = (profile * x**2).sum() / profile.sum()
        assert abs(np.sqrt(variance) - 2.0) < 0.1, (axis, np.sqrt(variance))


def test_constant_volume_stays_constant():
    constant = np.full((9, 8, 7), 37.0, np.float32)
    assert np.all(denoise.gaussian(constant, 1.5, np.array([0.7, 0.7, 3.0])) == pytest.approx(37.0, abs=1e-4))


def test_noise_estimate_recovers_white_noise():
    random = np.random.default_rng(3)
    volume = 40 + random.normal(0, 12, (60, 60, 40)).astype(np.float32)
    volume[:, :, :5] = -1000  # Air must not enter the estimate.
    estimate = denoise.estimate_noise(volume)
    assert abs(estimate["sigma_hat"] - 12) < 0.6
    assert set(estimate["per_axis"]) == {"x", "y", "z"}


def test_shear_is_rejected():
    affine = np.diag([1.0, 1.0, 1.0, 1.0])
    affine[0, 1] = 0.3
    with pytest.raises(ValueError, match="shear"):
        denoise.spacing_from_affine(affine)


@pytest.mark.parametrize("method,extra", [("raw", []), ("gauss", ["--sigma-mm", "1.0"]),
                                          ("median", ["--median-size", "3"])])
def test_cli_keeps_the_affine_and_writes_a_manifest(tmp_path, method, extra):
    random = np.random.default_rng(5)
    data = (30 + random.normal(0, 10, (16, 15, 9))).round()
    ct = write_ct(tmp_path / "ct.nii.gz", data)
    out = tmp_path / f"field-{method}.nii.gz"
    denoise.main(["--ct", str(ct), "--method", method, *extra, "--out", str(out)])
    source, field = nib.load(ct), nib.load(out)
    assert field.get_data_dtype() == np.float32
    assert field.header["srow_x"].tobytes() == source.header["srow_x"].tobytes()
    assert field.header["srow_y"].tobytes() == source.header["srow_y"].tobytes()
    assert field.header["srow_z"].tobytes() == source.header["srow_z"].tobytes()
    assert field.header["sform_code"] == source.header["sform_code"]
    values = np.asarray(field.dataobj)
    if method == "raw":
        assert np.array_equal(values, data.astype(np.float32)), "raw is a bit-for-bit copy of the HU values"
    else:
        assert values.std() < data.std()
    manifest = json.loads(out.with_name(out.name.replace(".nii.gz", ".json")).read_text())
    for key in ("method", "parameters", "noise_input", "noise_output", "sha256_input", "sha256_output",
                "seconds", "peak_rss_mb", "versions"):
        assert key in manifest, key
    assert manifest["method"] == method
    assert manifest["noise_input"]["sigma_hat"] > 0


def test_quantize_rounds_to_dyadic_steps():
    values = np.array([0.1, 0.13, -0.38, 7.874], np.float32)
    assert np.array_equal(denoise.quantize(values, 0.25), np.array([0.0, 0.25, -0.5, 7.75], np.float32))
    assert np.array_equal(denoise.quantize(values, 0), values)


def test_slab_tiling_reproduces_a_local_filter():
    random = np.random.default_rng(9)
    volume = random.normal(0, 10, (20, 18, 50)).astype(np.float32)
    local = lambda block: denoise.gaussian(block, 1.0, np.array([1.0, 1.0, 1.0]))  # noqa: E731
    tiled = denoise.by_slabs(volume, local, slab=12, overlap=6)
    assert np.allclose(tiled, local(volume), atol=1e-4), "slab margins must hide the seams of a local filter"
    assert denoise.by_slabs(volume, local, slab=100, overlap=6).shape == volume.shape


def test_median_removes_a_spike_and_keeps_a_step_edge():
    volume = np.zeros((15, 15, 15), np.float32)
    volume[:, :, 8:] = 100.0
    volume[7, 7, 3] = 900.0  # isolated spike in the flat low side
    field = denoise.median(volume, 3)
    assert field[7, 7, 3] == 0.0, "a single outlier is not part of the median of its neighbourhood"
    assert np.array_equal(field[:, :, :8], np.zeros((15, 15, 8))), "the low side is flat again"
    assert np.array_equal(field[:, :, 8:], np.full((15, 15, 7), 100.0)), "a straight step is not blurred"


def test_median_constant_and_values_come_from_the_input():
    random = np.random.default_rng(4)
    volume = random.integers(-50, 50, (9, 8, 7)).astype(np.float32)
    field = denoise.median(volume, 3)
    assert set(np.unique(field)) <= set(np.unique(volume)), "the median never creates a new HU value"
    assert np.all(denoise.median(np.full((5, 5, 5), 37.0, np.float32), 3) == 37.0)


@pytest.mark.parametrize("size", [0, 2, 4, -3])
def test_median_needs_an_odd_positive_window(size):
    with pytest.raises(ValueError):
        denoise.median(np.zeros((5, 5, 5), np.float32), size)


def test_median_by_slabs_equals_the_whole_volume():
    random = np.random.default_rng(10)
    volume = random.normal(0, 10, (14, 13, 40)).astype(np.float32)
    tiled = denoise.by_slabs(volume, lambda block: denoise.median(block, 3), slab=9, overlap=2)
    assert np.array_equal(tiled, denoise.median(volume, 3))
