import os
import numpy as np

from astropy.io import fits
from astropy import units as u
import velocity_tools.vgrad
import pytest

my_distance = 10.0 * u.pc
v0 = 8.5 * u.km / u.s
g0 = 2.0 * u.km / u.s / u.deg
gx = -g0
gy = g0


@pytest.fixture
def velocity_file(tmp_path) -> list:
    """
    make gradient and then
    """
    half_size = 20
    n_pix = 2 * half_size + 1

    x_t = -1 * np.arange(n_pix) * u.arcsec
    y_t = np.arange(n_pix) * (u.arcsec)
    xv, yv = np.meshgrid(x_t, y_t, indexing="xy")
    ev0 = 0.1 * u.km / u.s
    v_t = (xv * gx + yv * gy).to(u.km / u.s) + v0  # km/s
    ev_t = np.empty(v_t.shape) * u.km / u.s
    ev_t[:] = ev0  # km/s
    # Create temporary FITS files for testing
    filenames = []
    pix_size = 1 * u.arcsec.to(u.deg)

    hdu = fits.PrimaryHDU(v_t.value)
    hdu.header["CTYPE1"] = "RA---TAN"
    hdu.header["CTYPE2"] = "DEC--TAN"
    hdu.header["CUNIT1"] = "deg"
    hdu.header["CUNIT2"] = "deg"
    hdu.header["CRPIX1"] = half_size
    hdu.header["CRPIX2"] = half_size
    # somewhere in Perseus
    hdu.header["CRVAL1"] = (15 * 3.5, "deg")
    hdu.header["CRVAL2"] = (31 + 1.0 / 3.0, "deg")
    hdu.header["CDELT1"] = (-1 * pix_size, "deg")
    hdu.header["CDELT2"] = (pix_size, "deg")
    hdu.header["BUNIT"] = ("km / s", "Vlsr")
    # like a single dish
    hdu.header["BMAJ"] = 2 * hdu.header["CDELT2"]
    hdu.header["BMIN"] = hdu.header["BMAJ"]
    hdu.header["BPA"] = 45.0
    filename = tmp_path / "test_vc.fits"
    hdu.writeto(filename)
    filenames.append(str(filename))

    filename = tmp_path / "test_evc.fits"
    # data2 = data * 0.0 + 0.01
    hdu2 = fits.PrimaryHDU(ev_t.value, header=hdu.header)
    hdu2.writeto(filename)
    filenames.append(str(filename))

    return filenames


def test_vfit(velocity_file) -> None:

    vc, hd = fits.getdata(velocity_file[0], header=True)
    evc = fits.getdata(velocity_file[1], header=False)
    x_t = np.arange(hd["NAXIS1"]) * hd["CDELT1"] * (u.deg)
    y_t = np.arange(hd["NAXIS2"]) * hd["CDELT2"] * (u.deg)
    xv, yv = np.meshgrid(x_t, y_t, indexing="xy")
    result_all = velocity_tools.vgrad.vfit(
        xv, yv, vc * u.km / u.s, evc * u.km / u.s, distance=my_distance
    )
    conv_grad = (1 * u.pc.to(u.au) / 10.0 * u.arcsec).to(u.deg) / u.pc
    input_grad = conv_grad * np.sqrt(gx**2 + gy**2)
    input_PA = np.rad2deg(np.arctan2(gx.value, gy.value))

    assert pytest.approx(result_all["grad"]) == input_grad.value
    assert pytest.approx(result_all["posang"]) == input_PA
    assert pytest.approx(result_all["vc"], abs=0.05) == v0.value


def test_vfit_local(velocity_file) -> None:

    vc, hd = fits.getdata(velocity_file[0], header=True)
    evc = fits.getdata(velocity_file[1], header=False)
    x_t = np.arange(hd["NAXIS1"]) * hd["CDELT1"] * (u.deg)
    y_t = np.arange(hd["NAXIS2"]) * hd["CDELT2"] * (u.deg)
    xv, yv = np.meshgrid(x_t, y_t, indexing="xy")
    result_all = velocity_tools.vgrad.vfit_local(
        xv, yv, vc * u.km / u.s, evc * u.km / u.s, distance=my_distance, nmin=5
    )
    conv_grad = (1 * u.pc.to(u.au) / 10.0 * u.arcsec).to(u.deg) / u.pc
    input_grad = conv_grad * np.sqrt(gx**2 + gy**2)
    input_PA = np.rad2deg(np.arctan2(gx.value, gy.value))

    assert pytest.approx(result_all["grad"]) == input_grad.value
    assert pytest.approx(result_all["posang"]) == input_PA
    assert pytest.approx(result_all["vc"], abs=0.05) == v0.value


def test_vfit_image(velocity_file) -> None:
    result_all = velocity_tools.vgrad.vfit_image(
        velocity_file[0], velocity_file[1], distance=my_distance, n_oversample=2
    )
    conv_grad = (1 * u.pc.to(u.au) / 10.0 * u.arcsec).to(u.deg) / u.pc
    input_grad = conv_grad * np.sqrt(gx**2 + gy**2)
    input_PA = np.rad2deg(np.arctan2(gx.value, gy.value))

    assert pytest.approx(result_all["grad"]) == input_grad.value
    assert pytest.approx(result_all["posang"]) == input_PA
    assert pytest.approx(result_all["vc"].value, abs=0.05) == v0.value

    assert pytest.approx(result_all["header"]["VG"]) == input_grad.value
    assert pytest.approx(result_all["header"]["VG_PA"]) == input_PA
    assert pytest.approx(result_all["header"]["VG_vc"], abs=0.05) == v0.value

    with pytest.raises(
        FileNotFoundError, match="File not found: nonexistent_file.fits"
    ):
        # Test with a non-existent file
        velocity_tools.vgrad.vfit_image(
            "nonexistent_file.fits",
            velocity_file[1],
            distance=my_distance,
            n_oversample=2,
        )
    with pytest.raises(
        FileNotFoundError, match="File not found: nonexistent_file.fits"
    ):
        # Test with a non-existent file
        velocity_tools.vgrad.vfit_image(
            velocity_file[0],
            "nonexistent_file.fits",
            distance=my_distance,
            n_oversample=2,
        )


def test_noisy_grid():
    y, x = np.indices((4, 5)) * u.arcsec
    rng = np.random.default_rng(42)
    noise = rng.normal(size=x.shape)
    ev = rng.uniform(0.1, 0.3, x.shape) * u.km / u.s
    v = (2 * x.value - y.value) * u.km / u.s + noise * ev
    samples = (x, y, v, ev)
    flat = tuple(sample.ravel() for sample in samples)
    fit = velocity_tools.vgrad.vfit(*samples)
    expected = velocity_tools.vgrad.vfit(*flat)
    np.testing.assert_allclose(fit["v_pred"], expected["v_pred"].reshape(x.shape))
    residual = (v.value - fit["v_pred"]) / ev.value
    assert fit["chisq"] == pytest.approx(np.sum(residual**2) / (v.size - 3))
    assert fit["chisq"] == pytest.approx(expected["chisq"])

    options = dict(width=2.2 * u.arcsec, nmin=4)
    local = velocity_tools.vgrad.vfit_local(*samples, **options)
    flat_local = velocity_tools.vgrad.vfit_local(*flat, **options)
    for key in local:
        np.testing.assert_allclose(local[key], flat_local[key].reshape(x.shape))
    for fitter in (velocity_tools.vgrad.vfit, velocity_tools.vgrad.vfit_local):
        with pytest.raises(ValueError, match="matching shapes"):
            fitter(x, y, v, ev.ravel())


def test_rank_and_local_threshold():
    x = np.array([0, 0, 1, 10, 11, 12, 20]) * u.arcsec
    y = np.array([0, 1, 0, 10, 11, 12, 20]) * u.arcsec
    v = (x.value + 2 * y.value) * u.km / u.s
    ev = np.ones(x.size) * u.km / u.s
    samples = (x, y, v, ev)
    for section in (slice(3, 6), slice(0, 2)):
        with pytest.raises(ValueError, match="unique plane"):
            velocity_tools.vgrad.vfit(*(s[section] for s in samples))
    fit = velocity_tools.vgrad.vfit(*(s[:3] for s in samples))
    np.testing.assert_allclose(fit["v_pred"], v.value[:3], atol=1e-14)
    assert np.isnan(fit["chisq"])
    local = velocity_tools.vgrad.vfit_local(*samples, width=5 * u.arcsec, nmin=3)
    for key, values in local.items():
        np.testing.assert_allclose(values[:3], fit[key])
        assert np.isnan(values[3:]).all()


@pytest.mark.parametrize(
    "units",
    [
        ("m/s", "m/s"),
        ("m s-1", "km/s"),
        ("km/s", "m/s"),
        (None, "m/s"),
        ("m/s", None),
        (None, None),
    ],
)
def test_image_velocity_units(velocity_file, units):
    baseline = []
    for path in velocity_file:
        data, header = fits.getdata(path, header=True)
        fits.writeto(path, data[:4, :4], header, overwrite=True)
        baseline.append((data[:4, :4], header))
    expected = velocity_tools.vgrad.vfit_image(*velocity_file, n_oversample=2)
    for path, unit, (data, header) in zip(velocity_file, units, baseline):
        if unit is None:
            del header["BUNIT"]
        else:
            header["BUNIT"] = unit
            data = (data * u.km / u.s).to_value(u.Unit(unit))
        fits.writeto(path, data, header, overwrite=True)
    actual = velocity_tools.vgrad.vfit_image(*velocity_file, n_oversample=2)
    for key in ("grad", "posang", "paerr", "grad_err", "vc"):
        np.testing.assert_allclose(actual[key], expected[key])
    for key in ("VG", "VGerr", "VG_PA", "VG_PAerr", "VG_vc"):
        assert actual["header"][key] == pytest.approx(expected["header"][key])


@pytest.mark.parametrize("index,unit", [(0, "K"), (1, "invalid")])
def test_invalid_velocity_unit(velocity_file, index, unit):
    path = velocity_file[index]
    fits.setval(path, "BUNIT", value=unit)
    with pytest.raises(ValueError) as error:
        velocity_tools.vgrad.vfit_image(*velocity_file)
    assert path in str(error.value)


def test_indexed_neighborhood_membership():
    vg = velocity_tools.vgrad
    # Decreasing x, a masked pixel, and points immediately around the edge.
    x = np.array([np.nextafter(1.0, 2.0), 1.0, np.nextafter(1.0, 0.0), 0.0]) * u.arcsec
    y = np.arange(3) * u.arcsec
    xx, yy = np.meshgrid(x, y)
    valid = np.ones(xx.shape, dtype=bool)
    valid[1, 2] = False
    xx, yy = xx[valid], yy[valid]
    width = 2 * u.arcsec
    grid = list(vg._grid_neighborhoods(x, y, valid, width))
    points = list(vg._point_neighborhoods(xx, yy, width))
    assert len(grid) == len(points) == xx.size
    for i, (regular, irregular) in enumerate(zip(grid, points)):
        members = np.flatnonzero(
            (abs(xx - xx[i]) <= width / 2) & (abs(yy - yy[i]) <= width / 2)
        )
        np.testing.assert_array_equal(regular, members)
        np.testing.assert_array_equal(irregular, members)


def test_constant_velocity_fits(tmp_path):
    y, x = np.indices((4, 4))
    velocity = np.full(x.shape, 7.3)
    error = (1 + x + 3 * y) / 10
    unit = u.km / u.s
    args = (x * u.arcsec, y * u.arcsec, velocity * unit, error * unit)
    fit = velocity_tools.vgrad.vfit(*args)
    local = velocity_tools.vgrad.vfit_local(*args, width=2 * u.arcsec, nmin=3)
    np.testing.assert_array_equal(fit["v_pred"], velocity)
    header = fits.Header(dict(CDELT1=-0.001, CDELT2=0.001, BMAJ=0.002, BMIN=0.002))
    paths = [tmp_path / "v.fits", tmp_path / "err.fits"]
    for path, data in zip(paths, (velocity, error)):
        fits.writeto(path, data, header)
    image = velocity_tools.vgrad.vfit_image(*paths, n_oversample=1)
    for result in (fit, local, image):
        assert np.all(result["grad"] == 0)
        for key in ("posang", "paerr", "grad_err"):
            assert np.isnan(result[key]).all()
    assert fit["vc"] == 7.3
    np.testing.assert_array_equal(local["vc"], velocity)
    output = tmp_path / "gradient.fits"
    fits.writeto(output, image["grad"], image["header"])
    restored = fits.getheader(output)
    assert restored["VG"] == 0 and restored["VG_vc"] == 7.3
    for key in ("VG_PA", "VG_PAerr", "VGerr"):
        assert restored[key] is None


def test_weak_velocity_gradient():
    y, x = np.indices((4, 4)) * u.arcsec
    v = (x.value - 2 * y.value) * u.km / u.s
    error = np.ones(x.shape) * u.km / u.s
    reference = velocity_tools.vgrad.vfit(x, y, v, error)
    weak = velocity_tools.vgrad.vfit(x, y, v * 1e-14, error)
    for key, scale in (
        ("grad", 1e-14),
        ("posang", 1),
        ("grad_err", 1),
        ("paerr", 1e14),
    ):
        np.testing.assert_allclose(
            weak[key], reference[key] * scale, rtol=1e-12, atol=0
        )
