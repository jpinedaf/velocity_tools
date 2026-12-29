from unittest.mock import Mock

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from spectral_cube import SpectralCube
import velocity_tools.coordinate_offsets as coordinate_offsets

import pytest


def test_generate_offsets() -> None:
    #
    # check header is valid
    data = np.ones(shape=(11, 11))
    hdu = fits.PrimaryHDU(data)
    ra0 = 3.5 * u.deg
    dec0 = 30 * u.deg
    cdelt = 10 * u.arcsec.to(u.deg)
    hdu.header["CRVAL1"] = (ra0.value, "deg")
    hdu.header["CRVAL2"] = (dec0.value, "deg")
    hdu.header["CRPIX1"] = 5.0
    hdu.header["CRPIX2"] = 5.0
    hdu.header["CDELT1"] = -cdelt
    hdu.header["CDELT2"] = cdelt
    hdu.header["CTYPE1"] = "RA---TAN"
    hdu.header["CTYPE2"] = "DEC--TAN"

    # The reference pixel has FITS (one-based) coordinates (5, 5).
    icrs = SkyCoord(ra0, dec0, frame="icrs")
    fk5 = icrs.fk5

    def offsets(header, center):
        return coordinate_offsets.generate_offsets(
            header,
            center.ra,
            center.dec,
            frame=center.frame.name,
            pa_angle=0 * u.deg,
            inclination=0 * u.deg,
        )

    native = offsets(hdu.header, icrs)
    transformed = offsets(hdu.header, fk5)
    cube = hdu.header.copy()
    cube.update(
        NAXIS=3, NAXIS3=4, CTYPE3="FREQ", CUNIT3="Hz", CRPIX3=1, CRVAL3=1e9, CDELT3=1e6
    )
    from_cube = offsets(cube, icrs)
    assert native.r.shape == (11, 11)
    assert native.r[4, 4].to_value(u.arcsec) < 1e-8
    assert native.pre_lon[4, 5].to_value(u.arcsec) == pytest.approx(-10)
    assert native.pre_lat[5, 4].to_value(u.arcsec) == pytest.approx(10)
    for name in ("pre_lat", "pre_lon", "r", "lon", "lat"):
        reference = getattr(native, name).to_value(u.arcsec)
        np.testing.assert_allclose(
            getattr(transformed, name).to_value(u.arcsec), reference, atol=1e-5
        )
        np.testing.assert_allclose(
            getattr(from_cube, name).to_value(u.arcsec), reference, atol=1e-9
        )

    rotated = coordinate_offsets.generate_offsets(
        hdu.header, ra0, dec0, frame="icrs", pa_angle=45 * u.deg, inclination=60 * u.deg
    )
    # A point 10 arcsec north projects equally onto the rotated axes.
    # Inclination doubles the signed minor-axis displacement.
    pixel = (5, 4)
    major = 10 / np.sqrt(2)
    minor = -2 * major
    for quantity, expected in [
        (rotated.lat, major),
        (rotated.lon, minor),
        (rotated.r, np.hypot(major, minor)),
    ]:
        assert quantity[pixel].to_value(u.arcsec) == pytest.approx(expected)
    assert rotated.theta[pixel].to_value(u.rad) == pytest.approx(
        np.arctan2(minor, major)
    )


def test_average_profile() -> None:
    from velocity_tools.coordinate_offsets import average_profile

    # Generate some data
    def function_profile(x):
        return 10 + x**-2

    n_sample = 1000
    x_axis = 1 + 10 * np.random.rand(n_sample)
    y_axis = function_profile(x_axis) + np.random.rand(n_sample) * 0.1

    # Calculate the average profile
    xbin, ybin, dxbin, dybin = coordinate_offsets.average_profile(
        x_axis, y_axis, dx=1.0
    )
    assert len(xbin) == len(ybin)
    assert len(xbin) == len(dxbin)
    assert len(xbin) == len(dybin)
    assert pytest.approx(ybin, rel=0.05) == function_profile(xbin)


@pytest.mark.parametrize("log", [False, True])
def test_profile_edges_and_empty_bins(log):
    radius = np.array([0.0, 1.0, 3.0, 4.0])
    if log:
        radius = np.exp(radius)
    values = np.array([1.0, 2.0, 4.0, 8.0])
    for errors in (None, np.ones(4)):
        _, mean, _, uncertainty = coordinate_offsets.average_profile(
            radius, values, 1.0, dy=errors, log=log
        )
        np.testing.assert_allclose(mean, [1.0, 2.0, np.nan, 6.0])
        assert np.isnan(uncertainty[2])
    _, mean, _, _ = coordinate_offsets.average_profile(np.ones(4), values, 1.0, log=log)
    np.testing.assert_allclose(mean, [values.mean()])


@pytest.mark.parametrize(
    "width,log,error",
    [(0, False, None), (1, True, None), (1, False, [np.inf]), (1, False, [0])],
)
def test_profile_validation(width, log, error):
    with pytest.raises(ValueError):
        coordinate_offsets.average_profile([0], [1], width, dy=error, log=log)


@pytest.fixture
def frequency_cube():
    wcs = WCS(naxis=3)
    wcs.wcs.ctype = ["RA---TAN", "DEC--TAN", "FREQ"]
    wcs.wcs.crpix = [1, 1, 1]
    # With this rest frequency, a 1 Hz drop gives 1 m/s radio velocity.
    wcs.wcs.restfrq = 299792458.0
    wcs.wcs.crval = [0, 0, wcs.wcs.restfrq]
    wcs.wcs.cdelt = [-0.01, 0.01, -30000000.0]
    return SpectralCube(data=np.ones((3, 2, 3)) * u.K, wcs=wcs)


def test_mask_velocity(frequency_cube):
    centroids = [[0, 1, np.nan], [30000.5, 60000, -1]] * u.km / u.s
    width = 1 * u.km / u.s
    expected = [[[1, 0, 0], [0, 0, 0]], [[0, 0, 0], [1, 0, 0]], [[0, 0, 0], [0, 1, 0]]]
    for unit in (u.km / u.s, u.m / u.s):
        mask = coordinate_offsets.mask_velocity(
            frequency_cube, centroids.to(unit), width.to(unit)
        )
        np.testing.assert_array_equal(mask, expected)


@pytest.mark.parametrize("shape", [(1, 3), (3, 2)])
def test_mask_velocity_shape(frequency_cube, shape):
    with pytest.raises(ValueError, match="cube spatial shape"):
        coordinate_offsets.mask_velocity(frequency_cube, np.zeros(shape) * u.km / u.s)


def test_profile_uncertainties():
    radii, values = [1, 1], [2, 12]
    _, mean, _, error = coordinate_offsets.average_profile(radii, values, 1, dy=[1, 2])
    np.testing.assert_allclose(mean, [4])
    np.testing.assert_allclose(error, [1 / np.sqrt(1.25)])
    for oversample in (1, 4):
        _, mean, _, error = coordinate_offsets.average_profile(
            radii, values, 1, oversample=oversample
        )
        np.testing.assert_allclose(mean, [7])
        np.testing.assert_allclose(error, [5 * np.sqrt(oversample / 2)])


def test_deprecated_velocity_wrappers(monkeypatch):
    from velocity_tools import keplerian_field

    convolve = Mock()
    monkeypatch.setattr(keplerian_field, "convolve_Vlsr", convolve)
    data, header = np.ones((2, 2)), fits.Header()
    with pytest.warns(
        DeprecationWarning,
        match=r"removed in version 1\.5\. Use keplerian_field\.convolve_Vlsr",
    ):
        assert coordinate_offsets.convolve_Vlsr(data, header) is convolve.return_value
    convolve.assert_called_once_with(data, header, dilation=False)
    with pytest.warns(
        DeprecationWarning,
        match=r"removed in version 1\.5\. Use keplerian_field\.generate_Vlsr",
    ):
        assert coordinate_offsets.generate_Vlsr(1 * u.au, 0 * u.deg) is None


def test_tiled_offsets_and_cache_isolation():
    header = fits.PrimaryHDU(np.zeros((260, 256))).header
    header.update(
        CTYPE1="RA---TAN",
        CTYPE2="DEC--TAN",
        CDELT1=-0.001,
        CDELT2=0.001,
        CRVAL1=20.0,
        CRVAL2=10.0,
        CRPIX1=128,
        CRPIX2=128,
    )
    center = SkyCoord(20 * u.deg, 10 * u.deg, frame="fk5")
    yy, xx = np.indices((260, 256))
    for delta in (0.0, 0.1):
        header["CRVAL1"] = 20.0 + delta
        expected = (
            WCS(header).pixel_to_world(xx, yy).transform_to(center.skyoffset_frame())
        )
        for angle in (30, 45):
            result = coordinate_offsets.generate_offsets(
                header, center.ra, center.dec, pa_angle=angle * u.deg
            )
            np.testing.assert_array_equal(result.pre_lon, expected.lon)
            np.testing.assert_array_equal(result.pre_lat, expected.lat)
            assert result.pre_lon.wrap_angle == expected.lon.wrap_angle
            result.pre_lon[0, 0] = 90 * u.deg
            result.pre_lat[0, 0] = 90 * u.deg


def test_mask_cutoff_neighbors(frequency_cube):
    width = 1 * u.km / u.s
    edge = width.to_value(u.m / u.s)
    row = [np.nextafter(edge, 0), edge, np.nextafter(edge, np.inf)]
    centroids = np.array([row, row]) * u.m / u.s
    mask = coordinate_offsets.mask_velocity(frequency_cube, centroids, width)
    np.testing.assert_array_equal(mask[0], [[1, 0, 0], [1, 0, 0]])
    assert mask.dtype == np.dtype(float)


def test_grouped_profiles_preserve_reduction_order():
    rng = np.random.default_rng(42)
    radii = rng.choice([1.0, 2.0, 4.0, 5.0], (24, 16))
    values = rng.normal(size=radii.shape)
    errors = rng.uniform(0.1, 0.5, radii.shape)
    for dy in (None, errors):
        _, means, _, uncertainties = coordinate_offsets.average_profile(
            radii, values, 1, dy
        )
        for i, lower in enumerate(range(1, 5)):
            members = (radii == lower) if lower < 4 else (radii >= lower)
            group = values[members]
            if not group.size:
                assert np.isnan(means[i]) and np.isnan(uncertainties[i])
            elif dy is None:
                assert means[i] == np.mean(group)
                assert uncertainties[i] == np.std(group) / np.sqrt(group.size)
            else:
                weights = 1.0 / dy[members] ** 2
                assert means[i] == np.average(group, weights=weights)
                assert uncertainties[i] == 1.0 / np.sqrt(weights.sum())
