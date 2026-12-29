import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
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
            header, center.ra, center.dec, frame=center.frame.name,
            pa_angle=0 * u.deg, inclination=0 * u.deg)

    native = offsets(hdu.header, icrs)
    transformed = offsets(hdu.header, fk5)
    cube = hdu.header.copy()
    cube.update(NAXIS=3, NAXIS3=4, CTYPE3="FREQ", CUNIT3="Hz",
                CRPIX3=1, CRVAL3=1e9, CDELT3=1e6)
    from_cube = offsets(cube, icrs)
    assert native.r.shape == (11, 11)
    assert native.r[4, 4].to_value(u.arcsec) < 1e-8
    assert native.pre_lon[4, 5].to_value(u.arcsec) == pytest.approx(-10)
    assert native.pre_lat[5, 4].to_value(u.arcsec) == pytest.approx(10)
    for name in ("pre_lat", "pre_lon", "r", "lon", "lat"):
        reference = getattr(native, name).to_value(u.arcsec)
        np.testing.assert_allclose(getattr(transformed, name).to_value(u.arcsec), reference, atol=1e-5)
        np.testing.assert_allclose(getattr(from_cube, name).to_value(u.arcsec), reference, atol=1e-9)


def test_average_profile() -> None:
    from velocity_tools.coordinate_offsets import average_profile

    # Generate some data
    def function_profile(x):
        return 10 + x**-2
    n_sample = 1000
    x_axis = 1 + 10 * np.random.rand(n_sample)
    y_axis = function_profile(x_axis) + np.random.rand(n_sample) * 0.1

    # Calculate the average profile
    xbin, ybin, dxbin, dybin = coordinate_offsets.average_profile(x_axis, y_axis, dx=1.0)
    assert len(xbin) == len(ybin)
    assert len(xbin) == len(dxbin)
    assert len(xbin) == len(dybin)
    assert pytest.approx(ybin, rel=0.05) == function_profile(xbin)

@pytest.mark.parametrize("log", [False, True])
def test_profile_edges_and_empty_bins(log):
    radius = np.array([0., 1., 3., 4.])
    if log:
        radius = np.exp(radius)
    values = np.array([1., 2., 4., 8.])
    for errors in (None, np.ones(4)):
        _, mean, _, uncertainty = coordinate_offsets.average_profile(
            radius, values, 1., dy=errors, log=log)
        np.testing.assert_allclose(mean, [1., 2., np.nan, 6.])
        assert np.isnan(uncertainty[2])
    _, mean, _, _ = coordinate_offsets.average_profile(np.ones(4), values, 1., log=log)
    np.testing.assert_allclose(mean, [values.mean()])


@pytest.mark.parametrize("width,log,error", [(0, False, None), (1, True, None),
                                             (1, False, [np.inf]), (1, False, [0])])
def test_profile_validation(width, log, error):
    with pytest.raises(ValueError):
        coordinate_offsets.average_profile([0], [1], width, dy=error, log=log)
