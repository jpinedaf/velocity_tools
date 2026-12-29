import numpy as np
import sys
import os

import astropy.units as u
from astropy.io import fits
from scipy.spatial import cKDTree


class _UndefinedPlaneError(ValueError):
    """The input positions do not determine a unique plane."""


def _flatten_samples(x, y, v, ev):
    if not (x.shape == y.shape == v.shape == ev.shape):
        raise ValueError("x, y, v and ev must have matching shapes")
    return x.ravel(), y.ravel(), v.ravel(), ev.ravel()


def vfit(x, y, v, ev, distance=300.0 * u.pc):
    """
    .. py:function:: vfit(x, y, v, ev, [distance=300.0*u.pc])

    It calculates the velocity gradient to a group of velocity
    measuments.

    :param float x: The array with the offsets in x-axis (usually delta RA)
    in angle units.
    :param float y: The array with the offsets in y-axis (usually delta Dec)
    in angle units.
    :param float v: The array with the velocity measurements (usually Vlsr)
    in velocity units.
    :param float ev: The array with the uncertainty in the velocity
    measurements (usually Vlsr) in velocity units.
    :float distance: The distance to the region studied with distance
    units. Default value is 300 pc.
    :return: structure with results from the fit. The gradient is in units
    of km/s/pc, while the position angle is in degrees measured
    East-from-North. Velocities are reported in km/s. Predicted velocities
    have the input shape. Three non-collinear samples give NaN reduced
    chi-square because there are no residual degrees of freedom. At zero gradient,
    the position angle and the propagated angle and gradient errors are NaN.
    :raises ValueError: If shapes differ or positions cannot define a unique plane.
    """
    shape = x.shape
    x, y, v, ev = _flatten_samples(x, y, v, ev)
    if x.size < 3:
        raise _UndefinedPlaneError(
            "A unique plane requires three non-collinear samples"
        )
    if np.count_nonzero(np.isnan(x)):
        sys.exit("There are NaNs in x-axis")
    if np.count_nonzero(np.isnan(y)):
        sys.exit("There are NaNs in y-axis")
    if np.count_nonzero(np.isnan(v)):
        sys.exit("There are NaNs in v-axis")
    if np.count_nonzero(np.isnan(ev)):
        sys.exit("There are NaNs in velocity error")
    if np.count_nonzero(ev == 0.0):
        sys.exit("There are 0.0 in velocity error")
    #
    if distance <= 0:
        sys.exit("distance cannot be negative")

    return _fit_plane(*_fit_inputs(x, y, v, ev, distance), shape)


def _fit_inputs(x, y, v, ev, distance):
    x_d = (x.to("", equivalencies=u.dimensionless_angles()) * distance).to(u.pc).value
    y_d = (y.to("", equivalencies=u.dimensionless_angles()) * distance).to(u.pc).value

    # Obtain total weight, and average (x,y,v) to create new variables (dx,dy,dv)
    # which provide a lower uncertainty in the fit.
    #
    v_d = v.to(u.km / u.s).value
    ev_d = ev.to(u.km / u.s).value
    wt = 1.0 / ev_d**2
    return x_d, y_d, v_d, ev_d, wt


def _fit_plane(x_d, y_d, v_d, ev_d, wt, shape):
    #
    suma = np.sum(wt)
    x_mean = np.sum(x_d * wt) / suma
    y_mean = np.sum(y_d * wt) / suma
    # Center an exactly constant field without rounding its common velocity.
    v_mean = v_d[0] if np.all(v_d == v_d[0]) else np.sum(v_d * wt) / suma
    # relative units
    dx = x_d - x_mean
    dy = y_d - y_mean
    dv = v_d - v_mean
    #
    design = np.column_stack((np.ones(dx.size), dx, dy)) / ev_d[:, None]
    left, singular_values, right = np.linalg.svd(design, full_matrices=False)
    tolerance = np.finfo(design.dtype).eps * max(design.shape) * singular_values[0]
    if singular_values[-1] <= tolerance:
        raise _UndefinedPlaneError(
            "A unique plane requires three non-collinear samples"
        )
    inverse_axes = right.T / singular_values
    coeffs = inverse_axes @ (left.T @ (dv / ev_d))
    covar = inverse_axes @ inverse_axes.T
    errx = np.sqrt(covar[1, 1])
    erry = np.sqrt(covar[2, 2])
    #
    gx = coeffs[1]
    gy = coeffs[2]
    # best fit mean V_lsr and predicted velocities
    vc = coeffs[0] + v_mean
    vp = coeffs[0] + gx * dx + gy * dy
    grad = np.sqrt(gx**2 + gy**2)
    # chi^2_red
    red_chisq = np.sum((dv - vp) ** 2 * wt) / (dv.size - 3) if dv.size > 3 else np.nan

    vc_err = 0.0
    if gx == 0 and gy == 0:
        posang = grad_err = paerr = np.nan
    else:
        posang = np.rad2deg(np.arctan2(gx, gy))
        grad_err = (
            np.sqrt((gx * errx) ** 2 + (gy * erry) ** 2 + 2 * gx * gy * covar[2, 1])
            / grad
        )

        paerr = np.rad2deg(
            np.sqrt(
                (gx / (gx**2 + gy**2)) ** 2 * erry**2
                + (gy / (gx**2 + gy**2)) ** 2 * errx**2
                - 2 * gx * gy / (gx**2 + gy**2) ** 2 * covar[2, 1]
            )
        )
    chisq = red_chisq
    vp += v_mean

    results = {
        "grad": grad,
        "grad_err": grad_err,
        "posang": posang,
        "paerr": paerr,
        "chisq": chisq,
        "vc": vc,
        "vc_err": vc_err,
        "v_pred": vp.reshape(shape),
    }

    return results


def vfit_local(x, y, v, ev, distance=300.0 * u.pc, width=45 * u.arcsec, nmin=7.0):
    """
    .. py:function:: vfit_local(x, y, v, ev, [distance=300.0*u.pc],
    [width=45*u.arcsec], [nmin=7])

    It calculates the velocity gradient to a group of velocity
    measuments. It uses a box of a requested width to determine which
    pixels to use in the local calculation. The calculation is performed
    at every pixel, and it uses the vfit() function.



    nmin is the number of pixels, a value of 7 is a good value in the case
        of a Nyquist sampled dataset.
    :param float x: The array with the offsets in x-axis (usually delta RA)
    in angle units.
    :param float y: The array with the offsets in y-axis (usually delta Dec)
    in angle units.
    :param float v: The array with the velocity measurements (usually Vlsr)
    in velocity units.
    :param float ev: The array with the uncertainty in the velocity
    measurements (usually Vlsr) in velocity units.
    :float distance: The distance to the region studied with distance
    units. Default value is 300 pc.
    :float width: The angular size of the box used in the pixel selection for
    calculation, in units of angle. Default value is 45 arcsec.
    :float nmin: Minimum number of pixels in the requested box to perform the
    gradient fit. Default value is 7.
    :return: Arrays with the input shape. Undersampled or collinear
        neighborhoods have NaN entries.
    """

    shape = x.shape
    x, y, v, ev = _flatten_samples(x, y, v, ev)
    groups = _point_neighborhoods(x, y, width)
    return _local_fits(x, y, v, ev, distance, nmin, groups, shape)


def _point_neighborhoods(x, y, width):
    # A Chebyshev ball has the original square window. Sorted indices keep
    # the reduction and SVD input order identical to boolean indexing.
    if (
        x.size
        and isinstance(x, u.Quantity)
        and isinstance(y, u.Quantity)
        and isinstance(width, u.Quantity)
        and width.isscalar
        and width.unit.is_equivalent(x.unit)
        and x.unit == y.unit
        and x.dtype == y.dtype == np.float64
        and np.isfinite(width)
        and width >= 0
        and np.isfinite(x).all()
        and np.isfinite(y).all()
    ):
        points = np.column_stack((x.value, y.value))
        tree = cKDTree(points)
        radius = (width * 0.5).to_value(x.unit)
        for point in points:
            yield np.asarray(
                tree.query_ball_point(point, radius, p=np.inf, return_sorted=True),
                dtype=np.intp,
            )
    else:
        for x_i, y_i in zip(x, y):
            match = (np.abs(x - x_i) <= width * 0.5) & (np.abs(y - y_i) <= width * 0.5)
            yield np.flatnonzero(match)


def _grid_neighborhoods(x, y, valid, width):
    # Axis membership uses the same angular subtraction as the point path,
    # including for decreasing FITS axes and samples on a floating-point edge.
    def windows(axis):
        for center in axis:
            members = np.flatnonzero(np.abs(axis - center) <= width * 0.5)
            yield slice(members[0], members[-1] + 1) if members.size else slice(0, 0)

    cols, rows = list(windows(x)), list(windows(y))
    indices = np.full(valid.shape, -1, dtype=np.intp)
    indices[valid] = np.arange(np.count_nonzero(valid))
    for row, col in zip(*np.nonzero(valid)):
        box = indices[rows[row], cols[col]]
        yield box[box >= 0]


def _local_fits(x, y, v, ev, distance, nmin, groups, shape):
    results = {
        key: np.full(x.size, np.nan)
        for key in ("grad", "grad_err", "posang", "paerr", "vc", "chisq")
    }
    inputs = None
    # Invalid samples must only raise if a selected neighborhood contains them.
    clean = (
        isinstance(distance, u.Quantity)
        and distance.isscalar
        and np.isfinite(v).all()
        and np.isfinite(ev).all()
        and np.all(ev != 0)
    )
    for index, gd in enumerate(groups):
        if gd.size < max(3, nmin):
            continue
        try:
            if clean and distance > 0:
                if inputs is None:
                    inputs = _fit_inputs(x, y, v, ev, distance)
                fit = _fit_plane(*(values[gd] for values in inputs), (gd.size,))
            else:
                fit = vfit(x[gd], y[gd], v[gd], ev[gd], distance=distance)
        except _UndefinedPlaneError:
            continue
        for key, values in results.items():
            values[index] = fit[key]
    return {key: values.reshape(shape) for key, values in results.items()}


def _read_velocity_map(filename):
    data, header = fits.getdata(filename, header=True)
    bunit = header.get("BUNIT", "km/s")
    try:
        velocity = (data * u.Unit(bunit)).to(u.km / u.s)
    except ValueError as exc:
        raise ValueError(f"{filename}: invalid velocity BUNIT {bunit!r}") from exc
    return velocity, header


def vfit_image(file_vc, file_evc, distance=300.0 * u.pc, width=None, n_oversample=7):
    """
    .. py:function:: vfit_image(file_vc, file_evc, [distance=300.0*u.pc],
    [width=45*u.arcsec], [n_oversample=7])

    It loads the velocity and error in the velocity maps and calculates
    the global velocity gradient and all the local velocity gradients
    possible.
    It uses a box of a requested width to determine which
    pixels to use in the local calculation.


    nmin is the number of pixels, a value of 7 is a good value in the case
        of a Nyquist sampled dataset.
    :param str file_vc: The filename to the FITS file with the centroid
    velocity measurements. If no unit is present in the header,
    it assumes km/s.
    :param str file_evc: The filename to the FITS file with the uncertainty
    to the centroid velocity measurements. If no unit is present in the header,
    it assumes km/s.
    :float distance: The distance to the region studied with distance
    units. Default value is 300 pc.
    :float width: The angular size of the box used in the pixel selection for
    calculation, in units of angle. Default value is 45 arcsec.
    :float n_oversample: Minimum number of pixels in the requested box to
    perform the gradient fit (in a Nyquist sampled map). In the case of
    oversampled maps (e.g., interferometers), the code takes the oversampling
    into account to correct for this. Default value is 7.
    :return: structure with results from all the fits.
    """
    if not os.path.isfile(file_vc):
        raise FileNotFoundError(f"File not found: {file_vc}")
    if not os.path.isfile(file_evc):
        raise FileNotFoundError(f"File not found: {file_evc}")

    vc, hd = _read_velocity_map(file_vc)
    evc, _ = _read_velocity_map(file_evc)
    if vc.shape != evc.shape:
        raise ValueError("Velocity and uncertainty maps must have matching shapes")
    x = np.arange(hd["NAXIS1"]) * hd["CDELT1"] * u.deg
    y = np.arange(hd["NAXIS2"]) * hd["CDELT2"] * u.deg
    xv, yv = np.meshgrid(x, y, indexing="xy")
    gd = np.isfinite(vc * evc) & (evc.value != 0)

    if width is None:
        width = 2 * hd["BMAJ"] * u.deg

    beam_pix = np.abs((hd["BMAJ"] * hd["BMIN"]) / (4 * hd["CDELT1"] * hd["CDELT2"]))
    result_all = vfit(xv[gd], yv[gd], vc[gd], evc[gd], distance=distance)
    groups = _grid_neighborhoods(x, y, gd, width)
    result = _local_fits(
        xv[gd],
        yv[gd],
        vc[gd],
        evc[gd],
        distance,
        n_oversample * beam_pix,
        groups,
        (np.count_nonzero(gd),),
    )
    grad = np.empty(vc.shape) + np.nan
    grad_err = np.empty(vc.shape) + np.nan
    grad_PA = np.empty(vc.shape) + np.nan
    grad_PA_err = np.empty(vc.shape) + np.nan
    grad_vc = np.empty(vc.shape) + np.nan
    # v_pred = grad

    grad[gd] = result["grad"]
    grad_err[gd] = result["grad_err"]
    grad_PA[gd] = result["posang"]
    grad_PA_err[gd] = result["paerr"]
    grad_vc[gd] = result["vc"]
    #
    # Store global fit results in header
    #
    print(result_all)
    hd["VG"] = result_all["grad"]
    hd["VGerr"] = None if np.isnan(result_all["grad_err"]) else result_all["grad_err"]
    hd["VG_PA"] = None if np.isnan(result_all["posang"]) else result_all["posang"]
    hd["VG_PAerr"] = None if np.isnan(result_all["paerr"]) else result_all["paerr"]
    hd["VG_vc"] = result_all["vc"]
    results_image = {
        "grad": grad,
        "grad_err": grad_err,
        "posang": grad_PA,
        "paerr": grad_PA_err,
        "vc": vc,
        "header": hd,
    }
    return results_image
