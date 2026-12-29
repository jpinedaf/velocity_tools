import warnings

import astropy.units as u
import numpy as np
from astropy import wcs
from astropy.coordinates import SkyCoord
from astropy.io.fits import Header


class result_container:
    """Function to create class container"""

    pass


def convolve_Vlsr(V_lsr, header):
    """
    It Convolves a pure theoretical Vlsr map with a requested beam.
    The beam is setup using the FITS header of the expected observation.
    The convolution would mimick (at least at first order) the effect of a
    finite beam size in the observations.
    The header is also used to convert the beam into pixel units before
    convolving the map

    param :
    Vlsr : image with Velocity map to be convolved. It handles astropy.units.
    header : FITS header with beam and pixel size information
    """
    warnings.warn(
        "coordinate_offsets.convolve_Vlsr is deprecated and will be removed in version 1.5. "
        "Use keplerian_field.convolve_Vlsr instead.",
        DeprecationWarning,
    )
    from . import keplerian_field

    return keplerian_field.convolve_Vlsr(V_lsr, header, dilation=False)


def generate_Vlsr(
    radius,
    angle,
    inclination=42.0 * u.deg,
    R_out=300.0 * u.au,
    Mstar=2.2 * u.Msun,
    Vc=5.2 * u.km / u.s,
) -> None:
    warnings.warn(
        "coordinate_offsets.generate_Vlsr is deprecated and will be removed in version 1.5. "
        "Use keplerian_field.generate_Vlsr instead.",
        DeprecationWarning,
    )
    return None


# Retain geometry for the most recent grid and scalar reference position.
# Results handed to callers are independent copies of these two arrays.
_last_geometry = None


def _sky_offsets(header, center, frame):
    global _last_geometry
    key = None
    if (
        isinstance(header, Header)
        and isinstance(frame, str)
        and center.isscalar
        and frame.lower() in ("icrs", "fk5", "fk4", "galactic")
    ):
        key = (
            tuple((card.keyword, card.value) for card in header.cards),
            frame,
            tuple(
                (angle.unit, angle.dtype, angle.value.tobytes())
                for angle in (center.spherical.lon, center.spherical.lat)
            ),
        )
        previous = _last_geometry
        if previous is not None and key == previous[0]:
            return previous[1].copy(), previous[2].copy()

    celestial = wcs.WCS(header).celestial
    shape = celestial.array_shape
    # An array of reference positions can broadcast against the entire map.
    rows = max(1, 65536 // max(1, shape[1])) if center.isscalar else max(1, shape[0])
    offset_frame = center.skyoffset_frame()
    for start in range(0, max(1, shape[0]), rows):
        stop = min(start + rows, shape[0])
        yy, xx = np.mgrid[start:stop, : shape[1]]
        offsets = celestial.pixel_to_world(xx, yy).transform_to(offset_frame)
        if start == 0:
            lon = np.empty_like(offsets.lon, shape=shape)
            lat = np.empty_like(offsets.lat, shape=shape)
        lon[start:stop] = offsets.lon
        lat[start:stop] = offsets.lat
    if key is not None:
        _last_geometry = (key, lon.copy(), lat.copy())
    return lon, lat


def generate_offsets(
    header, ra0, dec0, frame="fk5", pa_angle=142.0 * u.deg, inclination=42.0 * u.deg
):
    """
    Main geometry: major axis in deprojected lon variable, while lat is the minor axis

    :param header: FITS header of the file to be used
    :param ra0: RA of reference point for offset calculation (with units)
    :param dec0: Dec of reference point for offset calculation (with units)
    :param frame: coordinate frame for reference point (default='fk5')
    :param pa_angle: PA angle in deg
    :param inclination: inclination angle in deg
    :return: a structure with the radius and position angle in the deprojected
       coordinates, and the x and y offsets also in deprojected coordinates
    """
    #
    center = SkyCoord(ra0, dec0, frame=frame)
    lon, lat = _sky_offsets(header, center, frame)
    # Rotate the axes
    c, s = np.cos(pa_angle), np.sin(pa_angle)
    lat_pa = c * lat + s * lon
    lon_pa = -s * lat + c * lon
    # Deprojection
    # Major axis in in Lon direction
    lon_pa /= np.cos(inclination)
    # deprojected radius
    dep_angle = np.sqrt(lat_pa**2 + lon_pa**2)
    # deprojected angle
    angle_pa = np.arctan2(lon_pa, lat_pa)
    # Store results on class
    results = result_container()
    results.r = dep_angle
    results.theta = angle_pa
    results.pre_lat = lat
    results.pre_lon = lon
    results.lat = lat_pa
    results.lon = lon_pa
    return results


def mask_velocity(cube, v_map, v_width=1.0 * u.km / u.s):
    """
    Returns a mask with the pixels in the channel mask within v_width of the
     expected velocity map (v_map). Values of 1.0s and 0.0s

    :param v_width:
    :param cube: SpectralCube cube object to work on.
    :param v_map: Centroid velocity map matching the cube spatial shape.
    :return: Mask with shape the same as of the input cube,
      1=in the mask, 0=outside of the mask.
    """
    if np.shape(v_map) != cube.shape[1:]:
        raise ValueError(
            f"Centroid map shape {np.shape(v_map)} must match cube spatial shape {cube.shape[1:]}"
        )
    cube2 = cube.with_spectral_unit(u.km / u.s, velocity_convention="radio")
    vaxis = cube2.spectral_axis
    # Subtract in the centroid unit, exactly as Quantity subtraction does.
    # Retain Quantity's comparison rules for nonstandard inputs.
    if (
        type(v_map) is u.Quantity
        and type(v_width) is u.Quantity
        and vaxis.unit.is_equivalent(v_map.unit)
        and v_width.unit.is_equivalent(v_map.unit)
    ):
        vaxis = vaxis.to_value(v_map.unit)
        v_width = v_width.to_value(v_map.unit)
        v_map = v_map.value
    vmask = np.empty(cube2.shape, dtype=float)
    for ii, center in enumerate(vaxis):
        vmask[ii] = np.abs(v_map - center) < v_width
    return vmask


def average_profile(x, y, dx, dy=None, log=False, oversample=1.0):
    """
    Averaging function to create a radial profile.

    It returns the average of y in the range [x, x+dx], where the bin size are
    constant in linear space.
    If log=True, then the bin sizes are constant in log space, and the average is
    calculated in the range [log(x), log(x)+dx].

    Each bin includes its lower edge, and the final bin includes its upper edge.
    Empty bins return NaN for both mean and uncertainty.

    oversample = 1.
            This is the number to correct for the correlated number of pixesl within a beam.
            Default is 1.
            Normal usage should be (beamsize/pixelsize)**2

    returns: xbin, ybin, dxbin, dybin
    xbin : the middle of the bin
    ybin : the mean of the y values in the given bin
    dxbin : the width of the bin
    dybin : the uncertainty on the mean value calculation. This is the standard deviation of the points.

    """
    x, y = np.asarray(x), np.asarray(y)
    if not np.isfinite(dx) or dx <= 0:
        raise ValueError("Bin width must be finite and positive")
    if log and np.any(x <= 0):
        raise ValueError("Logarithmic bins require positive radii")
    if dy is not None:
        dy = np.asarray(dy)
        if np.any(~np.isfinite(dy) | (dy <= 0)):
            raise ValueError("Uncertainties must be finite and positive")
    xx = np.log(x) if log else x
    xmin, xmax = np.min(xx), np.max(xx)
    n_bin = max(1, int(np.ceil((xmax - xmin) / dx)))
    edges = xmin + np.arange(n_bin + 1) * dx
    indices = np.searchsorted(edges[1:-1], xx, side="right")
    xbin = edges[:-1] + dx * 0.5
    dxbin = np.full(n_bin, dx * 0.5)
    ybin = np.full(n_bin, np.nan)
    dybin = np.full(n_bin, np.nan)
    # Index the sample axes in C order, as boolean indexing does. Stable
    # sorting keeps floating-point reductions in their original order.
    grouped = (
        indices.ndim > 0
        and y.shape[: indices.ndim] == indices.shape
        and (dy is None or dy.shape[: indices.ndim] == indices.shape)
    )
    if grouped:
        order = np.argsort(indices, axis=None, kind="stable")
        boundaries = np.r_[0, np.cumsum(np.bincount(indices.ravel(), minlength=n_bin))]
    for i in range(n_bin):
        if grouped:
            members = order[boundaries[i] : boundaries[i + 1]]
            count = boundaries[i + 1] - boundaries[i]
            selected = np.unravel_index(members, indices.shape)
        else:
            selected = indices == i
            count = selected.sum()
        if not count:
            continue
        if dy is None:
            values = y[selected]
            ybin[i] = np.mean(values)
            dybin[i] = np.std(values) / np.sqrt(count / oversample)
        else:
            weights = 1.0 / dy[selected] ** 2
            ybin[i] = np.average(y[selected], weights=weights)
            dybin[i] = 1.0 / np.sqrt(np.sum(weights))
    if not log:
        return xbin, ybin, dxbin, dybin
    else:
        return np.exp(xbin), ybin, dxbin, dybin
