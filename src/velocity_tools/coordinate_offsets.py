import warnings

import astropy.units as u
import numpy as np
from astropy import wcs
from astropy.coordinates import SkyCoord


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
    celestial = wcs.WCS(header).celestial
    yy, xx = np.indices(celestial.array_shape)
    sky = celestial.pixel_to_world(xx, yy)
    offsets = sky.transform_to(center.skyoffset_frame())
    lon = offsets.lon
    lat = offsets.lat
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
    # Load Keplerian velocity model and give proper units
    vmask = np.zeros(cube2.shape)
    for ii in np.arange(0, vaxis.size):
        mask_i = np.abs(v_map - vaxis[ii]) < v_width
        vmask[ii, :, :] = mask_i
    return vmask.astype(float)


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
    for i in range(n_bin):
        mask = indices == i
        if not np.any(mask):
            continue
        if dy is None:
            ybin[i] = np.mean(y[mask])
            dybin[i] = np.std(y[mask]) / np.sqrt(mask.sum() / oversample)
        else:
            weights = 1.0 / dy[mask]**2
            ybin[i] = np.average(y[mask], weights=weights)
            dybin[i] = 1.0 / np.sqrt(np.sum(weights))
    if log == False:
        return xbin, ybin, dxbin, dybin
    else:
        return np.exp(xbin), ybin, dxbin, dybin
