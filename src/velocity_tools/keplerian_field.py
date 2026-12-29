import numpy as np
import astropy.units as u
from .coordinate_offsets import generate_offsets
from radio_beam import Beam
from astropy.wcs import WCS
from astropy.convolution import convolve
from skimage.morphology import erosion


class result_container:
    """Function to create class container"""

    pass


# @u.quantity_input
def convolve_Vlsr(V_lsr: np.ndarray, header, dilation: bool = False) -> np.ndarray:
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
    dilation : bool, optional
        If dilation is True, then mask all convolved data beyond
        one beam.
    """
    beam = Beam.from_fits_header(header)
    wcs = WCS(header)
    if wcs.has_celestial:
        sky = wcs.celestial
        # Projection-plane degrees per pixel in east, north order.
        matrix = sky.pixel_scale_matrix[[sky.wcs.lng, sky.wcs.lat]]
    else:
        # Beam-only headers can specify angular pixel scales without CTYPE.
        spatial = wcs.sub([1, 2])
        scales = [u.Unit(unit or "deg").to(u.deg) for unit in spatial.wcs.cunit]
        matrix = np.asarray(scales)[:, None] * spatial.pixel_scale_matrix

    pa = beam.pa.to_value(u.rad)
    axes = np.array([[np.sin(pa), np.cos(pa)], [np.cos(pa), -np.sin(pa)]])
    widths = u.Quantity([beam.major, beam.minor]).to_value(u.deg)
    # Columns span one FWHM along each beam axis in pixel coordinates.
    pixel_axes = np.linalg.solve(matrix, axes * widths)
    sigma = np.linalg.norm(pixel_axes, axis=1) / np.sqrt(8 * np.log(2))
    nx, ny = np.ceil(5 * sigma).astype(int)
    y, x = np.mgrid[-ny : ny + 1, -nx : nx + 1]
    major, minor = np.linalg.inv(pixel_axes) @ np.array([x.ravel(), y.ravel()])
    radius_sq = (major**2 + minor**2).reshape(x.shape)
    kernel = np.exp(-4 * np.log(2) * radius_sq)
    result = convolve(V_lsr, kernel, boundary="fill", fill_value=np.nan)
    if dilation:
        footprint = radius_sq < 0.25
        rows, cols = np.nonzero(footprint)
        footprint = footprint[rows.min() : rows.max() + 1, cols.min() : cols.max() + 1]
        result[erosion(np.isnan(V_lsr), footprint)] = np.nan
    return result


@u.quantity_input  # (R_out=u.au, Mstar=u.Msun, Vc=u.km/u.s, inclination)
def keplerian_field(
    radius_2d: u.au,
    Pangle_2d: u.deg,
    Mstar: u.Msun = 1 * u.Msun,
    inclination: u.deg = 30 * u.deg,
    R_out: u.au = 300 * u.au,
) -> u.km / u.s:
    """
    Keplerian velocity field, for a star of mass=Mstar, inclination angle with
    respect of the sky of inclination.
    The position in the disk is described in polar coordinates, radius and angle.
    The outer disk radius is Rout.
    It makes full use of astropy.units.

    param :
    radius : radius in distance units (e.g. u.au or u.pc)
    angle : position angle with respect to major axis

    Mstar : central stellar mass (e.g. u.Msun)
    Vlsr : velocity of the star (u.km/u.s)
    inclination : with units (e.g u.deg or u.rad)
    R_out : Maximum radius of the disk. Position outside this radius are blanked
    """
    Kep_velo = (
        29.78
        * np.sqrt(Mstar / u.Msun / (radius_2d / u.au))
        * np.abs(np.sin(inclination))
        * np.cos(Pangle_2d)
        * u.km
        / u.s
    )
    Kep_velo[radius_2d > R_out] = np.nan

    return Kep_velo


@u.quantity_input
def generate_Vlsr(
    header,
    ra0: u.deg,
    dec0: u.deg,
    frame: str = "fk5",
    PA_Angle: u.deg = 142.0 * u.deg,
    inclination: u.deg = 42.0 * u.deg,
    distance: u.pc = 110.0 * u.pc,
    R_out: u.au = 300.0 * u.au,
    Mstar: u.Msun = 2.2 * u.Msun,
    Vc: u.km / u.s = 5.2 * u.km / u.s,
) -> result_container:
    """
    Keplerian velocity field, for a star of mass=Mstar, inclination angle with
    respect of the sky of inclination.
    The position in the disk is described in polar coordinates, radius and angle.
    The central velocity of the star is Vlsr,
    and the maximum outer disk radius is Rout
    It makes full use of astropy.units.

    param :
    radius : radius in distance units (e.g. u.au or u.pc)
    angle : position angle with respect to major axis

    Mstar : central stellar mass (e.g. u.Msun)
    Vlsr : velocity of the star (u.km/u.s)
    inclination : with units (e.g u.deg or u.rad)
    R_out : Maximum radius of the disk. Position outside this radius are blanked
    """
    #
    results = generate_offsets(
        header, ra0, dec0, frame=frame, pa_angle=PA_Angle, inclination=inclination
    )
    # center = SkyCoord(ra0, dec0, frame='fk5')
    # Load WCS
    # w = wcs.WCS(header)
    # Create xy array and then coordinates
    # x = np.arange(header['naxis1'])
    # y = np.arange(header['naxis2'])
    #
    # epsilon will be determined as the pixel size
    epsilon = (np.abs(header["cdelt1"]) * u.deg).to(
        "", equivalencies=u.dimensionless_angles()
    ) * distance.to(u.au)
    # xx, yy = np.meshgrid(x, y)
    # world = w.wcs_pix2world(xx.flatten(), yy.flatten(), 0)

    # radec = SkyCoord(world[0]*u.deg, world[1]*u.deg, frame='fk5')
    # radec_off = radec.transform_to(center.skyoffset_frame())
    #
    # Ra = Lon, Dec = Lat
    #
    # lon = radec_off[:].lon
    # lat = radec_off[:].lat
    # lon.shape = xx.shape
    # lat.shape = xx.shape
    # This plots the offset in x and y
    # This is all good now
    # c, s = np.cos(PA_Angle), np.sin(PA_Angle)
    # Rotate the axes
    # Ra = Lon, Dec = Lat
    # lat_PA = c*lat + s*lon
    # lon_PA = -s*lat + c*lon
    # Deprojection
    # Major axis in in RA direction
    # lon_PA /= np.cos(inclination)
    # dep_angle = np.sqrt(lat_PA**2 + lon_PA**2)
    # angle_PA = np.arctan2(lon_PA, lat_PA)
    #
    # dep_angle
    angle_PA = results.theta
    dep_radius = np.clip(
        results.r.to("", equivalencies=u.dimensionless_angles()) * distance.to(u.au),
        epsilon.to(u.au),
        None,
    )
    Kep_velo = keplerian_field(
        dep_radius, angle_PA, Mstar=Mstar, inclination=inclination, R_out=R_out
    )
    # Kep_velo = 29.78 * np.sqrt(Mstar/u.Msun / (dep_radius/u.au)) \
    #            * np.abs(np.sin(inclination)) * np.cos(angle_PA)*u.km/u.s
    Kep_velo += Vc
    # Kep_velo[dep_radius > R_out] = np.nan
    #
    # if do_plot:
    #     # Plot
    #     axes_extent = [(results.pre_lon.to(u.arcsec).value).max(),
    #                    (results.pre_lon.to(u.arcsec).value).min(),
    #                    (results.pre_lat.to(u.arcsec).value).min(),
    #                    (results.pre_lat.to(u.arcsec).value).max()]
    #     plt.ion()
    #     plt.figure(figsize=(12, 6))
    #     plt.subplot(1, 2, 1)
    #     plt.imshow(dep_radius.value, origin='lower', interpolation='none',
    #                extent=axes_extent)
    #     dx_line = (results.pre_lat.to(u.arcsec).value).max() * 0.2
    #     dv_disk = (np.nanmax(np.abs(Kep_velo - Vc))).value
    #     plt.contour(dep_radius.value,
    #                 np.linspace(np.nanmin(dep_radius.value),
    #                             np.nanmax(dep_radius.value), num=10),
    #                 colors='k', extent=axes_extent)
    #     plt.plot([0.0, dx_line*np.sin(PA_Angle)],
    #              [0.0, dx_line*np.cos(PA_Angle)], color='gray')
    #     plt.plot([0.0, dx_line*np.sin(PA_Angle+90.*u.deg)],
    #              [0.0, dx_line*np.cos(PA_Angle+90.*u.deg)], color='red')
    #     plt.title('Deprojected radius, $r_{PA,i}$')
    #     #
    #     plt.subplot(1, 2, 2)
    #     plt.imshow(Kep_velo.value, origin='lower', cmap='RdYlBu_r',
    #                interpolation='none', extent=axes_extent)
    #     plt.contour(Kep_velo.value,
    #                 np.linspace(Vc.value - dv_disk,
    #                             Vc.value + dv_disk,
    #                             #np.nanmin(Kep_velo.value),
    #                             #np.nanmax(Kep_velo.value),
    #                             num=10),
    #                 colors='k', extent=axes_extent)
    #     plt.title('Projected $V_{Kep}$')
    # Store results on class
    # results = result_container()
    results.r = dep_radius
    # results.theta = angle_PA
    results.v = Kep_velo
    # results.lat = lat_PA
    # results.lon = lon_PA
    return results
