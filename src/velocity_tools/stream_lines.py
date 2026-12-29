from dataclasses import dataclass

import astropy.units as u
import numpy as np
from astropy.constants import G

#
# Implementation of stream lines using the prescription from
# Mendoza et al. (2009)  doi:10.1111/j.1365-2966.2008.14210.x
#


def v_k(radius, mass=0.5 * u.Msun):
    """
    Velocity term that is repeated in all velocity component.
    It corresponds to v_k in Mendoza+(2009)
    """
    return np.sqrt(G * mass / radius).to(u.km / u.s)


def r_cent(mass=0.5 * u.Msun, omega=1e-14 / u.s, r0=1e4 * u.au):
    """
    Centrifugal radius or disk radius in the Ulrich (1976)'s model.
    r_u in Mendoza's nomenclature.

    :param mass: Central mass for the protostar
    :param omega: Angular speed at the r0 radius
    :param r0: Initial radius of the streamline
    :return:
    """
    return (r0**4 * omega**2 / (G * mass)).to(u.au)


def theta_abs(theta, r_to_rc=0.1, theta0=np.radians(30), ecc=1.0, orb_ang=90 * u.deg):
    """
    function to determine theta numerically by finding the root of a function
    This is equation (9) in Mendoza+(2009)

    :param theta: angle in radians
    :param r_to_rc: radius in units of the centrifugal radius
    :param theta0: Initial angle of the streamline
    :param ecc: eccentricity of the orbit (equation 6)
    :param orb_ang: angle in the orbital motion (equation 7)
    :return: returns the difference between the radius and the predicted one,
           a value of 0 corresponds to a proper streamline
    """
    cos_ratio = np.cos(theta) / np.cos(theta0)
    if cos_ratio > 1.0:
        print(
            "theta0={0}, theta_try={1} --> bad arccos calculation".format(theta0, theta)
        )
        return np.nan
    xi = np.arccos(cos_ratio) + orb_ang.to(u.rad).value
    geom = np.sin(theta0) ** 2 / (1 - ecc * np.cos(xi))
    return np.abs(r_to_rc - geom)


def get_dphi(theta, theta0=np.radians(30)):
    """
    Get the azimuthal displacement in radians. Launch gives zero, and
    angles outside the orbital geometry give NaN.

    :param theta: radians
    :param theta0: radians

    :return difference in Phi angle, in radians
    """
    at_launch = theta == theta0
    # Avoid the 0/0 polar launch and preserve the original angle return type.
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.tan(theta0) / np.where(at_launch, 1.0, np.tan(theta))
    ratio = np.where(at_launch, 1.0, ratio)
    # Roundoff in a reconstructed polar angle can move the tangent ratio
    # about 1e-13 outside [-1, 1] at a one-degree launch.
    bounded = np.where(np.abs(ratio) <= 1 + 1e-12, np.clip(ratio, -1, 1), np.nan)
    return np.arccos(bounded)


@dataclass
class _InfallOrbit:
    """Conic in its orbital plane, with phase measured from launch."""

    launch: float  # au
    h: float  # au km/s
    gm: float  # au (km/s)^2
    inward: float  # km/s

    @classmethod
    def from_launch(cls, mass, r0, theta0, omega, v_r0):
        launch = r0.to_value(u.au)
        h = (r0**2 * omega * np.sin(theta0)).to_value(u.au * u.km / u.s)
        gm = (G * mass).to_value(u.au * (u.km / u.s) ** 2)
        return cls(launch, h, gm, abs(v_r0.to_value(u.km / u.s)))

    @property
    def p(self):
        return self.h**2 / self.gm

    @property
    def coefficients(self):
        # p/r = 1 - A cos(phase) + B sin(phase).
        return 1 - self.p / self.launch, self.inward * self.h / self.gm

    @property
    def endpoint(self):
        a, b = self.coefficients
        # The inward branch ends at the midplane or an earlier periapsis.
        if a < 0:
            return self.p / (1 + np.hypot(a, b))
        return self.p / (1 + b)

    def phase(self, radius):
        a, b = self.coefficients
        eccentricity = np.hypot(a, b)
        valid = (radius >= self.endpoint) & (radius <= self.launch) & (radius > 0)
        if eccentricity == 0 or self.h == 0:
            return np.where(valid, 0.0, np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            # Solve the conic for tan(phase/2). Referencing launch avoids
            # subtracting nearly equal arccos values close to the start.
            delta = (self.p / radius) * ((self.launch - radius) / self.launch)
            discriminant = b**2 + delta * (2 * a - delta)
            phase = 2 * np.arctan2(delta, b + np.sqrt(np.maximum(discriminant, 0)))
            residual = 2 * a * np.sin(phase / 2) ** 2 + b * np.sin(phase) - delta
        return np.where(
            valid & (np.abs(residual) <= 64 * np.finfo(float).eps * (1 + eccentricity)),
            phase,
            np.nan,
        )

    def speeds(self, phase, radius):
        if self.h == 0:
            radial = -np.sqrt(
                self.inward**2 + 2 * self.gm * (1 / radius - 1 / self.launch)
            )
        else:
            a, b = self.coefficients
            radial = -(a * np.sin(phase) + b * np.cos(phase)) * self.gm / self.h
        return radial * u.km / u.s, self.h / radius * u.km / u.s


def stream_line(
    r,
    mass=0.5 * u.Msun,
    r0=1e4 * u.au,
    theta0=30 * u.deg,
    omega=1e-14 / u.s,
    v_r0=0 * u.km / u.s,
):
    """Return polar angles on the inward branch, with NaN outside its bounds."""
    orbit = _InfallOrbit.from_launch(mass, r0, theta0, omega, v_r0)
    phase = orbit.phase(r.to_value(u.au))
    theta = np.arccos(np.cos(theta0).value * np.cos(phase))
    return (
        np.where(r.to_value(u.au) == orbit.launch, theta0.to_value(u.rad), theta)
        * u.rad
    )


def stream_line_vel(
    r,
    theta,
    mass=0.5 * u.Msun,
    r0=1e4 * u.au,
    theta0=30 * u.deg,
    omega=1e-14 / u.s,
    v_r0=0 * u.km / u.s,
):
    """Return radial, polar and azimuthal speeds along the inward branch."""
    orbit = _InfallOrbit.from_launch(mass, r0, theta0, omega, v_r0)
    radius = r.to_value(u.au)
    phase = orbit.phase(radius)
    radial, tangent = orbit.speeds(phase, radius)
    if orbit.h == 0:
        return radial, tangent, tangent
    return (
        radial,
        tangent * np.cos(theta0) * np.sin(phase) / np.sin(theta),
        tangent * np.sin(theta0) / np.sin(theta),
    )


def rotate_xyz(x, y, z, inc=30 * u.deg, pa=30 * u.deg):
    """
    Rotate on inclination and PA
    x-axis and y-axis are on the plane on the sky,
    z-axis is the

    Rotation around x is inclination angle
    Rotation around y is PA angle

    Using example matrices as described in:
    https://en.wikipedia.org/wiki/3D_projection

    :param x: cartesian x-coordinate, in the direction of decreasing RA
    :param y: cartesian y-coordinate, in the direction away of the observer
    :param z: cartesian z-coordinate, in the direction of increasing Dec.
    :param inc: Inclination angle. 0=no change
    :param pa: Change the PA angle. Measured from North due East.
    :return: new x, y, and z-coordinates as observed on the sky, with the
    same units as the input ones.

    """
    xyz = np.column_stack((x, y, z))
    rot_inc = np.array(
        [[1, 0, 0], [0, np.cos(inc), np.sin(inc)], [0, -np.sin(inc), np.cos(inc)]]
    )
    rot_pa = np.array(
        [[np.cos(pa), 0, -np.sin(pa)], [0, 1, 0], [np.sin(pa), 0, np.cos(pa)]]
    )
    xyz_new = rot_pa.dot(rot_inc.dot(xyz.T))
    return xyz_new[0], xyz_new[1], xyz_new[2]


@u.quantity_input
def xyz_stream(
    mass=0.5 * u.Msun,
    r0=1e4 * u.au,
    theta0=30 * u.deg,
    phi0=15 * u.deg,
    omega=1e-14 / u.s,
    v_r0=0 * u.km / u.s,
    inc=0 * u.deg,
    pa=0 * u.deg,
    rmin=None,
    deltar=1 * u.au,
):
    """
    it gets xyz coordinates and velocities for a stream line.
    They are also rotated in PA and inclination along the line of sight.
    The final sample is the orbital endpoint or rmin, whichever is reached first.

    Spherical into cartesian transformation is done for position and velocity
    using:
    https://en.wikipedia.org/wiki/Vector_fields_in_cylindrical_and_spherical_coordinates

    :param mass: Central mass
    :param r0: Initial radius of streamline
    :param theta0: Initial polar angle of streamline
    :param phi0: Initial azimuthal angle of streamline
    :param omega: Angular rotation. (defined positive)
    :param v_r0: Initial radial velocity of the streamline
    :param inc: inclination with respect of line-of-sight, inc=0 is an edge-on-disk
    :param pa: Position angle of the rotation axis, measured due East from North. This is usually estimated from the outflow PA, or the disk PA-90deg.
    :param rmin: inclusive inner radius; a radial orbit requires a positive limit
    :param deltar: spacing between two consecutive radii in the sampling of the streamer (length quantity)
    :return:
    """
    orbit = _InfallOrbit.from_launch(mass, r0, theta0, omega, v_r0)
    step = deltar.to_value(u.au)
    if not np.isfinite(step) or step <= 0:
        raise ValueError("deltar must be finite and positive")
    stop = orbit.endpoint
    if rmin is not None:
        stop = max(stop, rmin.to_value(u.au))
    if stop == 0:
        raise ValueError(
            "A radial orbit requires a positive rmin at the central singularity"
        )
    if stop > orbit.launch:
        radii = np.empty(0)
    else:
        count = int(np.ceil((orbit.launch - stop) / step))
        radii = orbit.launch - step * np.arange(count)
        keep = (radii == orbit.launch) | (radii > stop + 4 * np.spacing(orbit.launch))
        radii = np.append(radii[keep], stop)
    phase = orbit.phase(radii)
    radial, tangent = orbit.speeds(phase, radii)
    # The launch radius and azimuthal direction span the orbital plane.
    launch_hat = np.array(
        [np.sin(theta0) * np.cos(phi0), np.sin(theta0) * np.sin(phi0), np.cos(theta0)]
    )
    azimuth_hat = np.array([-np.sin(phi0), np.cos(phi0), 0.0])
    radial_hat = launch_hat[:, None] * np.cos(phase) + azimuth_hat[:, None] * np.sin(
        phase
    )
    tangent_hat = azimuth_hat[:, None] * np.cos(phase) - launch_hat[:, None] * np.sin(
        phase
    )
    position = radial_hat * (radii * u.au)
    velocity = radial_hat * radial + tangent_hat * tangent
    return rotate_xyz(*position, inc=inc, pa=pa), rotate_xyz(*velocity, inc=inc, pa=pa)
