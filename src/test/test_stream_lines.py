import astropy.units as u
import numpy as np
from astropy.constants import G
from scipy.integrate import solve_ivp
import pytest

from velocity_tools import stream_lines as sl

MASS = 3.2 * u.Msun
R0 = 9000 * u.au
PHI0 = 365 * u.deg
OMEGA = 4e-13 / u.s
V_R0 = 0 * u.km / u.s
INC = -43 * u.deg
PA = 130 * u.deg
RMIN = 5500 * u.au


def _velocity_tools_streamline(theta0):
    (x, y, z), (vx, vy, vz) = sl.xyz_stream(
        mass=MASS,
        r0=R0,
        theta0=theta0,
        phi0=PHI0,
        omega=OMEGA,
        v_r0=V_R0,
        inc=INC,
        pa=PA,
        rmin=RMIN,
    )
    position = np.column_stack([x.to_value(u.au), y.to_value(u.au), z.to_value(u.au)])
    velocity = np.column_stack(
        [vx.to_value(u.km / u.s), vy.to_value(u.km / u.s), vz.to_value(u.km / u.s)]
    )
    return position, velocity


def _integrated_streamline(theta0):
    theta = theta0.to_value(u.rad)
    phi = PHI0.to_value(u.rad)
    radial_hat = np.array(
        [np.sin(theta) * np.cos(phi), np.sin(theta) * np.sin(phi), np.cos(theta)]
    )
    phi_hat = np.array([-np.sin(phi), np.cos(phi), 0.0])
    v_phi = (OMEGA * R0 * np.sin(theta0)).to_value(u.km / u.s)
    au_km = (1 * u.au).to_value(u.km)
    gm = (G * MASS).to_value(u.km**3 / u.s**2)

    state0 = np.concatenate([R0.to_value(u.km) * radial_hat, v_phi * phi_hat])

    def acceleration(_time, state):
        radius = np.linalg.norm(state[:3])
        return np.concatenate([state[3:], -gm * state[:3] / radius**3])

    def reached_rmin(_time, state):
        return np.linalg.norm(state[:3]) - RMIN.to_value(u.km)

    reached_rmin.terminal = True

    solution = solve_ivp(
        acceleration,
        (0, 1e14),
        state0,
        method="DOP853",
        rtol=1e-11,
        atol=1e-6,
        events=reached_rmin,
        dense_output=True,
    )
    state = solution.sol(np.linspace(0, solution.t[-1], 4000))
    position = np.column_stack(
        sl.rotate_xyz(
            state[0] / au_km,
            state[1] / au_km,
            state[2] / au_km,
            inc=INC,
            pa=PA,
        )
    )
    velocity = np.column_stack(
        sl.rotate_xyz(state[3], state[4], state[5], inc=INC, pa=PA)
    )
    return position, velocity


def test_streamline_at_zero_initial_radial_velocity():
    # Parameters from example_stream.py can round cos(orb_ang) slightly above 1.
    mass = 0.5 * u.Msun
    r0 = 1e4 * u.au
    omega = (np.sqrt(G * mass * 300 * u.au) / r0**2).decompose()
    params = dict(mass=mass, r0=r0, omega=omega, theta0=30 * u.deg)
    r = [10000, 9990, 5000, 1000, 310] * u.au
    with np.errstate(invalid="raise"):
        theta = sl.stream_line(r, **params)
        v_r, v_theta, v_phi = sl.stream_line_vel(r, theta, **params)

    assert np.all(np.isfinite([v_r.value, v_theta.value, v_phi.value]))
    np.testing.assert_allclose(v_r[0].to_value(u.km / u.s), 0, atol=1e-7)
    # Integrating the orbit to 310 au gives a polar angle of 48.58837 degrees.
    np.testing.assert_allclose(theta[-1].to_value(u.deg), 48.58837, atol=1e-3)


@pytest.mark.parametrize("theta0", [30 * u.deg, 130 * u.deg])
def test_streamline_matches_numerical_integration(theta0):
    velocity_tools_position, velocity_tools_velocity = _velocity_tools_streamline(
        theta0
    )
    integrated_position, integrated_velocity = _integrated_streamline(theta0)

    nearest = np.argmin(
        np.linalg.norm(
            integrated_position[:, None, :] - velocity_tools_position[None, :, :],
            axis=2,
        ),
        axis=0,
    )

    np.testing.assert_allclose(
        velocity_tools_position,
        integrated_position[nearest],
        atol=2.0,
        rtol=0,
    )
    np.testing.assert_allclose(
        velocity_tools_velocity,
        integrated_velocity[nearest],
        atol=0.02,
        rtol=0,
    )


@pytest.mark.parametrize("latitude", [30, 130])
def test_midplane_against_newtonian_orbit(latitude):
    theta = latitude * u.deg
    inward = 0.1 * u.km / u.s
    position, velocity = sl.xyz_stream(
        mass=MASS,
        r0=R0,
        theta0=theta,
        phi0=0 * u.deg,
        omega=OMEGA,
        v_r0=inward,
        deltar=25 * u.au,
    )
    position = u.Quantity(position).to_value(u.km).T
    velocity = u.Quantity(velocity).to_value(u.km / u.s).T
    launch = np.array([np.sin(theta), 0.0, np.cos(theta)])
    azimuthal = (OMEGA * R0 * np.sin(theta)).to_value(u.km / u.s)
    initial = np.r_[
        R0.to_value(u.km) * launch, -inward.value * launch + [0, azimuthal, 0]
    ]
    gm = (G * MASS).to_value(u.km**3 / u.s**2)

    def motion(t, state):
        return np.r_[state[3:], -gm * state[:3] / np.linalg.norm(state[:3]) ** 3]

    def midplane(t, state):
        return state[2]

    midplane.terminal = True
    targets = np.linalg.norm(position[-5:-1], axis=1)

    def crossing(radius):
        return lambda t, state: np.linalg.norm(state[:3]) - radius

    solution = solve_ivp(
        motion,
        (0, 1e14),
        initial,
        events=[crossing(r) for r in targets] + [midplane],
        method="DOP853",
        rtol=1e-12,
        atol=1e-8,
    )
    reference = np.array([events[0] for events in solution.y_events])
    for samples, truth in [(position, reference[:, :3]), (velocity, reference[:, 3:])]:
        relative = np.linalg.norm(samples[-5:] - truth, axis=1) / np.linalg.norm(
            truth, axis=1
        )
        assert np.all(relative <= 1e-5)


def test_sampling_units_and_limits():
    step = 73 * u.au
    kwargs = dict(r0=R0, rmin=R0 - 150 * u.au)
    pos, vel = sl.xyz_stream(**kwargs, deltar=step)
    other = sl.xyz_stream(**kwargs, deltar=step.to(u.km))
    for group, equivalent in zip((pos, vel), other):
        np.testing.assert_allclose(
            u.Quantity(group).value, u.Quantity(equivalent).value
        )
    np.testing.assert_allclose(
        np.linalg.norm(u.Quantity(pos).value, axis=0), [9000, 8927, 8854, 8850]
    )
    for group, unit in zip(sl.xyz_stream(rmin=2 * R0), (u.au, u.km / u.s)):
        assert len(group) == 3
        assert all(q.shape == (0,) and q.unit.is_equivalent(unit) for q in group)
    for invalid in [0, -1, np.nan, np.inf]:
        with pytest.raises(ValueError, match="deltar"):
            sl.xyz_stream(deltar=invalid * u.au)


def test_periapsis_before_midplane():
    # A tangential launch above circular speed with inward radial motion
    # reaches periapsis while still above the disk.
    omega = 2 * np.sqrt(G * MASS / R0**3).to(1 / u.s)
    theta0 = 60 * u.deg
    inward = 0.3 * u.km / u.s
    kwargs = dict(mass=MASS, r0=R0, omega=omega, theta0=theta0, v_r0=inward)
    position, velocity = sl.xyz_stream(**kwargs, deltar=50 * u.au)
    last = u.Quantity(position)[:, -1]
    speed = u.Quantity(velocity)[:, -1]
    assert last[2] > 0 * u.au
    assert (
        abs(np.dot(last, speed) / (np.linalg.norm(last) * np.linalg.norm(speed))) < 1e-7
    )
    radius = np.linalg.norm(last)
    angles = sl.stream_line([1, 0.999] * radius, **kwargs)
    assert np.isnan(angles[1])


@pytest.mark.parametrize("degrees", [1, 179])
def test_launch_azimuth(degrees):
    launch = degrees * u.deg
    theta = sl.stream_line([10000.0, 9999.99] * u.au, theta0=launch)
    azimuth = sl.get_dphi(theta, theta0=launch).to_value(u.rad)
    assert azimuth[0] == 0
    assert np.isfinite(azimuth[1]) and azimuth[1] > 0
    # Exercise callers that supply a polar angle reconstructed independently.
    reconstructed = np.arccos(np.cos(launch))
    assert sl.get_dphi(reconstructed, theta0=launch).to_value(u.rad) == 0
    outside = (0.99 if degrees == 1 else 179.01) * u.deg
    assert np.isnan(sl.get_dphi(outside, theta0=launch))
