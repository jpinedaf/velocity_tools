"""Plot two families of streamlines in the x-y plane."""

import astropy.units as u
import matplotlib.pyplot as plt
import numpy as np
from astropy.constants import G

from velocity_tools import stream_lines

r0 = 1e4 * u.au
mass = 0.5 * u.Msun
omega = (np.sqrt(G * mass * 300 * u.au) / r0**2).decompose()

rc = stream_lines.r_cent(mass=mass, omega=omega, r0=r0)
r = np.arange(r0.to_value(u.au), rc.to_value(u.au), step=-10) * u.au

fig, ax = plt.subplots()
for theta0, color in [(30 * u.deg, "r"), (70 * u.deg, "b")]:
    theta = stream_lines.stream_line(r, mass=mass, theta0=theta0, omega=omega, r0=r0)
    dphi = stream_lines.get_dphi(theta, theta0=theta0)

    # Changing the initial azimuth rotates the same streamline about the z-axis.
    radius_xy = r * np.sin(theta)
    for phi0 in [0, 15, 30] * u.deg:
        phi = phi0 + dphi
        x = radius_xy * np.cos(phi)
        y = radius_xy * np.sin(phi)
        ax.plot(
            x.to_value(u.au), y.to_value(u.au), color=color, marker="o", markersize=3
        )

angles = np.linspace(0, 2 * np.pi, 100)
ax.plot(
    rc.to_value(u.au) * np.cos(angles), rc.to_value(u.au) * np.sin(angles), color="r"
)
ax.set_aspect("equal")
ax.set(xlabel="x (au)", ylabel="y (au)")
fig.tight_layout()
plt.show()
