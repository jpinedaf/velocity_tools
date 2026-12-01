"""Create velocity-selected cubes and moment maps for several velocity widths."""

import argparse
from pathlib import Path

import astropy.units as u
from astropy.io import fits
from spectral_cube import SpectralCube

from velocity_tools.coordinate_offsets import mask_velocity


def create_masked_products(
    cube_file: str,
    velocity_map_file: str,
    widths: list[float],
    output_directory: str = ".",
) -> None:
    """Write masks and moment maps for each width in km/s."""
    cube = SpectralCube.read(cube_file)
    velocity_map = fits.getdata(velocity_map_file) * u.km / u.s
    cube_header = fits.getheader(cube_file)
    output = Path(output_directory)
    output.mkdir(parents=True, exist_ok=True)

    for width_value in widths:
        width = width_value * u.km / u.s
        prefix = f"{Path(cube_file).stem}_mask_{width_value:g}kms"
        mask = mask_velocity(cube, velocity_map, v_width=width).astype(bool)
        masked_cube = cube.with_mask(mask)

        fits.writeto(
            output / f"{prefix}.fits",
            mask.astype(float),
            cube_header,
            overwrite=True,
        )
        masked_cube.moment(order=0).write(
            output / f"{prefix}_moment0.fits", overwrite=True
        )
        masked_cube.moment(order=1).write(
            output / f"{prefix}_moment1.fits", overwrite=True
        )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cube", help="Input FITS spectral cube")
    parser.add_argument("velocity_map", help="Centroid velocity FITS map in km/s")
    parser.add_argument(
        "--widths",
        type=float,
        nargs="+",
        default=[1.0, 2.0],
        help="Half-widths of the velocity masks in km/s (default: 1 2)",
    )
    parser.add_argument(
        "--output-directory",
        default=".",
        help="Directory for the masks and moment maps (default: current directory)",
    )
    args = parser.parse_args()

    create_masked_products(
        args.cube,
        args.velocity_map,
        args.widths,
        args.output_directory,
    )


if __name__ == "__main__":
    main()
