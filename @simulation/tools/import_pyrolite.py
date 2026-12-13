"""Embed gdrift SLB_21_pyroliteCFMAS densities. Run with h5py, numpy and BurnMan 2.1.0."""
import hashlib
from pathlib import Path
import sys

import h5py
import numpy
from burnman.minerals import SLB_2022


def residual_crystals(table, density):
    """Expand the last resolved assemblage at each pressure with the same mineral equations."""
    components = {
        "Mg-Bridgmanite": SLB_2022.mgpv(),
        "Fe-Bridgmanite": SLB_2022.fepv(),
        "Al-Bridgmanite": SLB_2022.alpv(),
        "Ca-Perovskite": SLB_2022.capv(),
        "Periclase": SLB_2022.pe(),
        "Wüstite": SLB_2022.wu(),
    }
    # Above 4500 K crystals can only remain above 70 GPa with the adopted liquidus.
    start = 700
    if numpy.any(table["prop/interpolated_mask"][start:, -1]):
        raise ValueError("Missing high temperature assemblage")
    amounts = {name: values[start:, -1] for name, values in table["opti"].items()
               if values.ndim == 2 and numpy.any(values[start:, -1] > 0)}
    if amounts.keys() != components.keys():
        raise ValueError("Unrecognised endmember")
    result = []
    for index, pressure in enumerate(table["prop/Pressures"][start:]):
        volumes = []
        for temperature in range(4500, 5501, 50):
            volume = 0.
            for name, mineral in components.items():
                mineral.set_state(pressure, temperature)
                volume += amounts[name][index] * mineral.molar_volume
            volumes.append(volume)
        # Match the 4500 K datum exactly. The mass cancels in this ratio.
        result.append(density[start + index, -1] * volumes[0] / numpy.asarray(volumes[1:]))
    return numpy.asarray(result)


def import_pyrolite(source):
    digest = "f4207cf2e62f9998e9f759c8e103aea9cd3df5d833d551578137f906c7055d97"
    if hashlib.sha256(source.read_bytes()).hexdigest() != digest:
        raise ValueError("Unexpected gdrift input")
    with h5py.File(source, "r") as table:
        properties = table["prop"]
        numpy.testing.assert_array_equal(properties["Pressures"][:], numpy.arange(1401) * 1.e8)
        numpy.testing.assert_array_equal(properties["Temperatures"][:], 300 + 50 * numpy.arange(85))
        density = properties["rho"][:]
        # Synthetic rows in the source must stay clear of all interpolation
        # stencils where the adopted dry liquidus permits crystals.
        pressure, temperature = numpy.nonzero(properties["interpolated_mask"][:])
        upper = (pressure + 1) / 10.
        # In this pinned dataset the missing points end at 26.1 GPa.
        # Cover the stencil through the first Fiquet knot without
        # duplicating deeper curves that cannot affect the mask.
        if numpy.any(upper > 36.):
            raise ValueError("Recheck pressure coverage of interpolated points")
        liquidus = numpy.where(upper <= 22.5, 2014.497 + upper * (37.743 - .472 * upper),
                               numpy.interp(upper, [22.5, 36.], [2624.7645, 3850.]))
        if numpy.any(300. + (temperature - 1) * 50. <= liquidus):
            raise ValueError("Interpolated source point can influence crystals")
        crystals = residual_crystals(table, density)
        # Compare with constant 4500 K expansivity as a sensitivity check only.
        expansion = properties["alpha"][700:, -1][:, None]
        alternate = density[700:, -1, None] * numpy.exp(-expansion * numpy.arange(50, 1001, 50))
        print("Maximum relative density change", numpy.max(numpy.abs(alternate / crystals - 1.)))
        values = numpy.concatenate((density.ravel(), crystals.ravel()))
        if not numpy.all(numpy.isfinite(values) & (values > 0)):
            raise ValueError("Missing or invalid thermodynamic property")
        target = Path(__file__).resolve().parents[1] / "assets" / "SolidPyrolite.bin"
        target.write_bytes(values.astype("<f8").tobytes())


if __name__ == "__main__":
    import_pyrolite(Path(sys.argv[1]))
