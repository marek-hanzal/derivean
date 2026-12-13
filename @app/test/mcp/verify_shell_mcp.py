"""Follow a partially molten column into a cold shell and check both mechanical maps."""

from pathlib import Path
import sys

from mcp_client import connected, discover, game_process
from verify_local_socket import read_frame
from verify_planet_material_mcp import COOLING_DEPTH_METERS, RADIUS_METERS, SILICATE_CUTS_METERS
from verify_silicate_strength import DISCONNECTION_MELT_FRACTION, INTACT_SHEAR_MODULUS_PASCALS
from verify_surface_mcp import read_column

CELL_INDEX = 2270
SECONDS_PER_YEAR = 31_557_600


def cold_column(client, state, index):
    # Both sites rise above the reference sphere. Pressure is zero at depth
    # zero and up to the actual top of the rock. Below that, this fully
    # solid stock retains more stress as the local solidus rises inward.
    cut = SILICATE_CUTS_METERS[-1]
    top = read_column(client, state, index, 0)["volume"]
    below = read_column(client, state, index, cut + 0.125)["volume"]
    assert top["surfaceHeightMeters"] > 0 and top["hydrostatics"]["pressurePascals"] == 0
    assert top["materialProfile"]["silicate"]["meltMassFraction"] == 0
    assert below["materialProfile"]["silicate"]["meltMassFraction"] > DISCONNECTION_MELT_FRACTION
    fraction = top["silicateStrength"]["retainedShearModulusPascals"] / INTACT_SHEAR_MODULUS_PASCALS
    assert 0 < fraction < 1
    # Bound the integral by left and right sums using independent point
    # queries. The last interval ends at the lower face of this stock.
    # Its normalized modulus cannot exceed one.
    intervals = 16
    spacing = cut / intervals
    samples = [fraction]
    for part in range(1, intervals):
        volume = read_column(client, state, index, part * spacing)["volume"]
        response = volume["silicateStrength"]
        assert response["shearModulusPascals"] == INTACT_SHEAR_MODULUS_PASCALS
        samples.append(response["retainedShearModulusPascals"] / INTACT_SHEAR_MODULUS_PASCALS)
    assert all(left < right for left, right in zip(samples, samples[1:]))
    above = fraction * top["surfaceHeightMeters"]
    lower = above + spacing * sum(samples)
    upper = above + spacing * (sum(samples[1:]) + 1)
    actual = top["shellThicknessMeters"]
    assert lower < actual < upper, (index, "expected depth-integrated support between", lower, upper, "got", actual, "m")
    assert below["shellThicknessMeters"] == top["shellThicknessMeters"]
    return top


def verify_shell_cooling(client, step):
    # At 60 years the same surface stock straddles the assumed connectivity
    # threshold because pressure shifts its melting interval with depth.
    warm = step(60 * SECONDS_PER_YEAR)
    assert warm["seed"] == "42" and warm["elapsedClock"] == {"epochSeconds": 60 * SECONDS_PER_YEAR, "localSeconds": 0}
    shallow = read_column(client, warm, CELL_INDEX, 750)["volume"]
    partial = read_column(client, warm, CELL_INDEX, COOLING_DEPTH_METERS)["volume"]
    upper, lower = (volume["materialProfile"] for volume in (shallow, partial))
    assert upper["portions"] == lower["portions"]
    upper_melt, lower_melt = (profile["silicate"]["meltMassFraction"] for profile in (upper, lower))
    assert 0 < lower_melt < DISCONNECTION_MELT_FRACTION < upper_melt < 1, (upper_melt, lower_melt)
    assert shallow["silicateStrength"]["shearModulusPascals"] == 0
    assert 0 < partial["silicateStrength"]["shearModulusPascals"] < INTACT_SHEAR_MODULUS_PASCALS
    assert shallow["shellThicknessMeters"] == partial["shellThicknessMeters"] == 0

    cold = step(940 * SECONDS_PER_YEAR)
    assert cold["elapsedClock"] == {"epochSeconds": 1_000 * SECONDS_PER_YEAR, "localSeconds": 0}
    solid = read_column(client, cold, CELL_INDEX, COOLING_DEPTH_METERS)["volume"]
    assert solid["hydrostatics"] == partial["hydrostatics"]
    thermal = solid["materialProfile"]["silicate"]
    assert thermal["temperatureKelvin"] < lower["silicate"]["temperatureKelvin"] and thermal["meltMassFraction"] == 0
    for field in ("dynamicViscosityPascalSeconds", "retainedShearModulusPascals", "retainedShearStrengthPascals"):
        before, after = (volume["silicateStrength"][field] for volume in (partial, solid))
        assert before < after, (CELL_INDEX, COOLING_DEPTH_METERS, field, before, after)
    top = cold_column(client, cold, CELL_INDEX)
    other = cold_column(client, cold, 7811)
    assert top["shellThicknessMeters"] == solid["shellThicknessMeters"] > other["shellThicknessMeters"]
    temperatures = [sample["materialProfile"]["silicate"]["temperatureKelvin"] for sample in (top, other)]
    assert temperatures[0] < temperatures[1], (CELL_INDEX, 7811, temperatures, "K")
    first, second = top["silicateStrength"], other["silicateStrength"]
    assert first["shearStrengthPascals"] == second["shearStrengthPascals"]
    assert first["retainedShearStrengthPascals"] > second["retainedShearStrengthPascals"]
    print(f"Seed {cold['seed']}, cell {CELL_INDEX}, depth {COOLING_DEPTH_METERS} m, "
          f"{lower['silicate']['temperatureKelvin']:.2f} to {thermal['temperatureKelvin']:.2f} K, "
          f"connected shell 0 to {solid['shellThicknessMeters']:.3f} m")
    return cold


def verify_shell_views(client, state, directory):
    """The selected ray keeps its column reading even inside the central block and above the surface."""
    def frame(projection, layer, depth):
        settings = dict(projection=projection, layer=layer, depthMeters=depth, grid=False, hudVisible=False)
        view = client.call("game_set_view", dict(settings, probeCellIndex=CELL_INDEX))
        assert view == settings, (view, settings)
        image, data = read_frame(client, directory, view)
        selected = client.call("game_get_state")
        assert selected["view"] == view
        for field in ("worldRunIdentifier", "snapshotRevision", "elapsedClock"):
            assert selected[field] == image[field] == state[field], (field, selected[field], image[field], state[field])
        probe = selected["probedCell"]
        assert probe["gridCellIndex"] == CELL_INDEX
        cell = read_column(client, state, CELL_INDEX, depth, probe=probe)
        return cell["volume"], data

    try:
        for projection in ("flat", "globe"):
            rock, shallow = frame(projection, "shear-strength", 750)
            melt, deep = frame(projection, "shear-strength", 110_000)
            assert rock["silicateStrength"]["retainedShearStrengthPascals"] > 0
            assert melt["silicateStrength"]["retainedShearStrengthPascals"] == 0
            assert shallow != deep, (projection, "unchanged shear map across a strength contrast")
            empty, above = frame(projection, "shell-thickness", -COOLING_DEPTH_METERS)
            metal, center = frame(projection, "shell-thickness", RADIUS_METERS)
            assert empty["materialProfile"]["state"] == "empty"
            assert metal["materialProfile"]["portions"][0]["material"] == "metal"
            assert above == center, (projection, "column map changed with slice depth")
            assert above not in (shallow, deep), (projection, "indistinguishable mechanical maps")
            thicknesses = [volume["shellThicknessMeters"] for volume in (rock, melt, empty, metal)]
            assert len(set(thicknesses)) == 1 and thicknesses[0] > 0, (projection, thicknesses, "m")
    finally:
        client.call("game_set_view", dict(state["view"], probeCellIndex=None))
    restored = client.call("game_get_state")
    for field in ("view", "probedCell", "worldRunIdentifier", "snapshotRevision", "elapsedClock"):
        assert restored[field] == state[field], field


if __name__ == "__main__":
    with game_process(Path(sys.argv[1]).resolve(), "--generation-inspector", "--seed", "42") as (_, endpoint):
        with connected(endpoint) as client:
            discover(client)
            verify_shell_views(client, verify_shell_cooling(client, client.step), endpoint.parent)
