"""Check paused manual ticks and confirmed snapshot identity on a private game instance."""

import math
import sys

from mcp_client import discover, open_game
from verify_material_transfer_mcp import verify_advected_fraction


def verify_mantle_balance(state, previous):
    current, old = state["magmaOcean"], previous["magmaOcean"]
    assert math.isclose(current["silicateMassKilograms"], old["silicateMassKilograms"], rel_tol=1e-11)
    assert current["assemblyReferenceChangeJoules"] == old["assemblyReferenceChangeJoules"]
    # Pressure and viscous work can change internal energy even in an isolated inventory.
    def energy_before_work(ocean):
        return ocean["internalEnergyJoules"] - ocean["mechanicalChangeJoules"]
    assert math.isclose(energy_before_work(current), energy_before_work(old), rel_tol=1e-11)
    for element, mass in old["elementMassesKilograms"].items():
        assert math.isclose(current["elementMassesKilograms"][element], mass, rel_tol=1e-11)


def verify_advected_origins(client, initial):
    # The original recipe in the top shell must survive face transport. The
    # aggregate can change through arrivals with different hydrogen content.
    site = {"cellIndex": 2681, "depthMeters": 750}
    volume = client.call("game_get_planet_cell", site)["volume"]
    profile = volume["materialProfile"]
    verify_advected_fraction(profile)
    assert 0 < profile["advectedMassFraction"] < 1 and profile["ownerAddress"] == initial["originAddress"]
    retained, = (part for part in profile["portions"] if part["entrySide"] is None)
    assert retained["identifier"] == initial["identifier"] and retained["originAddress"] == initial["originAddress"]
    assert any(part["originAddress"] != initial["originAddress"] for part in profile["portions"])
    for element, mass in initial["elementMassesKilograms"].items():
        expected = mass / initial["massKilograms"]
        actual = retained["elementMassesKilograms"][element] / retained["massKilograms"]
        # Each projection multiplies and then divides by the independently changing stock.
        assert math.isclose(actual, expected, rel_tol=1e-15), (element, actual, expected)
    finer = client.call("game_get_planet_cell", dict(site, horizontalRefinements=3, depthRefinements=2))
    refined = finer["volume"]["materialProfile"]
    assert refined["scope"] == "containing-volume"
    for field in ("ownerAddress", "portions", "advectedMassFraction"):
        assert refined[field] == profile[field], field
    return profile


def verify_atomic_ticks(binary):
    with open_game(binary, "--generation-inspector") as client:
        discover(client)
        # Globe observations move with the camera. Use the same surface observer across reset.
        client.call("game_set_view", {"projection": "flat"})
        previous = client.call("game_set_running", {"running": False})
        initial = client.call("game_get_planet_cell", {"cellIndex": 2681, "depthMeters": 750})["volume"]["materialProfile"]
        verify_advected_fraction(initial)
        assert initial["advectedMassFraction"] == 0
        original, = initial["portions"]
        assert previous["acceptedTicks"] == previous["completedTicks"] == 0
        duration = 2
        inventory = ("preImpact", "planetRadiusMeters", "totalSurfaceAreaSquareMeters", "impact", "liquidCore", "atmosphere")
        for number in (1, 2):
            queued = client.call("game_step", {"seconds": duration})
            assert queued["acceptedTicks"] == number and queued["targetSeconds"] == number * duration
            if queued["status"] == "computing":
                assert queued["completedTicks"] == number - 1
                for field in ("snapshotRevision", "elapsedClock", "sun", "moon", "magmaOcean", *inventory):
                    assert queued[field] == previous[field]
            current = client.await_step()
            assert current["status"] == "ready" and current["running"] is False
            assert current["snapshotRevision"] == previous["snapshotRevision"] + 1
            assert current["acceptedTicks"] == current["completedTicks"] == number
            assert current["elapsedSeconds"] == current["targetSeconds"] == number * duration
            assert current["player"]["targetClock"] == current["player"]["elapsedClock"] == previous["player"]["elapsedClock"]
            assert not current["magmaOcean"]["initialStateOnly"]
            assert current["sun"]["directionUnit"] != previous["sun"]["directionUnit"]
            for field in inventory:
                assert current[field] == previous[field]
            verify_mantle_balance(current, previous)
            again = client.call("game_get_state")
            for field in ("snapshotRevision", "elapsedClock", "sun", "moon", "magmaOcean"):
                assert again[field] == current[field]
            previous = current

        split_profile = verify_advected_origins(client, original)
        split_column = client.call("game_get_planet_cell", {"cellIndex": 42})["interiorLayers"]
        reset = client.call("game_reset")
        assert reset["acceptedTicks"] == reset["completedTicks"] == 0
        assert reset["worldRunIdentifier"] != previous["worldRunIdentifier"]
        client.call("game_set_view", {"projection": "flat"})
        client.call("game_step", {"seconds": 2 * duration})
        direct = client.await_step()
        assert direct["status"] == "ready" and direct["completedTicks"] == 1
        for field in ("elapsedClock", "sun", "moon", "eclipse", *inventory):
            assert direct[field] == previous[field]
        verify_mantle_balance(direct, previous)
        # These are instantaneous fields. Incident solar energy intentionally
        # covers only the last requested interval and differs across the runs.
        assert direct["magmaOcean"] == previous["magmaOcean"]
        assert verify_advected_origins(client, original) == split_profile
        assert client.call("game_get_planet_cell", {"cellIndex": 42})["interiorLayers"] == split_column
        client.call("game_set_view", {"projection": "globe"})
        globe = client.call("game_get_state")
        assert globe["snapshotRevision"] == direct["snapshotRevision"]
        assert globe["moon"]["earthCenteredPositionMeters"] == previous["moon"]["earthCenteredPositionMeters"]
        assert globe["moon"]["phase"] == previous["moon"]["phase"]
        assert globe["moon"]["distanceMeters"] != direct["moon"]["distanceMeters"]
        print("Paused snapshots and astronomy agree for one 4 s tick and two 2 s ticks")


if __name__ == "__main__":
    verify_atomic_ticks(sys.argv[1])
