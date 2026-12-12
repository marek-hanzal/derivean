"""Check paused manual ticks and confirmed snapshot identity on a private game instance."""

import sys

from mcp_client import discover, open_game


def verify_atomic_ticks(binary):
    with open_game(binary, "--generation-inspector") as client:
        discover(client)
        # Globe observations move with the camera. Use the same surface observer across reset.
        client.call("game_set_view", {"projection": "flat"})
        previous = client.call("game_set_running", {"running": False})
        assert previous["acceptedTicks"] == previous["completedTicks"] == 0
        duration = 100_000_000 * 31_557_600
        inventory = ("preImpact", "planetRadiusMeters", "totalSurfaceAreaSquareMeters", "magmaOcean", "liquidCore", "atmosphere")
        for number in (1, 2):
            queued = client.call("game_step", {"seconds": duration})
            assert queued["acceptedTicks"] == number and queued["targetSeconds"] == number * duration
            if queued["status"] == "computing":
                assert queued["completedTicks"] == number - 1
                for field in ("snapshotRevision", "elapsedClock", "sun", "moon", *inventory):
                    assert queued[field] == previous[field]
            current = client.await_step()
            assert current["status"] == "ready" and current["running"] is False
            assert current["snapshotRevision"] == previous["snapshotRevision"] + 1
            assert current["acceptedTicks"] == current["completedTicks"] == number
            assert current["elapsedSeconds"] == current["targetSeconds"] == number * duration
            assert current["sun"]["directionUnit"] != previous["sun"]["directionUnit"]
            for field in inventory:
                assert current[field] == previous[field]
            again = client.call("game_get_state")
            for field in ("snapshotRevision", "elapsedClock", "sun", "moon"):
                assert again[field] == current[field]
            previous = current

        reset = client.call("game_reset")
        assert reset["acceptedTicks"] == reset["completedTicks"] == 0
        assert reset["worldRunIdentifier"] != previous["worldRunIdentifier"]
        client.call("game_set_view", {"projection": "flat"})
        client.call("game_step", {"seconds": 2 * duration})
        direct = client.await_step()
        assert direct["status"] == "ready" and direct["completedTicks"] == 1
        for field in ("elapsedClock", "sun", "moon", "eclipse", *inventory):
            assert direct[field] == previous[field]
        client.call("game_set_view", {"projection": "globe"})
        globe = client.call("game_get_state")
        assert globe["snapshotRevision"] == direct["snapshotRevision"]
        assert globe["moon"]["earthCenteredPositionMeters"] == previous["moon"]["earthCenteredPositionMeters"]
        assert globe["moon"]["phase"] == previous["moon"]["phase"]
        assert globe["moon"]["distanceMeters"] != direct["moon"]["distanceMeters"]
        print("Paused snapshots and astronomy agree for one 200 Myr tick and two 100 Myr ticks")


if __name__ == "__main__":
    verify_atomic_ticks(sys.argv[1])
