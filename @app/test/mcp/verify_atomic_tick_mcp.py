"""Check manual advancement against the shipping game with automatic pulses stopped."""

import sys
import time

from mcp_client import discover, open_game


def verify_atomic_ticks(binary):
    with open_game(binary) as client:
        discover(client)
        initial = client.call("game_set_running", {"running": False})
        assert initial["acceptedTicks"] == initial["completedTicks"] == 0
        duration = 100_000_000 * 31_557_600
        previous = initial
        for number in (1, 2):
            queued = client.call("game_step", {"seconds": duration})
            assert queued["acceptedTicks"] == number and queued["completedTicks"] == number - 1
            assert queued["targetSeconds"] == number * duration
            assert queued["snapshotRevision"] == previous["snapshotRevision"]
            client.call("game_step", {"seconds": 1}, expect_error=True)
            deadline = time.monotonic() + 300
            observations = 0
            while time.monotonic() < deadline:
                current = client.call("game_get_state")
                if current["status"] == "ready":
                    break
                assert current["status"] == "computing", current["status"]
                assert current["elapsedClock"] == previous["elapsedClock"]
                assert current["snapshotRevision"] == previous["snapshotRevision"]
                assert current["secularThermal"] == previous["secularThermal"]
                observations += 1
                time.sleep(0.1)
            assert current["status"] == "ready" and current["running"] is False
            assert current["snapshotRevision"] == previous["snapshotRevision"] + 1
            assert current["acceptedTicks"] == current["completedTicks"] == number
            assert current["elapsedSeconds"] == current["targetSeconds"] == number * duration
            cell = client.call("game_get_planet_cell", {"cellIndex": 42})
            assert cell["snapshotRevision"] == current["snapshotRevision"]
            for _ in range(3):
                assert client.call("game_get_planet_cell", {"cellIndex": 42}) == cell
                again = client.call("game_get_state")
                assert again["snapshotRevision"] == current["snapshotRevision"]
                assert again["elapsedClock"] == current["elapsedClock"]
                assert again["secularThermal"] == current["secularThermal"]
            print("Manual tick", number, "seconds", current["elapsedSeconds"], "stable polls", observations,
                  "revision", current["snapshotRevision"], flush=True)
            previous = current

        reset = client.call("game_reset")
        assert reset["acceptedTicks"] == reset["completedTicks"] == 0
        client.call("game_step", {"seconds": 2 * duration})
        direct = client.await_step()
        assert direct["status"] == "ready" and direct["completedTicks"] == 1
        assert direct["elapsedClock"] == previous["elapsedClock"]
        assert direct["secularThermal"] == previous["secularThermal"]
        assert direct["sun"] == previous["sun"]
        print("One 200 Myr tick and two 100 Myr ticks agree on thermal state and Sun", flush=True)


if __name__ == "__main__":
    verify_atomic_ticks(sys.argv[1])
