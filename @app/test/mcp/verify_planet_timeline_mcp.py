"""MCP verification for planet lifecycle, generation boundary, inspector, events, and backpressure."""

import json
import queue
import subprocess
import threading

from mcp_client import discover, open_game


def verify_planet(binary):
    with open_game(binary) as client:
        assert "game_set_lab_profile" not in discover(client)
        response = client.request("tools/call", {"name": "game_set_lab_profile", "arguments": {"profile": "flat"}})
        assert response["error"]["code"] == -32602, response
        initial = client.call("game_get_state")
        assert initial["scene"] == "planet_surface" and initial["elapsedSeconds"] == 0
        assert initial["worldRunIdentifier"] == 1 and initial["snapshotRevision"] == 1
        assert initial["sessionStage"] == "live_play" and initial["generationInspector"] is False
        physics = initial["physics"]
        assert 0 <= physics["playerRegion"]["index"] < physics["regionCount"]
        assert physics["maximumSurfaceTemperatureKelvin"] > physics["minimumSurfaceTemperatureKelvin"]
        queued = client.call("game_step", {"seconds": 86400})
        assert queued["status"] == "computing" and queued["targetSeconds"] == 86400
        assert queued["worldRunIdentifier"] == 1 and queued["snapshotRevision"] == 1
        finished = client.await_step()
        assert finished["status"] == "ready" and finished["elapsedSeconds"] == 86400
        assert finished["worldRunIdentifier"] == 1 and finished["snapshotRevision"] > initial["snapshotRevision"]
        assert finished["physics"]["planetRadiatedJoules"] > initial["physics"]["planetRadiatedJoules"]
        reset = client.call("game_reset")
        assert not reset["running"] and reset["elapsedSeconds"] == reset["targetSeconds"] == 0
        assert reset["worldRunIdentifier"] == 2 and reset["snapshotRevision"] > finished["snapshotRevision"]
        assert reset["physics"]["impactSeed"] == physics["impactSeed"]
        assert reset["physics"]["maximumSurfaceTemperatureKelvin"] == physics["maximumSurfaceTemperatureKelvin"]
        print("Planet surface MCP passed")


def verify_planet_generation_boundary(binary):
    with open_game(binary) as client:
        discover(client)
        initial = client.call("game_get_state")
        year_seconds = 365.25 * 86400
        generation_end = 4.5e9 * year_seconds
        assert initial["phase"] == "generation" and initial["calendar"] is None
        assert initial["generationEndSeconds"] == generation_end

        # Reach exactly 4.5 Gyr - 1 s (inside the 16 s binary64 ULP of 4.5 Gyr) before crossing into live play.
        client.call("game_step", {"seconds": generation_end - 16.0})
        sixteen_before = client.await_step()
        assert sixteen_before["phase"] == "generation" and sixteen_before["calendar"] is None
        client.call("game_step", {"seconds": 15.0})
        one_second_before = client.await_step()
        assert one_second_before["status"] == "ready" and one_second_before["phase"] == "generation"
        assert one_second_before["calendar"] is None and one_second_before["generationProgressFraction"] < 1.0
        assert one_second_before["elapsedSeconds"] == generation_end
        assert one_second_before["elapsedClock"] == {"epochSeconds": generation_end - 16.0, "localSeconds": 15.0}

        queued = client.call("game_step", {"seconds": 10.0})
        assert queued["status"] == "computing" and queued["targetClock"] == {"epochSeconds": generation_end, "localSeconds": 0}
        finished = client.await_step()
        assert (finished["status"], finished["phase"], finished["elapsedSeconds"]) == ("ready", "live", generation_end)
        assert finished["elapsedClock"] == finished["targetClock"] == {"epochSeconds": generation_end, "localSeconds": 0}
        assert finished["calendar"] == {"year": 0, "month": 12, "day": 21, "secondOfDay": 0}
        events_at_boundary = client.call("game_find_planet_events")
        assert events_at_boundary["observedAtSeconds"] == generation_end
        assert events_at_boundary["observedClock"] == {"epochSeconds": generation_end, "localSeconds": 0}

        # Advance 0.25 s and +0.75 s inside live play (both within the 16 s binary64 ULP) and verify split clocks,
        # astronomy, calendar second rollover, and event query clocks all stay exact and distinct.
        client.call("game_step", {"seconds": 0.25})
        live_tick = client.await_step()
        assert live_tick["status"] == "ready" and live_tick["phase"] == "live"
        assert live_tick["elapsedClock"] == {"epochSeconds": generation_end, "localSeconds": 0.25}
        assert live_tick["calendar"] == {"year": 0, "month": 12, "day": 21, "secondOfDay": 0}
        assert live_tick["sun"]["directionUnit"] != finished["sun"]["directionUnit"]
        events_after_tick = client.call("game_find_planet_events")
        assert events_after_tick["observedAtSeconds"] == generation_end
        assert events_after_tick["observedClock"] == {"epochSeconds": generation_end, "localSeconds": 0.25}

        client.call("game_step", {"seconds": 0.75})
        one_second_live = client.await_step()
        assert one_second_live["status"] == "ready" and one_second_live["phase"] == "live"
        assert one_second_live["elapsedClock"] == {"epochSeconds": generation_end, "localSeconds": 1.0}
        assert one_second_live["calendar"] == {"year": 0, "month": 12, "day": 21, "secondOfDay": 1}
        events_after_second = client.call("game_find_planet_events")
        assert events_after_second["observedClock"] == {"epochSeconds": generation_end, "localSeconds": 1.0}

        physics = finished["physics"]
        radiated = physics["planetRadiatedJoules"]
        residual = (physics["planetStoredEnergyLossJoules"] + physics["planetAbsorbedJoules"] - radiated) / radiated
        assert abs(residual) < 1e-10, residual
        secular = finished["secularThermal"]
        assert secular is not None and secular["energyBalanceWithinTolerance"] is True, secular
        assert secular["allSubstepsWithinEnergyTolerance"] is True, secular
        assert abs(secular["relativeEnergyBalanceResidual"]) < 1e-10, secular
        assert abs(secular["lastSubstepRelativeEnergyResidual"]) < 1e-10, secular
        assert 0.0 <= secular["maximumSubstepRelativeEnergyResidual"] < 1e-10, secular
        assert 0.0 <= secular["accumulatedAbsoluteRelativeEnergyResidual"] < 1e-10, secular
        assert secular["accumulatedAbsoluteSubstepEnergyResidualJoules"] >= secular["maximumSubstepAbsoluteEnergyResidualJoules"] >= 0.0, secular
        assert secular["isMagmaOceanLockedUp"] is True, secular
        assert 1450.0 <= secular["meanMantlePotentialTemperatureKelvin"] <= 1750.0, secular
        assert secular["meanLowerMantlePotentialTemperatureKelvin"] > secular["meanMantlePotentialTemperatureKelvin"], secular
        assert 80.0 <= secular["mantlePotentialTemperatureContrastKelvin"] <= 450.0, secular
        assert secular["rootMeanSquareMantleSpeedMetersPerSecond"] > 0.0, secular
        assert secular["maximumMantleSpeedMetersPerSecond"] >= secular["rootMeanSquareMantleSpeedMetersPerSecond"], secular
        assert 0.15 <= secular["upwellingAreaFraction"] <= 0.65, secular
        assert secular["activePlumeCount"] >= 4, secular
        assert secular["probedMantleDynamicViscosityPascalSeconds"] > 0.0, secular
        assert secular["secularTotalCellCount"] == 2562, secular
        assert 0 <= secular["probedSecularCellIndex"] < secular["secularTotalCellCount"], secular
        assert secular["probedMantleHorizontalSpeedMetersPerSecond"] >= 0.0, secular
        assert isinstance(secular["probedMantleUpwellingVelocityMetersPerSecond"], (int, float)), secular
        assert 1.0e6 <= secular["innerCoreRadiusMeters"] <= 1.35e6, secular
        assert 1300.0 <= secular["solarConstantWattsPerSquareMeter"] <= 1370.0, secular
        print(f"Planet generation reached 4.5 billion years with thermal residual {residual:+.3e}")


def verify_generation_inspector_mcp(binary):
    year_seconds = 365.25 * 86400
    with open_game(binary, "--generation-inspector") as client:
        discover(client)
        initial = client.call("game_get_state")
        assert initial["generationInspector"] is True, initial
        assert initial["sessionStage"] == "generation_inspector", initial
        assert initial["eon"] == "Hadean" and initial["generationProgressFraction"] == 0.0, initial
        assert initial["conservationLedger"]["energyBalanceWithinTolerance"] is True
        assert initial["benchmark"]["completedStepCount"] == 0
        assert 0 <= initial["probedCell"]["regionIndex"] < initial["physics"]["regionCount"]
        assert initial["secularThermal"]["isMagmaOceanLockedUp"] is False
        assert initial["secularThermal"]["secularTotalCellCount"] == 2562
        assert 0 <= initial["secularThermal"]["probedSecularCellIndex"] < 2562
        assert initial["secularThermal"]["meanMantlePotentialTemperatureKelvin"] > 3500.0

        client.call("game_step", {"seconds": 1_000_000 * year_seconds})
        stepped = client.await_step()
        assert stepped["status"] == "ready" and stepped["sessionStage"] == "generation_inspector"
        assert stepped["benchmark"]["completedStepCount"] >= 1
        assert stepped["benchmark"]["cumulativeGenerationWallMilliseconds"] > 0.0
        assert stepped["conservationLedger"]["energyBalanceWithinTolerance"] is True
        assert stepped["conservationLedger"]["radiatedEnergyJoules"] > 0.0
        assert stepped["generationProgressFraction"] > 0.0
        assert stepped["secularThermal"]["energyBalanceWithinTolerance"] is True
        assert stepped["secularThermal"]["isMagmaOceanLockedUp"] is True
        assert stepped["secularThermal"]["meanMantlePotentialTemperatureKelvin"] < initial["secularThermal"]["meanMantlePotentialTemperatureKelvin"]
        print(f"Generation inspector MCP passed (1 Myr in {stepped['benchmark']['cumulativeGenerationWallMilliseconds']:.1f} ms)")


def verify_planet_events(binary):
    year = 365.25 * 86400
    with open_game(binary) as client:
        tools = discover(client)
        assert tools["game_find_planet_events"]["properties"]["minimumDisplacementMeters"]["default"] == 0.001
        client.call("game_find_planet_events", {"kind": "volcano"}, expect_error=True)
        client.call("game_find_planet_events", {"minimumDisplacementMeters": -1}, expect_error=True)
        client.call("game_find_planet_events", {"minimumDisplacementMeters": "1"}, expect_error=True)
        client.call("game_find_planet_events", {"unsupported": 1}, expect_error=True)
        origin = client.call("game_find_planet_events")
        assert origin["observedAtSeconds"] == 0 and not origin["events"], origin
        assert origin["observedClock"] == {"epochSeconds": 0, "localSeconds": 0}, origin
        client.call("game_step", {"seconds": 100000 * year})
        state = client.await_step()
        assert state["status"] == "ready" and state["elapsedSeconds"] == 100000 * year
        result = client.call("game_find_planet_events")
        events = result["events"]
        assert result["impactSeed"] == origin["impactSeed"]
        assert result["observedAtSeconds"] == 100000 * year and len(events) == 18, result
        assert result["observedClock"] == {"epochSeconds": 100000 * year, "localSeconds": 0}, result
        assert len({event["id"] for event in events}) == 18
        assert len({(event["latitudeDegrees"], event["longitudeDegrees"]) for event in events}) == 6
        for contact in state["physics"]["lidContacts"]:
            shallow, deep, surface = [event for event in events if event["id"].startswith(f'lid-edge-{contact["edgeIndex"]}-')]
            assert all(event["surfaceVoxelStepMeters"] == contact["voxelStepMeters"] for event in (shallow, deep, surface))
            assert 0 < shallow["depthMeters"] < deep["depthMeters"] and surface["depthMeters"] == 0
            assert 0 < shallow["occurredAtSeconds"] <= deep["occurredAtSeconds"] <= result["observedAtSeconds"]
            assert surface["occurredAtSeconds"] is None
        subset = client.call("game_find_planet_events", {"kind": "terrain_movement", "minimumDisplacementMeters": 10})
        assert subset["events"] == events[2::3], subset
        upper = client.call("game_find_planet_events", {"minimumDisplacementMeters": 16})
        assert upper["events"] == [], upper
        client.call("game_reset")
        after_reset = client.call("game_find_planet_events")
        assert after_reset["worldRunIdentifier"] > result["worldRunIdentifier"] == origin["worldRunIdentifier"]
        assert after_reset["snapshotRevision"] > result["snapshotRevision"] > origin["snapshotRevision"]
        for key in ("impactSeed", "observedAtSeconds", "observedClock", "minimumDisplacementMeters", "events"):
            assert after_reset[key] == origin[key], (key, after_reset[key], origin[key])
        print("Planet events discovery, filters, coordinates, depth and reset passed")


def verify_backpressure_shutdown(binary, *, close_input):
    with subprocess.Popen([binary, "--mcp"], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          text=True, encoding="utf-8") as process:
        try:
            process.stdin.write('{"jsonrpc":"2.0","id":0,"method":"initialize","params":{"protocolVersion":"2025-11-25"}}\n')
            process.stdin.flush()
            responses = queue.Queue()
            threading.Thread(target=lambda: responses.put(process.stdout.readline()), daemon=True).start()
            assert "result" in json.loads(responses.get(timeout=15))
            for identifier in range(1, 71):
                process.stdin.write(json.dumps({"jsonrpc": "2.0", "id": identifier, "method": "tools/list"},
                                               separators=(",", ":")) + "\n")
            process.stdin.flush()
            if close_input:
                process.stdin.close()
            assert process.wait(timeout=15) == 0
            print(f"MCP backpressure {'disconnect' if close_input else 'timeout'} passed")
        finally:
            if process.poll() is None:
                process.kill()
