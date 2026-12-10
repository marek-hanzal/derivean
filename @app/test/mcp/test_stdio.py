"""Exercise the released game through its MCP stdio entry point (422 lines).

The runner and protocol fixtures share process ownership and the same stdio client.
"""

import json
import math
from pathlib import Path
import queue
import subprocess
import sys
import threading
import time
from contextlib import contextmanager


class Client:
    def __init__(self, process):
        self.process = process
        self.responses = queue.Queue()
        self.identifier = 0
        threading.Thread(target=self.read_responses, daemon=True).start()

    def read_responses(self):
        for line in self.process.stdout:
            self.responses.put(line)
        self.responses.put(None)

    def send(self, message):
        self.send_raw(json.dumps({"jsonrpc": "2.0", **message}) + "\n")

    def send_raw(self, message):
        self.process.stdin.write(message)
        self.process.stdin.flush()

    def receive(self):
        line = self.responses.get(timeout=15)
        assert line is not None, "The game closed its stdout"
        response = json.loads(line)
        assert response["jsonrpc"] == "2.0", response
        return response

    def request(self, method, parameters=None):
        self.identifier += 1
        self.send({"id": self.identifier, "method": method, "params": parameters or {}})
        response = self.receive()
        assert response["id"] == self.identifier, response
        return response

    def call(self, name, arguments=None, *, expect_error=False):
        result = self.request("tools/call", {"name": name, "arguments": arguments or {}})["result"]
        if expect_error:
            assert result["isError"] and result["content"][0]["text"], result
            return
        assert not result.get("isError"), result
        data = result["structuredContent"]
        assert json.loads(result["content"][0]["text"]) == data, result
        return data

    def await_step(self):
        deadline = time.monotonic() + 15
        while time.monotonic() < deadline:
            readings = self.call("game_get_state")
            if readings["status"] != "computing":
                return readings
            time.sleep(0.02)
        raise AssertionError("The scheduled simulation step timed out")


@contextmanager
def open_game(binary, *arguments):
    with subprocess.Popen([binary, "--mcp", *arguments], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          text=True, encoding="utf-8") as process:
        client = Client(process)
        try:
            yield client
            process.stdin.close()
            assert process.wait(timeout=10) == 0
        finally:
            if process.poll() is None:
                process.kill()


def discover(client):
    response = client.request("initialize", {
        "protocolVersion": "2025-11-25",
        "capabilities": {},
        "clientInfo": {"name": "derivean-stdio-test", "version": "1.0.0"},
    })
    assert response["result"]["protocolVersion"] == "2025-11-25", response
    client.send({"method": "notifications/initialized"})
    definitions = client.request("tools/list")["result"]["tools"]
    assert all(tool["description"] and tool["inputSchema"]["type"] == "object" for tool in definitions)
    return {tool["name"]: tool["inputSchema"] for tool in definitions}


def verify_planet(binary):
    with open_game(binary) as client:
        assert "game_set_lab_profile" not in discover(client)
        response = client.request("tools/call", {"name": "game_set_lab_profile", "arguments": {"profile": "flat"}})
        assert response["error"]["code"] == -32602, response
        initial = client.call("game_get_state")
        assert initial["scene"] == "planet_surface" and initial["elapsedSeconds"] == 0
        assert initial["sessionStage"] == "live_play" and initial["generationInspector"] is False
        physics = initial["physics"]
        assert 0 <= physics["playerRegion"]["index"] < physics["regionCount"]
        assert physics["maximumSurfaceTemperatureKelvin"] > physics["minimumSurfaceTemperatureKelvin"]
        queued = client.call("game_step", {"seconds": 86400})
        assert queued["status"] == "computing" and queued["targetSeconds"] == 86400
        finished = client.await_step()
        assert finished["status"] == "ready" and finished["elapsedSeconds"] == 86400
        assert finished["physics"]["planetRadiatedJoules"] > initial["physics"]["planetRadiatedJoules"]
        reset = client.call("game_reset")
        assert not reset["running"] and reset["elapsedSeconds"] == reset["targetSeconds"] == 0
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

        queued = client.call("game_step", {"seconds": generation_end + year_seconds})
        assert queued["status"] == "computing" and queued["targetSeconds"] == generation_end
        finished = client.await_step()
        assert (finished["status"], finished["phase"], finished["elapsedSeconds"]) == ("ready", "live", generation_end)
        assert finished["elapsedClock"] == finished["targetClock"] == {"epochSeconds": generation_end, "localSeconds": 0}
        assert finished["calendar"] == {"year": 0, "month": 12, "day": 21, "secondOfDay": 0}
        physics = finished["physics"]
        radiated = physics["planetRadiatedJoules"]
        residual = (physics["planetStoredEnergyLossJoules"] + physics["planetAbsorbedJoules"] - radiated) / radiated
        assert abs(residual) < 1e-10, residual
        secular = finished["secularThermal"]
        assert secular is not None and secular["energyBalanceWithinTolerance"] is True, secular
        assert abs(secular["relativeEnergyBalanceResidual"]) < 1e-10, secular
        assert secular["isMagmaOceanLockedUp"] is True, secular
        assert 1450.0 <= secular["meanMantlePotentialTemperatureKelvin"] <= 1750.0, secular
        assert secular["meanLowerMantlePotentialTemperatureKelvin"] > secular["meanMantlePotentialTemperatureKelvin"], secular
        assert 80.0 <= secular["mantlePotentialTemperatureContrastKelvin"] <= 450.0, secular
        assert secular["rootMeanSquareMantleSpeedMetersPerSecond"] > 0.0, secular
        assert secular["maximumMantleSpeedMetersPerSecond"] >= secular["rootMeanSquareMantleSpeedMetersPerSecond"], secular
        assert 0.15 <= secular["upwellingAreaFraction"] <= 0.65, secular
        assert secular["activePlumeCount"] >= 4, secular
        assert secular["probedMantleDynamicViscosityPascalSeconds"] > 0.0, secular
        assert secular["probedMantleHorizontalSpeedMetersPerSecond"] >= 0.0, secular
        assert isinstance(secular["probedMantleUpwellingVelocityMetersPerSecond"], (int, float)), secular
        assert 1.0e6 <= secular["innerCoreRadiusMeters"] <= 1.35e6, secular
        assert 1300.0 <= secular["solarConstantWattsPerSquareMeter"] <= 1370.0, secular
        print(f"Planet generation reached 4.5 billion years with thermal residual {residual:+.3e}")


def verify_planet_melt_transfer(binary):
    year_seconds = 365.25 * 86400
    with open_game(binary) as client:
        tools = discover(client)
        assert not {"game_set_lab_profile", "game_set_melt_transfer_profile", "game_set_covered_melt_profile"} & tools.keys()
        client.call("game_apply_covered_melt", {"massFraction": 1e-5}, expect_error=True)

        def advance(seconds):
            pending = client.call("game_step", {"seconds": seconds})
            state = client.await_step()
            assert state["status"] == "ready" and state["elapsedClock"] == pending["targetClock"]
            return state

        def read_release(state):
            assert state["status"] == "ready"
            return state["physics"]["meltCooling"]

        def after_load(mass_fraction, release_fraction):
            queued = client.call("game_apply_covered_melt", {"massFraction": mass_fraction, "releaseFraction": release_fraction})
            accepted = client.await_step()
            assert accepted["elapsedClock"] == queued["targetClock"]
            return read_release(accepted)

        first = advance(600 * year_seconds)
        start = advance(50 * year_seconds)
        for state in (first, start):
            connection = state["physics"]["meltConnection"]
            assert min(connection["solidSurfaceDepthsMeters"]) > 0
            assert connection["passage"]["deepDepthMeters"] > 100_000
            pressure = connection["hydrostaticPressure"]
            assert pressure["areaWeightedPressureDifferencePascals"] == 0
            assert all(layer["firstMinusSecondPascals"] == 0 for layer in pressure["layers"])
        assert start["physics"]["meltCooling"] is None
        rest = after_load(0, 0)
        assert rest["pressureAnomaliesPascals"] == rest["coverDisplacementsMeters"] == [0, 0]
        assert rest["coverGravitationalEnergyJoules"] == rest["preparationWorkJoules"] == 0

        client.call("game_reset")
        advance(650 * year_seconds)
        initial = after_load(1e-5, 0)
        assert initial["edgeIndex"] == connection["edgeIndex"] and initial["regions"] == connection["regions"]
        assert initial["pressureAnomaliesPascals"][0] > 0 > initial["pressureAnomaliesPascals"][1]
        assert initial["coverDisplacementsMeters"][0] > 0 > initial["coverDisplacementsMeters"][1]
        assert initial["coverGravitationalEnergyJoules"] > initial["compressionEnergyJoules"] > 0
        events = client.call("game_find_planet_events", {"kind": "terrain_movement", "minimumDisplacementMeters": 0})["events"]
        pressure_event = next(event for event in events if event["id"] == f"melt-edge-{initial['edgeIndex']}-cover")
        assert pressure_event["displacementMeters"] == initial["coverDisplacementsMeters"][1] - initial["coverDisplacementsMeters"][0]
        assert pressure_event["surfaceVoxelStepMeters"] == (initial["occupiedTopLayers"][1] - initial["occupiedTopLayers"][0]) * 0.125
        duration = initial["durationSeconds"]
        assert math.isclose(math.fsum(rest["massesKilograms"]), math.fsum(initial["massesKilograms"]), rel_tol=1e-15)
        assert math.isclose(math.fsum(rest["enthalpiesJoules"]), math.fsum(initial["enthalpiesJoules"]), rel_tol=1e-15)
        halfway_state = advance(duration / 2)
        halfway = read_release(halfway_state)
        assert initial["coverDisplacementsMeters"][0] > halfway["coverDisplacementsMeters"][0] > 0
        assert halfway["kineticEnergyJoules"] > 0
        energy = halfway["kineticEnergyJoules"] + halfway["compressionEnergyJoules"] + halfway["coverGravitationalEnergyJoules"]
        assert math.isclose(energy, initial["preparationWorkJoules"], rel_tol=1e-12)
        finished = read_release(advance(duration / 2))
        assert finished["complete"] and finished["coverDisplacementsMeters"] == finished["pressureAnomaliesPascals"] == [0, 0]
        assert finished["coverGravitationalEnergyJoules"] == finished["netMassTowardSecondKilograms"] == 0
        assert finished["netEnthalpyTowardSecondJoules"] != 0
        assert math.isclose(finished["unresolvedMechanicalEnergyJoules"], initial["preparationWorkJoules"], rel_tol=1e-12)

        after = advance(700 * year_seconds - finished["finishAgeSeconds"])
        assert after["physics"]["meltConnection"]["passage"] is None
        cooled = read_release(after)
        assert cooled["enthalpiesJoules"] != finished["enthalpiesJoules"]
        assert cooled["coverDisplacementsMeters"] == [0, 0]
        physics = after["physics"]
        assert math.isclose(physics["planetStoredEnergyLossJoules"] + physics["planetAbsorbedJoules"],
                            physics["planetRadiatedJoules"], rel_tol=1e-10)
        assert client.call("game_reset")["physics"]["meltCooling"] is None
        advance(650 * year_seconds)
        replay = after_load(1e-5, 1)
        differences = {name: (value, replay[name]) for name, value in finished.items() if replay[name] != value}
        assert not differences, differences
        print(f"Planet cover lift {initial['coverDisplacementsMeters']} m; paired mass, enthalpy, work and replay passed")

        client.call("game_reset")
        advance(650 * year_seconds)
        start = advance(0.2)
        sampled = after_load(1e-5, 1)
        assert sampled["complete"]
        assert sampled["startAgeSeconds"] == start["elapsedSeconds"]
        assert sampled["finishAgeSeconds"] == client.call("game_get_state")["elapsedSeconds"]


def verify_planet_lid(binary):
    year = 365.25 * 86400
    with open_game(binary) as client:
        discover(client)

        def readings(state):
            physics = state["physics"]
            contacts = physics["lidContacts"]
            assert contacts[:2] == [physics["lidContact"], physics["neighborLidContact"]]
            return contacts, physics["lidSupport"], physics["lidTransport"]

        def advance(years):
            client.call("game_step", {"seconds": years * year})
            state = client.await_step()
            assert state["status"] == "ready", state
            return readings(state)

        origin = readings(client.call("game_get_state"))
        contacts, shared, origin_transport = origin
        assert origin_transport is None
        assert shared["contactCount"] == len(contacts) == 6 and shared["throughCutContactCount"] == 0
        assert len({contact["edgeIndex"] for contact in contacts}) == 6
        for contact in contacts:
            assert shared["sharedRegionIndex"] in (contact["firstRegionIndex"], contact["secondRegionIndex"])
            assert contact["sharedSolidDepthMeters"] == contact["voxelStepMeters"] == 0
            assert contact["strikeLengthMeters"] > 0

        intact, intact_support, intact_transport = advance(700)
        assert intact_transport is None
        assert intact_support["throughCutContactCount"] == 0
        for contact in intact:
            assert contact["shallow"]["failedAtSeconds"] is None and contact["deep"]["failedAtSeconds"] is None, contact
            assert contact["shallow"]["shearStressPascals"] == contact["deep"]["shearStressPascals"], contact

        _, opened_support, opened_transport = advance(50)
        assert opened_support["throughCutContactCount"] == 4 and opened_support["throughCutAgeSeconds"] is None
        assert opened_transport is None
        fractured, fractured_support, fractured_transport = advance(50)
        assert fractured_transport is not None
        assert fractured_support["throughCutContactCount"] == fractured_support["contactCount"]
        assert fractured_support["neighborShallowStressChangeAtPrimaryFracturePascals"] == 0, fractured_support
        assert 750 * year < fractured_support["throughCutAgeSeconds"] <= 800 * year
        assert fractured[1]["shallow"]["failedAtSeconds"] < fractured[0]["shallow"]["failedAtSeconds"]
        assert fractured_support["throughCutAgeSeconds"] == max(contact["deep"]["failedAtSeconds"] for contact in fractured)
        for contact in fractured:
            shallow, deep = contact["shallow"], contact["deep"]
            assert 700 * year < shallow["failedAtSeconds"] <= deep["failedAtSeconds"] <= 800 * year, contact
            for band in (shallow, deep):
                assert band["availableFractureWorkJoules"] >= band["requiredFractureWorkJoules"] > 0, band

        later, work, transport = advance(99200)
        for previous, contact in zip(fractured, later):
            for band in ("shallow", "deep"):
                assert contact[band]["failedAtSeconds"] == previous[band]["failedAtSeconds"], contact
            voxel_step = contact["voxelStepMeters"]
            assert voxel_step * 8 == round(voxel_step * 8) and abs(voxel_step) > abs(previous["voxelStepMeters"]), contact
        assert len(transport) == 7
        volume = [column["substrateVolumeChangeCubicMeters"] for column in transport]
        mass = [column["substrateMassChangeKilograms"] for column in transport]
        for changes in (volume, mass):
            assert sum(change > 0 for change in changes) == 1
            assert abs(sum(changes)) <= 1e-12 * max(changes), changes
        for column in transport:
            assert column["solidBaseElevationMeters"] < column["surfaceElevationMeters"], column
            assert column["surfaceElevationMeters"] * 8 == round(column["surfaceElevationMeters"] * 8), column
        by_region = {column["regionIndex"]: column for column in transport}
        for contact in later:
            first = by_region[contact["firstRegionIndex"]]["surfaceElevationMeters"]
            second = by_region[contact["secondRegionIndex"]]["surfaceElevationMeters"]
            assert contact["voxelStepMeters"] == second - first
        assert work["gravitationalEnergyJoules"] > 0
        energies = ("elasticEnergy", "gravitationalEnergy", "fractureWork", "frictionHeat", "releasedMechanicalEnergy")
        total = sum(work[energy + "Joules"] for energy in energies)
        assert math.isclose(total, work["drivingWorkJoules"] + work["confinementWorkJoules"], rel_tol=1e-12), work
        assert work["fractureWorkJoules"] == fractured_support["fractureWorkJoules"]
        assert work["throughCutAgeSeconds"] == fractured_support["throughCutAgeSeconds"]
        assert work["supportOffsetMeters"] > fractured_support["supportOffsetMeters"]
        assert readings(client.call("game_reset")) == origin
        assert advance(100000) == (later, work, transport)
        print("Planet lid MCP perimeter, closure, motion, voxel relief, energy and replay passed")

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
        client.call("game_step", {"seconds": 100000 * year})
        state = client.await_step()
        assert state["status"] == "ready" and state["elapsedSeconds"] == 100000 * year
        result = client.call("game_find_planet_events")
        events = result["events"]
        assert result["impactSeed"] == origin["impactSeed"]
        assert result["observedAtSeconds"] == 100000 * year and len(events) == 18, result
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
        assert client.call("game_find_planet_events") == origin
        print("Planet events discovery, filters, coordinates, depth and reset passed")


def verify_backpressure_shutdown(binary, *, close_input):
    # Keep stdout open and unread after initializing. Verify shutdown on input
    # disconnect and also when both streams stay open and the client stops reading.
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


if __name__ == "__main__":
    executable = Path(sys.argv[1] if len(sys.argv) > 1 else ".out/app/derivean").resolve()
    verify_planet(executable)
    verify_planet_generation_boundary(executable)
    verify_generation_inspector_mcp(executable)
    verify_planet_melt_transfer(executable)
    verify_planet_lid(executable)
    verify_planet_events(executable)
    verify_backpressure_shutdown(executable, close_input=True)
    verify_backpressure_shutdown(executable, close_input=False)
