"""Exercise the released game through its MCP stdio entry point (705 lines).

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


def verify_lab(binary):
    with open_game(binary, "--free-surface-lab") as client:
        tools = discover(client)
        assert set(tools) == {"game_get_state", "game_step", "game_set_running", "game_reset", "game_set_lab_profile"}
        client.send_raw("{broken json}\n")
        assert client.receive()["error"]["code"] == -32700
        # The next valid request must survive a rejected oversized line.
        client.send_raw(" " * (32 * 1024 + 1) + "\n")
        assert client.receive()["error"]["code"] == -32700
        assert client.request("ping")["result"] == {}

        initial = client.call("game_get_state")
        assert initial["scene"] == "free_surface_lab" and initial["profile"] == "raised"
        assert initial["elapsedSeconds"] == 0 and initial["physics"]["reliefMeters"] > 0
        client.call("game_step", {"seconds": -1}, expect_error=True)
        client.call("game_step", {"seconds": "1"}, expect_error=True)
        client.send({"method": "tools/call", "params": {"name": "game_step", "arguments": {"seconds": 1}}})
        assert client.call("game_get_state") == initial

        queued = client.call("game_step", {"seconds": 1})
        assert queued["status"] == "computing" and queued["targetSeconds"] == 1
        finished = client.await_step()
        assert finished["status"] == "ready" and finished["elapsedSeconds"] == 1
        assert finished["physics"]["surfaceOffsetsMeters"] != initial["physics"]["surfaceOffsetsMeters"]
        assert finished["physics"]["radiatedJoules"] > 0

        flat = client.call("game_set_lab_profile", {"profile": "flat"})
        assert flat["profile"] == "flat" and flat["elapsedSeconds"] == 0
        assert abs(flat["physics"]["reliefMeters"]) < 1e-12
        assert client.call("game_set_running", {"running": True})["running"]
        assert not client.call("game_set_running", {"running": False})["running"]
        assert client.call("game_reset") == flat
        print("Free-surface lab MCP passed")


def verify_live_lid(binary):
    with open_game(binary, "--free-surface-lab") as client:
        discover(client)

        def advance(seconds):
            client.call("game_step", {"seconds": seconds})
            readings = client.await_step()
            assert readings["status"] == "ready", readings
            assert abs(readings["physics"]["relativeEnergyDrift"]) < 1e-10, readings
            lid = readings["physics"]["liveLid"]
            scale = max(1.0, abs(lid["thermalDriveWorkJoules"]))
            assert abs(lid["mechanicalEnergyResidualJoules"]) < 1e-12 * scale, lid
            return lid

        before = advance(150)
        assert before["connected"] and before["flawedBondFailedAtSeconds"] is None, before
        assert before["neighborBondForceNewtons"] == before["heldControlNeighborForceNewtons"], before

        after = advance(10)
        assert 150 < after["flawedBondFailedAtSeconds"] <= 160, after
        assert after["flawedBondForceNewtons"] == 0 and after["neighborBondFailedAtSeconds"] is None, after
        assert after["neighborBondForceNewtons"] > after["heldControlNeighborForceNewtons"] > 0, after

        both_broken = advance(10)
        assert both_broken["flawedBondFailedAtSeconds"] == after["flawedBondFailedAtSeconds"], both_broken
        assert 160 < both_broken["neighborBondFailedAtSeconds"] <= 170, both_broken
        assert both_broken["neighborBondForceNewtons"] == 0, both_broken
        assert both_broken["fractureWorkJoules"] > after["fractureWorkJoules"] > 0, both_broken

        reset = client.call("game_reset")["physics"]["liveLid"]
        assert reset["cutSectionIndex"] is None and reset["flawedBondFailedAtSeconds"] is None, reset
        assert advance(160) == after
        print("Free-surface live lid redistribution and replay passed")


def verify_local_pressure(binary):
    with open_game(binary, "--free-surface-lab") as client:
        discover(client)

        def advance(seconds):
            client.call("game_step", {"seconds": seconds})
            state = client.await_step()
            assert state["status"] == "ready", state
            return state["physics"]

        assert client.call("game_get_state")["physics"]["localPressure"] is None
        advance(160)
        raised = advance(440)
        local = raised["localPressure"]
        assert local is not None, raised
        face, loaded = local["cutFaceIndex"], local["loadedCellIndex"]
        assert face == 8 and loaded == face - 1
        height = raised["surfaceOffsetsMeters"]
        hydrostatic_stiffness = local["hydrostaticStiffnessPascalsPerMeter"]
        pressure = hydrostatic_stiffness * (height[loaded] - math.fsum(height) / len(height))
        assert math.isclose(pressure, local["appliedPressurePascals"], rel_tol=1e-12)
        assert math.isclose(local["reservoirPressurePascals"], -pressure / len(height), rel_tol=1e-12)
        cell_area = local["cellAreaSquareMeters"]

        for key in ("intact", "open"):
            response = local[key]
            offsets = response["deflectionsMeters"]
            assert len(offsets) == len(height)
            assert abs(math.fsum(offsets) * cell_area) < 1e-12, response
            work = 0.5 * pressure * cell_area * offsets[loaded]
            assert math.isclose(work, response["appliedWorkJoules"], rel_tol=1e-12), response
            assert math.isclose(work, response["bendingEnergyJoules"] + response["buoyancyEnergyJoules"],
                                rel_tol=1e-12), response
            force = cell_area * math.fsum(hydrostatic_stiffness * offset - local["reservoirPressurePascals"]
                                          for offset in offsets[face:])
            assert math.isclose(force, response["forceAcrossFaceNewtons"], rel_tol=1e-12, abs_tol=1e-9), response
            opposite_force = cell_area * math.fsum(hydrostatic_stiffness * offsets[cell] - local["reservoirPressurePascals"]
                                                  - (pressure if cell == loaded else 0.0) for cell in range(face))
            assert math.isclose(force, -opposite_force, rel_tol=1e-12, abs_tol=1e-9), response

        assert abs(local["intact"]["forceAcrossFaceNewtons"]) > 100
        assert abs(local["open"]["forceAcrossFaceNewtons"]) < 1e-9
        assert abs(local["intact"]["deflectionsMeters"][face] - local["open"]["deflectionsMeters"][face]) > 1e-4
        assert abs(raised["relativeEnergyDrift"]) < 1e-10
        assert client.call("game_reset")["physics"]["localPressure"] is None
        assert advance(600)["localPressure"] == local

        client.call("game_set_lab_profile", {"profile": "flat"})
        flat = advance(600)["localPressure"]
        assert flat is not None and abs(flat["appliedPressurePascals"]) < 1e-9, flat
        assert all(abs(offset) < 1e-12 for key in ("intact", "open") for offset in flat[key]["deflectionsMeters"])
        print("Free-surface local pressure, open cut, balanced volume and work, flat control and replay passed")

def verify_hydroelastic_channel(binary):
    with open_game(binary, "--free-surface-lab") as client:
        tools = discover(client)
        profiles = tools["game_set_lab_profile"]["properties"]["profile"]["enum"]
        assert {"covered", "covered_flat"} <= set(profiles)

        def advance(seconds):
            client.call("game_step", {"seconds": seconds})
            state = client.await_step()
            assert state["status"] == "ready", state
            return state

        quiet = client.call("game_set_lab_profile", {"profile": "covered_flat"})
        after_quiet = advance(2)
        assert after_quiet["physics"]["surfaceOffsetsMeters"] == quiet["physics"]["surfaceOffsetsMeters"]
        assert all(value == 0 for value in after_quiet["physics"]["hydroelastic"]["lidPressureAnomaliesPascals"])
        assert after_quiet["physics"]["hydroelastic"]["mechanicalEnergyResidualJoules"] == 0

        initial = client.call("game_set_lab_profile", {"profile": "covered"})
        initial_physics = initial["physics"]
        assert initial_physics["connectedSkin"] and initial_physics["liveLid"] is None
        assert initial_physics["crackBridge"] is None and initial_physics["localPressure"] is None
        before = initial["physics"]["hydroelastic"]
        assert max(before["faceVelocitiesMetersPerSecond"]) > 0
        assert all(value == 0 for value in before["lidPressureAnomaliesPascals"])
        step = initial["fixedStepSeconds"]
        first = advance(step)
        after = first["physics"]["hydroelastic"]
        assert after["pressureElapsedSeconds"] == step / 2 and max(map(abs, after["lidPressureAnomaliesPascals"])) > 1

        length = first["physics"]["cellLengthMeters"]
        density = after["liquidDensityKilogramsPerCubicMeter"]
        driving = after["drivingPressureAnomaliesPascals"]
        for index, (previous, current) in enumerate(zip(before["faceVelocitiesMetersPerSecond"],
                                                        after["faceVelocitiesMetersPerSecond"])):
            pressure_change = (previous - current) * density * length / step
            assert math.isclose(pressure_change, driving[index + 1] - driving[index], rel_tol=1e-10, abs_tol=1e-8)

        later = advance(3 - step)
        physics = later["physics"]
        hydroelastic = physics["hydroelastic"]
        assert physics["reliefMeters"] > 0.02 and physics["radiatedJoules"] == 0
        assert abs(math.fsum(physics["surfaceOffsetsMeters"])) < 1e-12
        assert math.isclose(hydroelastic["liquidMassKilograms"], before["liquidMassKilograms"], rel_tol=1e-12)
        assert hydroelastic["lidBendingEnergyJoules"] > 0 and hydroelastic["lidKineticEnergyJoules"] > 0
        assert abs(hydroelastic["mechanicalEnergyResidualJoules"]) < 1e-11 * before["initialMechanicalEnergyJoules"]
        assert client.call("game_reset") == initial
        assert advance(3) == later
        queued = client.call("game_step", {"seconds": 600})
        assert queued["targetSeconds"] == 4
        end = client.await_step()
        assert end["status"] == "complete" and end["elapsedSeconds"] == 4 and not end["running"]
        client.call("game_step", {"seconds": step}, expect_error=True)
        client.call("game_set_running", {"running": True}, expect_error=True)
        assert client.call("game_get_state") == end
        assert client.call("game_reset") == initial

        advance(4 - 2 * step)
        client.call("game_set_running", {"running": True})
        deadline = time.monotonic() + 3
        while client.call("game_get_state")["running"] and time.monotonic() < deadline:
            time.sleep(0.02)
        assert client.call("game_get_state") == end
        print("Hydroelastic pressure and momentum, rest, mass, energy, replay and trial limit passed")

def verify_planet(binary):
    with open_game(binary) as client:
        assert "game_set_lab_profile" not in discover(client)
        response = client.request("tools/call", {"name": "game_set_lab_profile", "arguments": {"profile": "flat"}})
        assert response["error"]["code"] == -32602, response
        initial = client.call("game_get_state")
        assert initial["scene"] == "planet_surface" and initial["elapsedSeconds"] == 0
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
    with open_game(binary, "--surface") as client:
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
        print(f"Planet generation reached 4.5 billion years with thermal residual {residual:+.3e}")


def verify_planet_melt_transfer(binary):
    with open_game(binary, "--surface") as client:
        tools = discover(client)
        assert {"game_set_melt_transfer_profile", "game_step_melt_transfer",
                "game_set_covered_melt_profile", "game_step_covered_melt", "game_apply_covered_melt"} <= set(tools)
        client.call("game_set_covered_melt_profile", {"profile": "equal"}, expect_error=True)
        client.call("game_apply_covered_melt", expect_error=True)

        def trial(state):
            assert state["elapsedSeconds"] == 0 and state["status"] == "ready"
            return state["physics"]["meltTransfer"]

        def reset(profile):
            return trial(client.call("game_set_melt_transfer_profile", {"profile": profile}))

        def advance(seconds):
            return trial(client.call("game_step_melt_transfer", {"seconds": seconds}))

        def verify_pressure(connection):
            passage = connection["passage"]
            pressure = connection["hydrostaticPressure"]
            assert pressure["areaWeightedPressureDifferencePascals"] == pressure["pressureForceTowardSecondNewtons"] == 0
            layers = pressure["layers"]
            assert layers[0]["shallowDepthMeters"] == passage["shallowDepthMeters"]
            assert layers[-1]["deepDepthMeters"] == passage["deepDepthMeters"]
            assert math.isclose(math.fsum(layer["crossSectionSquareMeters"] for layer in layers),
                                passage["crossSectionSquareMeters"], rel_tol=1e-12)
            for layer in layers:
                first, second = layer["overburdenPressuresPascals"]
                assert first == second > 0 and layer["firstMinusSecondPascals"] == 0
            for above, below in zip(layers, layers[1:]):
                assert above["deepDepthMeters"] == below["shallowDepthMeters"]
                assert above["overburdenPressuresPascals"][0] < below["overburdenPressuresPascals"][0]

        control = reset("equal")
        origin = client.call("game_get_state")["physics"]["meltConnection"]
        assert origin["edgeIndex"] == control["edgeIndex"] and origin["regions"] == control["regions"]
        assert origin["solidSurfaceDepthsMeters"] == [0, 0] and origin["passage"]["shallowDepthMeters"] == 0
        assert origin["phaseLaw"] == "pressure_dependent"
        assert origin["phaseComparison"]["available"] and origin["phaseComparison"]["phaseLaw"] == "shallow_reference"
        verify_pressure(origin)
        period = control["periodSeconds"]
        rested = advance(period / 4)
        assert rested == {**control, "elapsedSeconds": period / 4}
        assert rested["pressureDropPascals"] == rested["faceVelocityMetersPerSecond"] == rested["transferredMassKilograms"] == 0

        raised = reset("raised")
        density = raised["densityKilogramsPerCubicMeter"]
        cross_section = raised["edgeLengthMeters"] * raised["referenceDepthMeters"]
        moving_mass = density * cross_section * raised["centerDistanceMeters"]
        first, second = raised["surfaceOffsetsMeters"]
        pressure = density * raised["gravityMetersPerSecondSquared"] * (first - second)
        assert first > 0 > second and raised["faceVelocityMetersPerSecond"] == 0
        assert math.isclose(raised["pressureDropPascals"], pressure, rel_tol=1e-12)
        assert math.isclose(math.fsum(raised["liquidMassesKilograms"]), math.fsum(control["liquidMassesKilograms"]), rel_tol=1e-14)
        assert len(set(raised["regions"])) == 2
        client.call("game_step_melt_transfer", {"seconds": 0}, expect_error=True)
        assert trial(client.call("game_get_state")) == raised

        quarter = advance(period / 4)
        expected_impulse = cross_section * pressure * period / (2 * math.pi)
        assert all(abs(offset) < 1e-9 for offset in quarter["surfaceOffsetsMeters"])
        assert quarter["faceVelocityMetersPerSecond"] > 0 and quarter["transferredMassKilograms"] > 0
        assert math.isclose(quarter["pressureImpulseNewtonSeconds"], expected_impulse, rel_tol=1e-12)
        assert math.isclose(quarter["faceMomentumKilogramMetersPerSecond"],
                            moving_mass * quarter["faceVelocityMetersPerSecond"], rel_tol=1e-12)
        assert math.isclose(quarter["faceMomentumKilogramMetersPerSecond"], expected_impulse, rel_tol=1e-12)
        for index, direction in enumerate((-1, 1)):
            transferred = direction * quarter["transferredMassKilograms"]
            assert math.isclose(quarter["liquidMassesKilograms"][index] - raised["liquidMassesKilograms"][index],
                                transferred, rel_tol=1e-11)
            assert math.isclose(quarter["liquidEnthalpiesJoules"][index] - raised["liquidEnthalpiesJoules"][index],
                                transferred * raised["specificEnthalpyJoulesPerKilogram"], rel_tol=1e-11)
        assert math.isclose(quarter["gravitationalEnergyJoules"] + quarter["kineticEnergyJoules"],
                            raised["initialGravitationalEnergyJoules"], rel_tol=1e-12)
        assert advance(period / 2)["faceVelocityMetersPerSecond"] < 0
        assert advance(period)["elapsedSeconds"] == period
        client.call("game_step_melt_transfer", {"seconds": 1}, expect_error=True)
        assert reset("raised") == raised
        advance(period / 8)
        assert advance(period / 8) == quarter
        year = 365.25 * 86400
        client.call("game_step", {"seconds": 700 * year})
        age = client.await_step()
        assert age["status"] == "ready" and age["elapsedSeconds"] == 700 * year
        covered = age["physics"]["meltConnection"]
        assert covered["regions"] == origin["regions"] and all(depth > 0 for depth in covered["solidSurfaceDepthsMeters"])
        assert covered["passage"] is None and covered["phaseComparison"]["passage"]["shallowDepthMeters"] > 200_000
        assert covered["hydrostaticPressure"] is None
        assert client.call("game_reset")["physics"]["meltConnection"] == origin
        client.call("game_step", {"seconds": 650 * year})
        early = client.await_step()["physics"]["meltConnection"]
        assert all(0.001 < depth < 0.01 for depth in early["solidSurfaceDepthsMeters"])
        passage = early["passage"]
        assert max(early["solidSurfaceDepthsMeters"]) < passage["shallowDepthMeters"] < 1
        assert 100_000 < passage["deepDepthMeters"] < 130_000
        verify_pressure(early)
        verify_covered_melt_release(client, early, 650 * year)
        client.call("game_step", {"seconds": 50 * year})
        replay = client.await_step()
        assert replay["elapsedSeconds"] == 700 * year and replay["physics"]["meltConnection"] == covered
        assert replay["physics"]["coveredMeltFlow"] is None
        client.call("game_set_covered_melt_profile", {"profile": "load_first"}, expect_error=True)
        client.call("game_step_covered_melt", {"seconds": 1}, expect_error=True)
        client.call("game_reset")
        client.call("game_step", {"seconds": 600 * year})
        client.await_step()
        client.call("game_step", {"seconds": 50 * year})
        stepped = client.await_step()
        assert stepped["elapsedSeconds"] == 650 * year and stepped["physics"]["meltConnection"] == early
        verify_melt_in_planet_cooling(client, 650 * year, 700 * year)
        print("Planetary melt geometry follows the regional phase profiles and the planet clock")
        print("Planetary hydrostatic pressure follows the wet layers, fixed overburden and replay")
        print("Planetary melt through one real edge, rest, mass, enthalpy, pressure impulse, energy and replay passed")


def verify_melt_in_planet_cooling(client, start_age, later_age):
    client.call("game_set_covered_melt_profile", {"profile": "equal"})
    client.call("game_apply_covered_melt", expect_error=True)
    loaded = client.call("game_set_covered_melt_profile", {"profile": "load_first"})["physics"]["coveredMeltFlow"]
    pending = client.call("game_apply_covered_melt")
    assert pending["elapsedSeconds"] == start_age and pending["status"] == "computing"
    finish_age = start_age + loaded["durationSeconds"]
    assert pending["targetSeconds"] == finish_age
    completed = client.await_step()
    assert completed["status"] == "ready" and completed["elapsedSeconds"] == finish_age
    assert completed["physics"]["coveredMeltFlow"] is None
    transfer = completed["physics"]["meltCooling"]
    assert transfer["complete"] and transfer["regions"] == loaded["regions"]
    assert transfer["startAgeSeconds"] == start_age and transfer["finishAgeSeconds"] == finish_age
    assert transfer["netMassTowardSecondKilograms"] == 0 and transfer["netEnthalpyTowardSecondJoules"] != 0
    assert math.isclose(math.fsum(transfer["massesKilograms"]), math.fsum(loaded["massesKilograms"]), rel_tol=1e-15)
    assert transfer["compressionEnergyJoules"] == transfer["kineticEnergyJoules"] == 0
    assert math.isclose(transfer["unresolvedMechanicalEnergyJoules"], transfer["preparationWorkJoules"], rel_tol=1e-12)
    assert transfer["unresolvedMomentumTowardSecondKilogramMetersPerSecond"] > 0
    client.call("game_apply_covered_melt", expect_error=True)
    client.call("game_step", {"seconds": later_age - finish_age})
    later = client.await_step()
    assert later["status"] == "ready" and later["elapsedSeconds"] == later_age
    physics = later["physics"]
    assert physics["meltConnection"]["passage"] is None
    after = physics["meltCooling"]
    assert after["enthalpiesJoules"] != transfer["enthalpiesJoules"]
    assert after == {**transfer, "enthalpiesJoules": after["enthalpiesJoules"]}
    assert math.isclose(physics["planetStoredEnergyLossJoules"] + physics["planetAbsorbedJoules"],
                        physics["planetRadiatedJoules"], rel_tol=1e-10)
    assert client.call("game_reset")["physics"]["meltCooling"] is None
    print("Covered melt entered the planetary clock and retained its enthalpy and mechanical accounts after cooling")


def verify_split_clock_melt_endpoint(binary):
    with open_game(binary, "--surface") as client:
        discover(client)
        for seconds in (650 * 365.25 * 86400, 0.2):
            client.call("game_step", {"seconds": seconds})
            start = client.await_step()
            assert start["status"] == "ready"
        loaded = client.call("game_set_covered_melt_profile", {"profile": "load_first"})["physics"]["coveredMeltFlow"]
        expected = math.fsum([start["elapsedClock"]["epochSeconds"], start["elapsedClock"]["localSeconds"],
                             loaded["durationSeconds"]])
        pending = client.call("game_apply_covered_melt")
        assert pending["targetSeconds"] == expected
        completed = client.await_step()
        assert completed["status"] == "ready" and completed["elapsedSeconds"] == expected
        event = completed["physics"]["meltCooling"]
        assert event["complete"] and event["finishAgeSeconds"] == expected
        print("Covered melt finishes at the exact projected split-clock endpoint")


def verify_covered_melt_release(client, connection, age_seconds):
    def flow(state):
        assert state["elapsedSeconds"] == age_seconds and state["physics"]["meltConnection"] == connection
        return state["physics"]["coveredMeltFlow"]

    def reset(profile):
        return flow(client.call("game_set_covered_melt_profile", {"profile": profile}))

    def advance(seconds):
        return flow(client.call("game_step_covered_melt", {"seconds": seconds}))

    base = reset("equal")
    assert base["edgeIndex"] == connection["edgeIndex"] and base["regions"] == connection["regions"]
    layers = connection["hydrostaticPressure"]["layers"]
    layer = next(layer for layer in layers if layer["shallowDepthMeters"] == base["shallowDepthMeters"])
    for field in ("deepDepthMeters", "crossSectionSquareMeters"):
        assert base[field] == layer[field]
    assert base["referencePressurePascals"] == layer["overburdenPressuresPascals"][0] <= 2.5e9
    duration = base["durationSeconds"]
    assert advance(duration) == {**base, "elapsedSeconds": duration}
    client.call("game_set_covered_melt_profile", {"profile": "unavailable"}, expect_error=True)

    for profile, direction in (("load_first", 1), ("load_second", -1)):
        loaded = reset(profile)
        assert loaded["pressureDifferencePascals"] * direction > 0 and loaded["faceVelocityMetersPerSecond"] == 0
        assert loaded["transferredMassKilograms"] == loaded["transferredEnthalpyJoules"] == 0
        moved_mass = 1e-5 * min(base["massesKilograms"])
        prepared_receiver = 0 if direction == 1 else 1
        assert math.isclose(loaded["massesKilograms"][prepared_receiver] - base["massesKilograms"][prepared_receiver],
                            moved_mass, rel_tol=1e-10)
        client.call("game_step_covered_melt", {"seconds": 0}, expect_error=True)
        middle = advance(duration / 2)
        assert 0 < middle["pressureDifferencePascals"] * direction < loaded["pressureDifferencePascals"] * direction
        assert middle["faceVelocityMetersPerSecond"] * direction > 0 and middle["transferredMassKilograms"] * direction > 0
        end = advance(duration / 2)
        assert end["pressureDifferencePascals"] == 0 and end["elapsedSeconds"] == duration
        assert math.isclose(end["transferredMassKilograms"], direction * moved_mass, rel_tol=1e-12)
        donor = 0 if direction == 1 else 1
        donor_specific_enthalpy = loaded["enthalpiesJoules"][donor] / loaded["massesKilograms"][donor]
        assert math.isclose(end["transferredEnthalpyJoules"], direction * moved_mass * donor_specific_enthalpy, rel_tol=1e-12)
        for sample in (loaded, middle, end):
            for inventory in ("massesKilograms", "enthalpiesJoules"):
                assert math.isclose(math.fsum(sample[inventory]), math.fsum(base[inventory]), rel_tol=1e-15)
            for side, sign in ((0, -1), (1, 1)):
                for inventory, transfer in (("massesKilograms", "transferredMassKilograms"),
                                            ("enthalpiesJoules", "transferredEnthalpyJoules")):
                    assert math.isclose(sample[inventory][side], loaded[inventory][side] + sign * sample[transfer], rel_tol=1e-15)
            assert math.isclose(sample["kineticEnergyJoules"] + sample["compressionEnergyJoules"],
                                loaded["compressionEnergyJoules"], rel_tol=1e-12)
        client.call("game_step_covered_melt", {"seconds": 1}, expect_error=True)
        assert reset(profile) == loaded and advance(duration) == end
    print("Covered planetary melt passed direction, paired mass and enthalpy, mechanical energy and replay")


def verify_planet_lid(binary):
    year = 365.25 * 86400
    with open_game(binary, "--surface") as client:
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
    with subprocess.Popen([binary, "--mcp", "--free-surface-lab"], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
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


if __name__ == "__main__":
    executable = Path(sys.argv[1] if len(sys.argv) > 1 else ".out/app/derivean").resolve()
    verify_lab(executable)
    verify_live_lid(executable)
    verify_local_pressure(executable)
    verify_hydroelastic_channel(executable)
    verify_planet(executable)
    verify_planet_generation_boundary(executable)
    verify_planet_melt_transfer(executable)
    verify_split_clock_melt_endpoint(executable)
    verify_planet_lid(executable)
    verify_planet_events(executable)
    verify_backpressure_shutdown(executable, close_input=True)
    verify_backpressure_shutdown(executable, close_input=False)
