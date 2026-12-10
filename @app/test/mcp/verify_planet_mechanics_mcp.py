"""MCP verification for covered melt transfer and solid lid fracture mechanics."""

import math

from mcp_client import discover, open_game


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
