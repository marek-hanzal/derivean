"""Verify manual material exchanges against both sites of the same paused game."""

import math
import sys

from mcp_client import discover, open_game


def probe(client, site, **filters):
    arguments = dict(filters)
    for name, value in site.items():
        key = "voxel" + name[0].upper() + name[1:] if name.endswith("Degrees") else name
        arguments[key] = value
    return client.call("game_get_planet_cell", arguments)["volume"]


def quantities(record):
    version, balance = record["exactBalance"].split(":")
    assert version == "2" and len(balance) == 160
    return tuple(int.from_bytes(bytes.fromhex(balance[offset:offset + 32]), "big", signed=True)
                 for offset in range(0, 160, 32))


def verify_advected_fraction(profile):
    # Decode the integer mass quanta before division. Projecting each portion
    # to binary64 first can hide an entire insert when the background is large.
    total = advected = 0
    for portion in profile["portions"]:
        mass = quantities(portion)[0]
        total += mass
        side = portion["entrySide"]
        if side is not None:
            assert type(side) is int and 0 <= side < 6, side
            assert (portion["entryRadialIndex"] is not None) == (side < 4)
            advected += mass
        elif portion is profile["portions"][0] and portion["originAddress"] != profile["ownerAddress"]:
            advected += mass
    expected = advected / total
    actual = profile["advectedMassFraction"]
    # The display projects and sums each positive stock separately before division.
    tolerance = (2 * len(profile["portions"]) + 3) * math.ulp(1.)
    assert 0 <= actual <= 1 and math.isclose(actual, expected, rel_tol=tolerance), (actual, expected, tolerance)


def exact_stocks(client, cell):
    # The tilted source and its return fragment share two actual roots. Sum
    # their integer stocks directly so a kilogram-scale loss cannot hide in
    # the rounding error of a 10^17 kg planetary inventory.
    totals = [0] * 5
    for depth in (1499.875, 1500.125):
        profile = probe(client, {"cellIndex": cell, "depthMeters": depth})["materialProfile"]
        # A clipped acoustic pulse can carry uncompensated momentum in one owner.
        totals[1] += int(profile.get("acousticKineticEnergyCountHex", "0"), 16)
        for axis, encoded in enumerate(profile.get("acousticMomentumCountsHex", [])):
            totals[axis + 2] += int.from_bytes(bytes.fromhex(encoded), "big", signed=True)
        for portion in profile["portions"]:
            for index, value in enumerate(quantities(portion)):
                totals[index] += value
    return totals


def internal_contact_area(voxel, history):
    # Pressure can shrink the parcel inside the fixed probe and expose a ribbon of
    # host material. Only contacts between arriving owners belong to the carried cut.
    arrived = {event["recipient"]["identifier"] for event in history
               if event["recipient"]["centerMeters"] == voxel["centerMeters"]}
    shares = {index for index, share in enumerate(voxel["shares"])
              if any(owner["identifier"] in arrived for owner in share["owners"])}
    assert shares
    return math.fsum(contact["areaSquareMeters"] for contact in voxel["contacts"]
                     if contact["firstShare"] in shares and contact["secondShare"] in shares)


def check_exchange(client, cell, tilted, control_stocks):
    state = client.call("game_reset", {"seed": "42"})
    assert not state["running"] and not state["materialTransfers"]
    first = {"cellIndex": cell, "depthMeters": 1499.875}
    second = {"cellIndex": cell, "depthMeters": 1500.125}
    if tilted:
        first.update(depthMeters=1500, yawDegrees=13, pitchDegrees=21, rollDegrees=37)
        second.update(depthMeters=1500.25)

    command = {
        "worldRunIdentifier": state["worldRunIdentifier"],
        "snapshotRevision": state["snapshotRevision"],
        "durationSeconds": 1e-10,
        "transfer": {"first": first, "second": second},
    }
    assert len(state["chemistry"]["atomMoles"]) == 25
    before = [probe(client, site)["voxel"] for site in (first, second)]
    for field in ("snapshotRevision", "worldRunIdentifier", "durationSeconds"):
        client.call("game_transfer_material", dict(command, **{field: 0}), expect_error=True)
    assert client.call("game_get_state")["acceptedTicks"] == 0
    pending = client.call("game_transfer_material", command)
    if pending["status"] == "computing":
        assert pending["materialTransfers"] == [] and pending["elapsedSeconds"] == 0
    result = client.await_step()
    assert result["status"] == "ready" and not result["running"], result["status"]
    assert result["magmaOcean"]["initialStateOnly"] is False
    assert result["snapshotRevision"] == state["snapshotRevision"] + 1
    assert result["elapsedSeconds"] == command["durationSeconds"]
    assert result["acceptedTicks"] == result["completedTicks"] == 1
    client.call("game_transfer_material", command, expect_error=True)
    assert exact_stocks(client, cell) == control_stocks
    assert result["chemistry"]["gasStandardReference"] == state["chemistry"]["gasStandardReference"]
    history = result["materialTransfers"]
    assert history and all(event["clock"] == state["elapsedClock"] for event in history)
    for event in history:
        assert event["massKilograms"] > 0 and event["exactBalance"]
        identifier = event["recipient"]["identifier"]
        assert isinstance(identifier, str) and identifier.isdecimal()
        abroad = {"cellIndex": 0, "depthMeters": 750}
        assert probe(client, abroad)["transferHistory"] == []
        assert event in probe(client, abroad, historyPortionIdentifier=identifier)["transferHistory"]

    for source, site in zip(reversed(before), (first, second)):
        after = probe(client, site)
        assert after["transferHistory"] == history
        voxel = after["voxel"]
        profile = after["materialProfile"]
        verify_advected_fraction(profile)
        inserts = {event["recipient"]["identifier"] for event in history}
        assert all(part["entrySide"] is None for part in profile["portions"] if part["identifier"] in inserts)
        stocks = {entry["identifier"]: entry for entry in voxel["ownerStocks"]}
        for owner in voxel["centerMaterial"]["owners"]:
            oxygen = owner["oxygenBalanceMilligramsPerKilogram"]
            assert oxygen and oxygen == stocks[owner["identifier"]]["oxygenBalanceMilligramsPerKilogram"]
        assert profile["specificInternalEnergyJoulesPerKilogram"] == voxel["centerSpecificInternalEnergyJoulesPerKilogram"]
        assert all("impactHeatingJoules" not in portion for portion in profile["portions"])
        for key in ("volumeCubicMeters", "projectedMassKilograms", "projectedInternalEnergyJoules"):
            # A double-precision position at planet radius resolves about a nanometre.
            # Allow the corresponding uncertainty on the two faces of a 125 mm probe.
            expected = sum(share[key] for share in source["shares"])
            actual = sum(share[key] for share in voxel["shares"])
            assert math.isclose(actual, expected, rel_tol=1e-7), (site, key, actual, expected)
        expected = sum(contact["areaSquareMeters"] for contact in source["contacts"])
        actual = internal_contact_area(voxel, history)
        # A returning single parcel can acquire multiple owners across a root wall.
        if source["contacts"] or not tilted:
            assert math.isclose(actual, expected, rel_tol=1e-7), (site, actual, expected)
    if tilted:
        assert before[0]["contacts"] and probe(client, second)["voxel"]["contacts"]
    confirmed = probe(client, second)
    duplicate = dict(command, snapshotRevision=result["snapshotRevision"], transfer={"first": second, "second": second})
    client.call("game_transfer_material", duplicate)
    rejected = client.await_step()
    assert rejected["status"] == "failed"
    for field in ("elapsedClock", "snapshotRevision", "worldRunIdentifier", "materialTransfers"):
        assert rejected[field] == result[field], field
    assert probe(client, second) == confirmed
    assert exact_stocks(client, cell) == control_stocks
    client.call("game_step", {"seconds": command["durationSeconds"]})
    retry = client.await_step()
    assert retry["status"] == "ready" and retry["materialTransfers"] == history


def verify_pressure_response(client, cell):
    state = client.call("game_reset", {"seed": "42"})
    first, second = (dict(cellIndex=cell, depthMeters=depth) for depth in (750, 100000))
    client.call("game_transfer_material", dict(worldRunIdentifier=state["worldRunIdentifier"],
                                               snapshotRevision=state["snapshotRevision"], durationSeconds=1e-10,
                                               transfer=dict(first=first, second=second)))
    result = client.await_step()
    assert result["status"] == "ready"
    previous = {}
    for duration in (0, 1e-6):
        if duration:
            client.call("game_step", {"seconds": duration})
            result = client.await_step()
            assert result["status"] == "ready"
        for site, order, sign in ((first, "descending", 1), (second, "ascending", -1)):
            depth = site["depthMeters"]
            client.call("game_set_view", dict(layer="pressure-anomaly", depthMeters=depth))
            anomaly = "pressureAnomalyPascals"
            ranked = client.call("game_query_planet_cells", dict(field=anomaly, order=order, limit=1))
            assert ranked["snapshotRevision"] == result["snapshotRevision"] and ranked["depthMeters"] == depth
            extreme = ranked["cells"][0]
            profile = probe(client, site)["materialProfile"]
            assert extreme["cellIndex"] == cell and extreme["value"] == profile[anomaly]
            # The compressed parcel expands, while the other compresses.
            magnitude = sign * profile[anomaly]
            assert 0 < magnitude < previous.get(depth, math.inf)
            previous[depth] = magnitude


def verify_active_exchange(client, cell):
    state = client.call("game_reset", {"seed": "42"})

    def exchange(start, first, second, duration):
        client.call("game_transfer_material", dict(
            worldRunIdentifier=start["worldRunIdentifier"], snapshotRevision=start["snapshotRevision"],
            durationSeconds=duration, transfer=dict(first=dict(cellIndex=cell, depthMeters=first),
                                                    second=dict(cellIndex=cell, depthMeters=second))))
        result = client.await_step()
        assert result["status"] == "ready" and not result["running"], result["status"]
        assert result["snapshotRevision"] == start["snapshotRevision"] + 1
        assert result["worldRunIdentifier"] == start["worldRunIdentifier"]
        assert all(record["clock"] == start["elapsedClock"] for record in result["materialTransfers"])
        return result

    def profile(depth):
        return probe(client, dict(cellIndex=cell, depthMeters=depth))["materialProfile"]

    first = exchange(state, 750, 100000, 1e-5)
    incident = profile(100000.09)
    second = exchange(first, 100000.125, 100010, 1e-8)
    moved, = [event for event in second["materialTransfers"] if int(event["acousticKineticEnergyCountHex"], 16)]
    impulse = [int.from_bytes(bytes.fromhex(value), "big", signed=True)
               for value in moved["acousticMomentumCountsHex"]]
    # The inward rarefaction moves particles outward, parallel to the local vertical.
    assert sum(value * component for value, component in zip(impulse, moved["source"]["axes"][2])) > 0
    assert math.isclose(moved["recipient"]["depthMeters"], 100010, abs_tol=1e-8)
    carried = profile(100009.965)
    speed = "speedMetersPerSecond"
    pressure = "pressureAnomalyPascals"
    assert incident[pressure] < 0 and incident[speed] > 1
    assert math.isclose(carried[pressure], incident[pressure], abs_tol=1)
    assert math.isclose(carried[speed], incident[speed], abs_tol=1e-4)
    assert profile(100000.09)[speed] < 1e-4
    assert math.isclose(profile(99999.91)[speed], incident[speed], abs_tol=1e-4)


def verify_material_transfers(binary):
    with open_game(binary, "--generation-inspector") as client:
        assert "game_transfer_material" in discover(client)
        # Compare identical endpoints. Fluxes now change both stocks even without a transfer.
        client.call("game_reset", {"seed": "42"})
        client.call("game_step", {"seconds": 1e-10})
        assert client.await_step()["status"] == "ready"
        control_stocks = exact_stocks(client, 2681)
        for tilted in (False, True):
            check_exchange(client, 2681, tilted, control_stocks)
        verify_pressure_response(client, 2681)
        verify_active_exchange(client, 2681)
        print("Paused material exchanges, both probes and portion histories agree")


if __name__ == "__main__":
    verify_material_transfers(sys.argv[1])
