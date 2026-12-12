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
    assert version == "1" and len(balance) == 160
    return tuple(int.from_bytes(bytes.fromhex(balance[offset:offset + 32]), "big", signed=True)
                 for offset in range(0, 160, 32))


def exact_stocks(client, cell):
    # The tilted source and its return fragment share two actual roots. Sum
    # their integer stocks directly so a kilogram-scale loss cannot hide in
    # the rounding error of a 10^17 kg planetary inventory.
    totals = [0] * 5
    for depth in (1499.875, 1500.125):
        profile = probe(client, {"cellIndex": cell, "depthMeters": depth})["materialProfile"]
        for portion in profile["portions"]:
            for index, value in enumerate(quantities(portion)):
                totals[index] += value
    return totals


def check_exchange(client, count, cell, tilted):
    state = client.call("game_reset", {"seed": "42", "cellCount": count})
    assert not state["running"] and not state["materialTransfers"]
    first = {"cellIndex": cell, "depthMeters": 1499.875}
    second = {"cellIndex": cell, "depthMeters": 1500.125}
    if tilted:
        first.update(depthMeters=1500, yawDegrees=13, pitchDegrees=21, rollDegrees=37)
        second.update(depthMeters=1500.25)

    command = {
        "worldRunIdentifier": state["worldRunIdentifier"],
        "snapshotRevision": state["snapshotRevision"],
        "durationSeconds": 1,
        "transfer": {"first": first, "second": second},
    }
    initial_stocks = exact_stocks(client, cell)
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
    assert result["elapsedSeconds"] == result["acceptedTicks"] == result["completedTicks"] == 1
    client.call("game_transfer_material", command, expect_error=True)
    assert exact_stocks(client, cell) == initial_stocks
    assert result["chemistry"]["gasStandardReference"] == state["chemistry"]["gasStandardReference"]
    history = result["materialTransfers"]
    assert history and all(event["clock"] == result["elapsedClock"] for event in history)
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
        stocks = {entry["identifier"]: entry for entry in voxel["ownerStocks"]}
        for owner in voxel["centerMaterial"]["owners"]:
            oxygen = owner["oxygenBalanceMilligramsPerKilogram"]
            assert oxygen and oxygen == stocks[owner["identifier"]]["oxygenBalanceMilligramsPerKilogram"]
        assert profile["specificEnthalpyJoulesPerKilogram"] == voxel["centerSpecificEnthalpyJoulesPerKilogram"]
        assert all("impactHeatingJoules" not in portion for portion in profile["portions"])
        for key in ("volumeCubicMeters", "projectedMassKilograms", "projectedEnthalpyJoules"):
            # A double-precision position at planet radius resolves about a nanometre.
            # Allow the corresponding uncertainty on the two faces of a 125 mm probe.
            expected = sum(share[key] for share in source["shares"])
            actual = sum(share[key] for share in voxel["shares"])
            assert math.isclose(actual, expected, rel_tol=1e-7), (site, key, actual, expected)
        expected = sum(contact["areaSquareMeters"] for contact in source["contacts"])
        actual = sum(contact["areaSquareMeters"] for contact in voxel["contacts"])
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
    assert exact_stocks(client, cell) == initial_stocks
    client.call("game_step", {"seconds": 1})
    retry = client.await_step()
    assert retry["status"] == "ready" and retry["materialTransfers"] == history


def verify_material_transfers(binary):
    with open_game(binary, "--generation-inspector") as client:
        assert "game_transfer_material" in discover(client)
        for count, cell in ((10584, 2681), (2646, 668)):
            for tilted in (False, True):
                check_exchange(client, count, cell, tilted)
        print("Paused material exchanges, both probes and portion histories agree on both grids")


if __name__ == "__main__":
    verify_material_transfers(sys.argv[1])
