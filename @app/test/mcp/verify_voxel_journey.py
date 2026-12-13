"""Optional end-to-end comparison of production snapshots, separate from the fast suites."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from mcp_client import discover, open_game
from verify_checkpoint_mcp import compare, identify, save
from verify_material_transfer_mcp import exact_stocks, internal_contact_area, probe, quantities, verify_advected_fraction


def stocks(client, cell):
    # Both original owner volumes. A tilted cut intersects both of them.
    portions = {}
    for depth in (1499.875, 1500.125):
        profile = probe(client, dict(cellIndex=cell, depthMeters=depth))["materialProfile"]
        verify_advected_fraction(profile)
        for portion in profile["portions"]:
            assert portion["identifier"] not in portions
            portions[portion["identifier"]] = dict(portion, ownerAddress=profile["ownerAddress"])
    return portions


def advected_stocks(portions):
    # A manual insert allocates an identifier before the first flow step.
    # Compare independently allocated arrivals by physical route and origin.
    masses = {}
    for stock in portions.values():
        if stock["entrySide"] is not None:
            route = (stock["ownerAddress"], stock["entrySide"], stock["entryRadialIndex"], stock["originAddress"], stock["originEvent"])
            key = json.dumps(route, sort_keys=True)
            masses[key] = masses.get(key, 0) + quantities(stock)[0]
    return masses


def verify_debits(control, after, events, readings, totals):
    # Compare against a no-transfer pulse at the identical clock. The exchanged
    # parcels do pressure work before the caller can observe them.
    assert advected_stocks(control) == advected_stocks(after)
    expected = {key: quantities(stock)[0] for key, stock in control.items() if stock["entrySide"] is None}
    ambient = set(expected) | {key for key, stock in after.items() if stock["entrySide"] is not None}
    for event in events:
        source = event["source"]["identifier"]
        recipient = event["recipient"]["identifier"]
        amount = quantities(event)[0]
        expected[source] -= amount
        assert recipient not in expected
        expected[recipient] = amount
        for field in ("material", "version", "originAddress", "originEvent"):
            assert control[source][field] == event[field] == after[recipient][field]
        assert event["elementMassesKilograms"] == after[recipient]["elementMassesKilograms"]
        assert math.isclose(math.fsum(event["elementMassesKilograms"].values()), event["massKilograms"])
        assert event["externalWorkJoules"] == event["gravitationalEnergyChangeJoules"] + event["kineticEnergyChangeJoules"]
        assert not any(event["impulseKilogramMetersPerSecond"] + event["angularImpulseKilogramSquareMetersPerSecond"])
    balances = {key: quantities(stock) for key, stock in after.items()}
    assert expected == {key: balance[0] for key, balance in balances.items() if after[key]["entrySide"] is None}
    assert totals == list(map(sum, zip(*map(quantities, control.values()))))
    for reading in readings:
        assert reading["transferHistory"] == events
        voxel = reading["voxel"]
        identifiers = {owner["identifier"] for share in voxel["shares"] for owner in share["owners"]}
        owners = voxel["ownerStocks"]
        assert len(owners) == len(identifiers) and all(owner["identifier"] in identifiers for owner in owners)
        for owner in owners:
            assert quantities(owner) == balances[owner["identifier"]]
        arrived = {event["recipient"]["identifier"] for event in events
                   if event["recipient"]["centerMeters"] == voxel["centerMeters"]}
        assert arrived and arrived <= identifiers <= arrived | ambient


def coarsen(client, state, site):
    command = dict(identify(state), durationSeconds=1e-10, volume=site)
    client.call("game_coarsen_volume", command)
    result = client.await_step()
    assert result["status"] == "ready" and result["snapshotRevision"] == state["snapshotRevision"] + 1
    assert result["materialTransfers"] == state["materialTransfers"]
    assert result["elapsedSeconds"] == 2e-10 and result["completedTicks"] == result["acceptedTicks"] == 2
    return result


def verify_case(game, simulation, directory, cell, tilted):
    path = str(directory / "planet")
    first = dict(cellIndex=cell, depthMeters=1499.875)
    second = dict(cellIndex=cell, depthMeters=1500.125)
    if tilted:
        first.update(depthMeters=1500, yawDegrees=13, pitchDegrees=21, rollDegrees=37)
        second.update(depthMeters=1500.25)
    sites = (first, second)
    options = ("--generation-inspector", "--seed", "42")
    with open_game(game, *options) as control:
        discover(control)
        control.call("game_step", {"seconds": 1e-10})
        assert control.await_step()["status"] == "ready"
        before = stocks(control, cell)
        control.call("game_step", {"seconds": 1e-10})
        untouched = control.await_step()
        assert untouched["status"] == "ready" and not untouched["materialTransfers"]
        baseline = stocks(control, cell)
    with open_game(game, *options, "--save-checkpoint", path, "--resident-blocks", "1") as client:
        assert "game_coarsen_volume" in discover(client)
        state = client.call("game_get_state")
        command = dict(identify(state), durationSeconds=1e-10, transfer=dict(first=first, second=second))
        client.call("game_transfer_material", command)
        refined = client.await_step()
        assert refined["status"] == "ready"
        readings = [probe(client, site) for site in sites]
        assert len(readings[1]["voxel"]["parts"]) == 4 and readings[1]["address"]["horizontalLevel"] == 1
        after = stocks(client, cell)
        events = refined["materialTransfers"]
        verify_debits(before, after, events, readings, exact_stocks(client, cell))
        save(client, refined)
        client.call("game_step", {"seconds": 1e-10})
        reference = client.await_step()
        assert reference["status"] == "ready" and reference["elapsedClock"] == untouched["elapsedClock"]
        unmerged = [probe(client, site) for site in sites]
        unmerged_stocks = stocks(client, cell)
    query = [simulation, "--load-checkpoint", path, "--resident-blocks", "1", "--cell", str(cell)]
    output = subprocess.check_output([*query, "--depth", str(second["depthMeters"]), "--at", "0.0000000002s",
                                      "--coarsen", json.dumps(second)])
    with open_game(game, "--generation-inspector", "--load-checkpoint", path, "--save-checkpoint", path,
                   "--resident-blocks", "1") as client:
        discover(client)
        current = client.call("game_get_state")
        compare(refined, current)
        for index in (1, 0):
            assert readings[index] == probe(client, sites[index])
        assert client.call("game_get_state")["checkpoint"]["evictions"] > 0
        for invalid in (dict(snapshotRevision=state["snapshotRevision"]), dict(volume=dict(second, yawDegrees=0))):
            request = dict(identify(current), durationSeconds=1e-10, volume=second)
            request.update(invalid)
            client.call("game_coarsen_volume", request, expect_error=True)
        final = coarsen(client, current, second)
        merged = [probe(client, site) for site in sites]
        assert len(merged[1]["voxel"]["parts"]) == 1 and merged[1]["address"]["horizontalLevel"] == 0
        assert stocks(client, cell) == unmerged_stocks
        for previous, result in zip(unmerged, merged):
            for field in ("shares", "contacts", "components", "ownerStocks"):
                assert previous["voxel"][field] == result["voxel"][field], field
        verify_debits(baseline, unmerged_stocks, final["materialTransfers"], merged, exact_stocks(client, cell))
        standalone = json.loads(output)
        assert standalone["volume"] == merged[1] and standalone["observedClock"] == final["elapsedClock"]
        assert standalone["snapshotRevision"] == final["snapshotRevision"]
        assert standalone["materialTransfers"] == events
        save(client, final)
    with open_game(game, *options) as uninterrupted:
        discover(uninterrupted)
        uninterrupted.call("game_transfer_material", dict(command, **identify(uninterrupted.call("game_get_state"))))
        direct = coarsen(uninterrupted, uninterrupted.await_step(), second)
        compare(final, direct)
        assert [probe(uninterrupted, site) for site in sites] == merged
    with open_game(game, "--generation-inspector", "--load-checkpoint", path, "--resident-blocks", "1") as restored:
        discover(restored)
        compare(final, restored.call("game_get_state"))
        for index in (1, 0):
            assert probe(restored, sites[index]) == merged[index]
        assert stocks(restored, cell) == unmerged_stocks
        # Already at the root. Reject the entire second merge, including its clock advance.
        restored.call("game_coarsen_volume", dict(identify(restored.call("game_get_state")), durationSeconds=1e-10,
                                                  volume=second))
        rejected = restored.await_step()
        assert rejected["status"] == "failed"
        compare(final, rejected)
        assert [probe(restored, site) for site in sites] == merged
    voxel = merged[1]["voxel"]
    area = internal_contact_area(voxel, events)
    assert (area > 0) == tilted
    print(cell, "tilted" if tilted else "straight", "4 -> 1", "owners",
          [(record["identifier"], record["massKilograms"]) for record in voxel["ownerStocks"]],
          "area", area, "m², work", math.fsum(event["externalWorkJoules"] for event in events), "J")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=Path(sys.argv[1]).resolve().parent) as temporary:
        for rotated in (False, True):
            verify_case(sys.argv[1], sys.argv[2], Path(temporary), 2681, rotated)
