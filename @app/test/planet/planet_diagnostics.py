"""Check the public diagnostics cursor and the independent archive inventory."""

import math
import statistics
import sys
import time

from diagnostic_archives import close_inventory
from restart_storage import boundary

TOOL = "game_get_planet_diagnostics"
CURSOR_FIELDS = ("runIdentity", "revision", "timeMode")
CONFIGURATION_FIELDS = ("seed", "surfaceRefinements", "mixingAmplitude", "initializationVersion", "stepCount")


def cursor(state):
    return {field: state[field] for field in CURSOR_FIELDS}


def same_boundary(observation, state):
    expected = boundary(state)
    for field in expected:
        assert observation[field] == expected[field], (field, observation, expected)


def unavailable(group):
    assert group["availability"] == "unavailable" and group["reason"].strip(), group


def checked_unsigned(value):
    assert isinstance(value, str) and value.isascii() and value.isdecimal(), value
    assert str(int(value)) == value and int(value) < 2**64, value
    return int(value)


class Diagnostic:
    def __init__(self):
        self.current = None
        self.round_trips = []

    def read(self, game, previous=None):
        arguments = {} if previous is None else {"previous": previous}
        began = time.monotonic()
        result = game.client.call(TOOL, arguments)
        duration = time.monotonic() - began
        self.round_trips.append(duration)
        game.record(tool=TOOL, arguments=arguments, result=result, roundTripSeconds=duration)
        return result

    def worldless(self, game):
        for previous in (None, {"runIdentity": "1", "revision": "1", "timeMode": "deepTime"}):
            result = self.read(game, previous)
            assert result["worldAvailable"] is False, result
            assert {"cursor", "instant", "configuration"}.isdisjoint(result), result
            unavailable(result["lastInterval"])
            assert result["continuity"] == {"status": "gap", "reason": "noWorld"}, result

    def timings(self):
        observations, self.round_trips = self.round_trips, []
        return {"reads": len(observations), "medianSeconds": statistics.median(observations),
                "maximumSeconds": max(observations)}

    def check_instant(self, result, state):
        assert result["worldAvailable"] is True and result["cursor"] == cursor(state), (result, state)
        for field in CONFIGURATION_FIELDS:
            assert result["configuration"][field] == state[field], (field, result, state)
        assert result["configuration"]["initialPointCount"] == str(state["initialPointCount"]), (result, state)
        for field in ("step", "elapsedSeconds"):
            assert result["instant"][field] == state[field], (field, result, state)
        self.current = result

    def interval(self, result, state, previous=None, previous_report=None):
        interval = result["lastInterval"]
        if previous is None:
            unavailable(interval)
            assert {"start", "end", "execution"}.isdisjoint(interval), interval
            return
        assert interval["availability"] == "available", interval
        same_boundary(interval["end"], state)
        same_boundary(interval["start"], previous)
        assert interval["materialVolumesBefore"] == str(previous["pointCount"]), interval
        assert interval["materialVolumesAfter"] == str(state["pointCount"]), interval
        execution = interval["execution"]
        assert execution["availability"] == "available" and execution["scope"] == "committedRootExecution", execution
        counts = {field: checked_unsigned(value) for field, value in execution.items() if field not in ("scope", "availability")}
        assert counts["acceptedIntervals"] > 0, counts
        assert counts["refinedParents"] == state["pointCount"] - previous["pointCount"], counts
        assert counts["spatialRepairs"] == int(counts["refinedParents"] > 0), counts
        for field, reason in (
            ("contactTransfers", "mechanismInactive"),
            ("externalWork", "mechanismInactive"),
            ("subintervalBalances", "evidenceNotRetained"),
            ("spatialPrecision", "errorEstimateNotRetained"),
        ):
            assert interval[field] == {"availability": "unavailable", "reason": reason}, (field, interval)
        start_estimate = None
        if previous_report and previous_report["cursor"] == cursor(previous):
            start_estimate = potential_estimate(previous_report)
        self.check_potential_change(result, start_estimate, counts["refinedParents"])

    def check_potential_change(self, result, start, refined_parents):
        change = result["lastInterval"]["gravitationalPotentialEnergyChange"]
        assert change["availability"] == "available" and change["valueKind"] == "numericalEstimateDifference", change
        assert change["scope"] == "wholePlanetS05SourceEndpoints" and change["quantityKind"] == "endMinusStart", change
        joules = change["joules"]
        allowance = change["remapAllowanceJoules"]
        if refined_parents:
            assert 0 < allowance < math.inf and abs(joules) <= allowance, change
            if start is not None:
                # The independently stated bound in docs/planet-adaptation.md applies to the start estimate.
                expected_allowance = (2e-4 + 1e-10 + 1024 * sys.float_info.epsilon) * abs(start)
                close_inventory("S05 remap", "allowance J", allowance, expected_allowance)
        else:
            assert joules == 0 and allowance is None, change
        if start is not None:
            assert joules == potential_estimate(result) - start, (change, start, potential_estimate(result))

    def boundary(self, game, state, previous=None):
        previous_report = self.current
        result = self.read(game, None if previous is None else cursor(previous))
        self.check_instant(result, state)
        if previous is None:
            assert result["continuity"]["status"] == "untracked", result
            self.interval(result, state)
            assert result["lastInterval"]["reason"] == "initialBoundary", result
        elif previous["timeMode"] != state["timeMode"]:
            assert previous["revision"] == state["revision"] and previous["elapsedSeconds"] == state["elapsedSeconds"]
            assert result["continuity"] == {"status": "gap", "reason": "timeModeChanged"}, result
            self.interval(result, state)
            assert result["lastInterval"]["reason"] == "dayTimeBoundary", result
        else:
            assert result["continuity"]["status"] == "adjacent", result
            self.interval(result, state, previous, previous_report)
        repeated = self.read(game, result["cursor"])
        assert repeated == {**result, "continuity": {"status": "unchanged"}}, (result, repeated)

    def gap(self, game, state, previous, reason, interval_start):
        result = self.read(game, previous)
        self.check_instant(result, state)
        assert result["continuity"] == {"status": "gap", "reason": reason}, result
        self.interval(result, state, interval_start)
        return result

    def bad_cursors(self, game, state, earlier, interval_start):
        current = cursor(state)
        malformed = (
            {key: value for key, value in current.items() if key != "revision"},
            {**current, "revision": "-1"},
            {**current, "revision": str(2**64)},
            {**current, "timeMode": "future"},
            "not an object",
        )
        for candidate in malformed:
            game.reject(TOOL, previous=candidate)
        ahead = {**current, "revision": str(int(current["revision"]) + 1)}
        expected = self.current
        for previous, reason in ((ahead, "cursorAhead"), (cursor(earlier), "revisionsSkipped")):
            actual = self.gap(game, state, previous, reason, interval_start)
            assert actual["instant"] == expected["instant"] and actual["lastInterval"] == expected["lastInterval"]

    def restored(self, game, state, prior_run):
        self.gap(game, state, cursor(prior_run), "runChanged", None)
        without_cursor = self.read(game)
        self.check_instant(without_cursor, state)
        assert without_cursor["continuity"]["status"] == "untracked", without_cursor
        self.interval(without_cursor, state)
        assert without_cursor["lastInterval"]["reason"] == "restoredBoundary", without_cursor
        older = {**cursor(state), "revision": str(int(state["revision"]) - 1)}
        self.gap(game, state, older, "noConfirmedInterval", None)

    def replaced(self, game, state, prior_run):
        result = self.gap(game, state, cursor(prior_run), "runChanged", None)
        assert result["lastInterval"]["reason"] == "initialBoundary", result

    def inventory(self, name, reference, previous=None):
        assert self.current["instant"]["elapsedSeconds"] == reference["elapsedSeconds"], (name, self.current)
        observed = self.current["instant"]["inventory"]
        material = observed["material"]
        assert material["availability"] == "available", (name, material)
        assert material["materialOwnerCount"] == str(reference["pointCount"]), (name, material)
        for field in ("massKilograms", "internalEnergyJoules"):
            close_inventory(name, field, material[field], reference[field])
        actual_components = component_masses(material["componentMasses"])
        assert actual_components.keys() == reference["componentMasses"].keys(), (name, actual_components, reference)
        for key, expected_mass in reference["componentMasses"].items():
            close_inventory(name, f"component {key} kg", actual_components[key], expected_mass)

        motion = observed["homogeneousMotion"]
        assert motion["availability"] == "available" and motion["angularMomentumOriginMeters"] == [0, 0, 0], motion
        for group, field in (
            (material, "linearMomentumKilogramMetersPerSecond"),
            (motion, "angularMomentumKilogramMetersSquaredPerSecond"),
        ):
            assert group[field] == reference[field], (name, field, group[field], reference[field])
        close_inventory(name, "resolved kinetic J", motion["kineticEnergyJoules"], reference["kineticEnergyJoules"])
        check_thermodynamics(observed["thermodynamics"], reference["massKilograms"])
        potential_estimate(self.current)
        if previous is not None and self.current["lastInterval"]["availability"] == "available":
            compare_delta(name, self.current["lastInterval"]["endpointBalance"], reference, previous)


def potential_estimate(result):
    gravity = result["instant"]["inventory"]["gravitationalPotentialEnergy"]
    assert gravity["availability"] == "available" and gravity["valueKind"] == "numericalEstimate", gravity
    assert math.isfinite(gravity["joules"]) and gravity["joules"] < 0, gravity
    return gravity["joules"]


def component_masses(records):
    keys = [record["component"] for record in records]
    assert all(type(key) is int and 0 <= key < 2**32 for key in keys), records
    assert keys == sorted(set(keys)), records
    return dict(zip(keys, (record["massKilograms"] for record in records)))


def check_thermodynamics(thermodynamics, total_mass):
    assert thermodynamics["availability"] == "available", thermodynamics
    assert thermodynamics["scope"] == "committedOccupiedVolumeEstimates", thermodynamics
    assert thermodynamics["valueKind"] == "modelEstimate", thermodynamics
    assert thermodynamics["measurementOrExtrapolation"] == {"availability": "unavailable", "reason": "provenanceNotRetained"}
    close_inventory("thermodynamics", "coveredMassKilograms", thermodynamics["coveredMassKilograms"], total_mass)
    for variable in ("temperatureKelvin", "pressurePascals"):
        reported = thermodynamics[variable]
        assert 0 < reported["minimum"] <= reported["massWeightedMean"] <= reported["maximum"], reported
    fraction = thermodynamics["liquidMassFraction"]
    assert 0 <= fraction <= 1, thermodynamics
    close_inventory("thermodynamics", "liquidMassFraction", fraction,
                    thermodynamics["liquidMassKilograms"] / thermodynamics["coveredMassKilograms"])


def compare_delta(name, balance, current, previous):
    assert balance["availability"] == "available", (name, balance)
    assert balance["scope"] == "wholePlanetHomogeneousMaterialEndpoints" and balance["quantityKind"] == "endMinusStart"
    assert balance["angularMomentumOriginMeters"] == [0, 0, 0], balance
    components = component_masses(balance["componentMassChanges"])
    assert components.keys() == current["componentMasses"].keys() == previous["componentMasses"].keys(), balance
    for component, actual in components.items():
        end, start = current["componentMasses"][component], previous["componentMasses"][component]
        close_inventory(name, f"component {component} delta kg", actual, end - start, scale=abs(end) + abs(start))
    for field in ("internalEnergyJoules", "kineticEnergyJoules"):
        end, start = current[field], previous[field]
        wire_field = "resolvedKineticEnergyJoules" if field == "kineticEnergyJoules" else field
        close_inventory(name, wire_field, balance[wire_field], end - start, scale=abs(end) + abs(start))
    for field in ("linearMomentumKilogramMetersPerSecond", "angularMomentumKilogramMetersSquaredPerSecond"):
        expected = [end - start for end, start in zip(current[field], previous[field])]
        assert balance[field] == expected, (name, field, balance[field], expected)
