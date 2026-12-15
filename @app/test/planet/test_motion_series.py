"""Small independent socket-log controls for the motion observer. No planet or device."""

from fractions import Fraction
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from boundaries import DEEP_TIME_SECONDS, SHORT_STEP_COUNT
from planet_diagnostics import TOOL
from plot_motion import OUTPUT, chart, collect, compare_mixing, panel, plot
from readings import FIRST


def reading(revision, *, previous=None, day_seconds=None, run="1", work=None, speed=0.0, gap=False):
    step = min(revision - 1, SHORT_STEP_COUNT)
    seconds = Fraction(step * DEEP_TIME_SECONDS, SHORT_STEP_COUNT) + (day_seconds or 0)
    mode = "deepTime" if day_seconds is None else "dayTime"
    identity = {"revision": str(revision), "timeMode": mode, "runIdentity": run}
    continuity = {"status": "untracked"}
    reason = "dayTimeBoundary" if day_seconds is not None else "initialBoundary"
    interval = {"availability": "unavailable", "reason": reason if run == "1" else "restoredBoundary"}
    arguments = {}
    if previous:
        before = previous["result"]
        arguments["previous"] = before["cursor"]
        continuity = {"status": "gap", "reason": "revisionsSkipped"} if gap else {"status": "adjacent"}
        opening = {**before["cursor"], "elapsedSeconds": before["instant"]["elapsedSeconds"]}
        if gap:
            opening.update(revision=str(revision - 1), elapsedSeconds=str(Fraction((step - 1) * DEEP_TIME_SECONDS, SHORT_STEP_COUNT)))
        interval = {"availability": "available", "start": opening, "motion": {"work": work or {}}}
    inventory = {"motion": {"cornerVelocityMetersPerSecond": {"magnitude": speed}}}
    return {"tool": TOOL, "arguments": arguments, "result": {
        "worldAvailable": True, "cursor": identity, "continuity": continuity, "lastInterval": interval,
        "instant": {"step": str(step), "elapsedSeconds": str(seconds), "inventory": inventory},
        "configuration": {"seed": "42", "initialPointCount": "200", "mixingAmplitude": 0.01, "stepCount": str(SHORT_STEP_COUNT)},
    }}


def controls():
    initial = reading(1)
    # Opposite owner work +7 J and -7 J, as in docs/motion-monitor.md.
    active = reading(2, previous=initial, speed=3, work={"gravityWorkJoules": 0, "absoluteGravityWorkJoules": 14})
    quiet = {"gravityWorkJoules": 0, "absoluteGravityWorkJoules": 0}
    settled = reading(3, previous=active, work=quiet)
    failed = {"tool": "game_get_state", "result": {**active["result"]["cursor"], "elapsedSeconds": "10",
              "worldAvailable": True, "phase": "failed", "error": "control stopped"}}
    return {
        "settled": [initial, active, settled, reading(4, previous=settled, work=quiet)],
        "missing": [initial, active, reading(5, previous=active, work=quiet, gap=True)],
        "stopped": [initial, active, failed, {**active, "result": {**active["result"], "continuity": {"status": "unchanged"}}}],
    }


class MotionSeriesTests(unittest.TestCase):
    def series(self, name):
        groups, notices = collect([{"instance": name}, *controls()[name]], FIRST)
        (key,) = groups
        return groups[key], panel(key, groups[key]), notices

    def test_settled_after_opposing_work(self):
        samples, plotted, notices = self.series("settled")
        self.assertEqual(notices, [])
        self.assertEqual([item.seconds for item in samples], [0, 10, 20, 30])
        self.assertEqual([item.quantities()["Gravity work · J"] for item in samples], [None, 0, 0, 0])
        self.assertEqual([item.quantities()["Sum of absolute gravity work · J"] for item in samples], [None, 14, 0, 0])
        self.assertIn("30 s · 0", plotted)

    def test_gap_retains_only_latest_receipt(self):
        samples, plotted, notices = self.series("missing")
        self.assertEqual([item.adjacent for item in samples], [False, True, False])
        self.assertEqual(plotted.count("<line "), 1)
        self.assertIn("30 → 40", plotted)
        self.assertIn("revisionsSkipped", plotted)
        self.assertEqual(notices, [])

    def test_failure_retains_boundary_without_repeating_work(self):
        samples, plotted, notices = self.series("stopped")
        self.assertEqual([item.seconds for item in samples], [0, 10])
        self.assertEqual(plotted.count("10 s · 14"), 1)
        self.assertIn("control stopped", notices[0])
        self.assertIn("same commit at 10 s · failed", notices[1])

    def test_window_requires_samples_and_filters_notices(self):
        OUTPUT.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=OUTPUT) as folder:
            directory = Path(folder)
            build = {"positionMeters": FIRST, "revision": "control", "platform": "offline"}
            (directory / "build.json").write_text(json.dumps(build))
            sessions = controls()
            # A failed state can be reported even if the diagnostic read never arrived.
            failure = sessions["stopped"][2]["result"]
            sessions["unread"] = [{"tool": "game_get_state", "result": {**failure, "revision": "7", "elapsedSeconds": "60"}}]
            for name, events in sessions.items():
                (directory / name).mkdir()
                lines = [json.dumps(event) for event in [{"instance": name}, *events]]
                (directory / name / "observations.jsonl").write_text("\n".join(lines))
            with self.assertRaisesRegex(ValueError, "No observations"):
                plot(directory, (50, 60))
            self.assertFalse((directory / "window.html").exists())
            self.assertNotIn("failed", plot(directory, (20, 30)).read_text())
            self.assertIn("control stopped", plot(directory, (10, 10)).read_text())

    def test_clock_origin_and_identity(self):
        revision = SHORT_STEP_COUNT + 1
        final = reading(revision)
        entry = reading(revision, day_seconds=0)
        first = reading(revision + 1, day_seconds=Fraction(1, 128), previous=entry)
        second = reading(revision + 2, day_seconds=Fraction(2, 128), previous=first)
        loaded = reading(revision, run="2")
        groups, _ = collect([{"instance": "one"}, final, entry, first, second, loaded, {"instance": "two"}, final], FIRST)
        self.assertEqual(len(groups), 4)
        samples = groups[("one", "1", "dayTime")]
        self.assertIn('cx="150.0"', chart("time", samples, [0, 1, 2]))
        self.assertNotIn("<line ", chart("missing", samples, [0, None, 2]))

    def test_mixing_comparison_keeps_vacuum_and_checks_configuration(self):
        mixed, _, _ = self.series("settled")
        control, _, _ = self.series("settled")
        routes = {"single": mixed, "unmixed": control}
        for sample in control:
            sample.report["configuration"]["mixingAmplitude"] = 0
            sample.reading = {"occupied": False}
        mixed[0].reading = {"occupied": True, "point": 0, "velocityMetersPerSecond": [0, 0, 0]}
        comparison = compare_mixing(routes)
        self.assertIn("<td>0.0</td>", comparison)
        self.assertIn("<td>—</td>" * 3, comparison)
        control[0].report["configuration"]["seed"] = "43"
        with self.assertRaises(ValueError):
            compare_mixing(routes)

    def test_missing_world_and_stale_query(self):
        missing = {"tool": TOOL, "result": {"worldAvailable": False}}
        query = {"tool": "game_query", "result": {"runIdentity": "1", "revision": "2", "timeMode": "deepTime",
                 "elapsedSeconds": "10", "reading": {"positionMeters": FIRST, "occupied": True, "pressurePascals": 42}}}
        groups, notices = collect([{"instance": "one"}, missing, reading(1), query], FIRST)
        self.assertIn("no physical time", notices[0])
        self.assertIsNone(groups[("one", "1", "deepTime")][0].reading)


if __name__ == "__main__":
    unittest.main()
