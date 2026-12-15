"""Plot a physical time window from saved MCP sessions without running the game."""

from __future__ import annotations

from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction
from html import escape
import json
import math
from pathlib import Path

from motion_balance import CORNER
from motion_material import VELOCITY
from planet_diagnostics import TOOL, cursor
from verify_restart import OUTPUT


@dataclass
class Sample:
    line: int
    report: dict
    seconds: Fraction
    adjacent: bool
    reading: dict | None = None

    def site_speed(self):
        velocity = (self.reading or {}).get(VELOCITY)
        return math.hypot(*velocity) if velocity is not None else None

    def quantities(self):
        inventory = self.report["instant"]["inventory"]
        interval = self.report["lastInterval"]
        motion = interval.get("motion", {})
        work = motion.get("work", {})
        balance = motion.get("balance", {})
        site = self.reading or {}
        return {
            "Peak corner speed · m/s": inventory.get("motion", {}).get(CORNER, {}).get("magnitude"),
            "Site speed · m/s": self.site_speed(),
            "Site pressure · Pa": site.get("pressurePascals"),
            "Kinetic energy · J": inventory.get("resolvedMotion", {}).get("kineticEnergyJoules"),
            "Largest corner chord · m": motion.get("maximumCornerDisplacement", {}).get("distanceMeters"),
            "Change in kinetic energy · J": interval.get("endpointBalance", {}).get("resolvedKineticEnergyJoules"),
            "Pressure work · J": work.get("pressureWorkJoules"),
            "Sum of absolute pressure work · J": work.get("absolutePressureWorkJoules"),
            "Gravity work · J": work.get("gravityWorkJoules"),
            "Sum of absolute gravity work · J": work.get("absoluteGravityWorkJoules"),
            "Motion energy residual · J": balance.get("energyResidualJoules"),
            "Motion energy allowance · J": balance.get("energyAllowanceJoules"),
        }


def in_window(elapsed, window):
    return window is None or (elapsed is not None and window[0] <= elapsed <= window[1])


def collect(events, position, window=None):
    """The instance, run and clock mode scope every cursor, including across restores."""
    groups = {}
    notices = []

    def notice(elapsed, message):
        if in_window(elapsed, window):
            notices.append(message)

    instance = previous = state = None
    for line, event in enumerate(events, 1):
        if "instance" in event:
            instance, previous, state = event["instance"], None, None
        result = event.get("result", {})
        tool = event.get("tool")
        if tool == "game_get_state":
            state = result if result["worldAvailable"] else None
            if result.get("phase") == "failed":
                elapsed = Fraction(state["elapsedSeconds"]) if state else None
                boundary = f"{elapsed} s" if state else "unavailable"
                notice(elapsed, f'Line {line} · failed · last commit {boundary} · {result["error"]}')
        if result.get("worldAvailable") is False:
            previous = None
            if tool == TOOL:
                notice(None, f"Line {line} · no world, no physical time")
            continue
        if tool == "game_query" and previous and result:
            reading = result["reading"]
            if (cursor(result) == previous.report["cursor"] and Fraction(result["elapsedSeconds"]) == previous.seconds
                    and reading["positionMeters"] == position):
                previous.reading = reading
        if tool != TOOL or not result:
            continue
        if instance is None:
            raise ValueError(f"Missing MCP instance before diagnostics on line {line}")
        identity = result["cursor"]
        key = (instance, identity["runIdentity"], identity["timeMode"])
        samples = groups.setdefault(key, [])
        if samples and samples[-1].report["cursor"] == identity:
            phase = state["phase"] if state and cursor(state) == identity else "phase unknown"
            notice(samples[-1].seconds, f"Line {line} · same commit at {samples[-1].seconds} s · {phase}")
            continue
        start = result["lastInterval"].get("start")
        adjacent = bool(previous and samples and previous is samples[-1] and start
                        and result["continuity"]["status"] == "adjacent"
                        and event["arguments"].get("previous") == cursor(start) == previous.report["cursor"]
                        and Fraction(start["elapsedSeconds"]) == previous.seconds)
        previous = Sample(line, result, Fraction(result["instant"]["elapsedSeconds"]), adjacent)
        samples.append(previous)
    return groups, notices


def chart(title, samples, values):
    available = [value for value in values if value is not None]
    if not available:
        return ""
    low, high = min(available), max(available)
    origin = samples[0].seconds
    span = samples[-1].seconds - origin
    marks = []
    previous = None
    for sample, value in zip(samples, values):
        if value is None:
            previous = None
            continue
        # Subtract exact clocks before projection. A Day Time tick can be much smaller than one absolute-time ulp.
        horizontal = 8 + 284 * float((sample.seconds - origin) / span) if span else 150
        vertical = 82 - 74 * (value - low) / (high - low) if high != low else 45
        if previous and sample.adjacent:
            marks.append(f'<line x1="{previous[0]}" y1="{previous[1]}" x2="{horizontal}" y2="{vertical}"/>')
        marks.append(f'<circle cx="{horizontal}" cy="{vertical}" r="3"><title>{sample.seconds} s · {value}</title></circle>')
        previous = horizontal, vertical
    limits = f"{low} … {high}" if low != high else str(low)
    ticks = f"<span>+0 s</span><span>+{span} s</span>" if span else "<span>Single boundary</span>"
    return (f'<figure><b>{title}</b><div>{limits}</div><svg viewBox="0 0 300 90">{"".join(marks)}</svg>'
            f'<footer>{ticks}</footer></figure>')


def table_row(fields):
    return "<tr>" + "".join(f'<td>{escape(str(value)) if value is not None else "—"}</td>' for value in fields) + "</tr>"


def row(sample):
    report = sample.report
    interval = report["lastInterval"]
    continuity = report["continuity"]
    motion = interval.get("motion", {})
    peak = motion.get("maximumCornerDisplacement", {})
    site = sample.reading
    owner = "unread" if site is None else site["point"] if site["occupied"] else "vacuum"
    coverage = f'{interval["start"]["elapsedSeconds"]} → {sample.seconds}' if "start" in interval else interval["reason"]
    location = f'{peak["point"]} / {peak["corner"]}' if "point" in peak else peak.get("reason", "—")
    fields = (sample.seconds, report["instant"]["step"], report["cursor"]["revision"],
              continuity.get("reason", continuity["status"]),
              coverage, motion.get("substeps", "—"), motion.get("rejectedSubsteps", "—"), owner, location, sample.line)
    return table_row(fields)


def panel(key, samples):
    instance, run, mode = key
    configuration = samples[0].report["configuration"]
    unavailable = sorted({f'{key} · {value["reason"]}' for sample in samples
                          for key, value in sample.report["lastInterval"].items()
                          if isinstance(value, dict) and value.get("availability") == "unavailable"})
    columns = [sample.quantities() for sample in samples]
    plots = "".join(chart(title, samples, [column[title] for column in columns]) for title in columns[0])
    return f"""
<h3>{escape(instance)} · run {escape(run)} · {escape(mode)}</h3>
<p>Seed {configuration["seed"]} · mixing {configuration["mixingAmplitude"]} ·
{configuration["initialPointCount"]} initial volumes · N = {configuration["stepCount"]}</p>
<p>Time from {samples[0].seconds} s · interval totals at closing time · individual vertical ranges</p>
<section>{plots}</section>
<table><tr><th>Time (s)</th><th>k</th><th>Revision</th><th>Continuity</th><th>Receipt (s)</th>
<th>Accepted</th><th>Rejected</th><th>Site owner</th><th>Peak chord owner / corner</th><th>Log line</th></tr>
{"".join(map(row, samples))}</table>
<small>{escape(" · ".join(unavailable))}</small>"""


def compare_mixing(routes):
    if not {"single", "unmixed"} <= routes.keys():
        return ""
    mixed = routes["single"]
    control = {sample.seconds: sample for sample in routes["unmixed"]}
    configuration = mixed[0].report["configuration"]
    if {**configuration, "mixingAmplitude": 0} != routes["unmixed"][0].report["configuration"]:
        raise ValueError("Mixing control requires the same initial grid, seed, versions and clock")
    rows = []
    for sample in mixed:
        if sample.seconds not in control:
            continue
        cells = [sample.seconds]
        for item in (sample, control[sample.seconds]):
            site = item.reading or {}
            cells.extend((site.get("point"), item.site_speed(), site.get("pressurePascals")))
        rows.append(table_row(cells))
    return f"""
<h2>Same position · initial mixing control</h2>
<table><tr><th>Time (s)</th><th colspan="3">Mixing {configuration["mixingAmplitude"]}</th><th colspan="3">Unmixed</th></tr>
<tr><th></th>{"<th>Owner</th><th>Speed (m/s)</th><th>Pressure (Pa)</th>" * 2}</tr>{"".join(rows)}</table>"""


def plot(directory, seconds=None):
    if not directory.resolve().is_relative_to(OUTPUT.parent.resolve()):
        raise ValueError("Keep observations and plots under .out/")
    build = json.loads((directory / "build.json").read_text())
    sample_count = 0
    sections = []
    routes = {}
    for path in sorted(directory.glob("*/observations.jsonl")):
        with path.open() as stream:
            groups, notices = collect(map(json.loads, stream), build["positionMeters"], seconds)
        contents = [f"<p>{escape(message)}</p>" for message in notices]
        for key, samples in groups.items():
            selected = [item for item in samples if in_window(item.seconds, seconds)]
            sample_count += len(selected)
            if selected:
                contents.append(panel(key, selected))
                if len(groups) == 1 and key[2] == "deepTime":
                    routes[path.parent.name] = selected
        if contents:
            sections.append(f'<h2>{escape(path.parent.name)} · <a href="{escape(path.relative_to(directory).as_posix())}">'
                            'observations.jsonl</a></h2>' + "".join(contents))
    if not sample_count:
        raise ValueError("No observations in this window")
    destination = directory / ("window.html" if seconds else "motion.html")
    destination.write_text(f"""<!doctype html><meta charset="utf-8"><title>DeRivean · motion</title>
<style>
body{{margin:2em auto;max-width:1180px;padding:0 1em;color:#173448;background:#f4f6fa;font:15px system-ui}}
section{{display:grid;grid-template-columns:repeat(auto-fit,minmax(330px,1fr));gap:12px}}
figure{{margin:0;padding:14px;background:white;border-radius:6px}}figure div,footer{{font-size:12px;color:#41596b}}
footer{{display:flex;justify-content:space-between}}svg{{width:100%;fill:#005559;stroke:#13847c;stroke-width:1.6}}
table{{width:100%;margin:1em 0;border-collapse:collapse;font-variant-numeric:tabular-nums}}
th,td{{padding:.5em;text-align:left;border-bottom:1px solid #ccd7e0}}h2{{margin-top:2em}}a{{color:#046969}}
</style>
<h1>DeRivean · committed motion</h1>
<p><a href="build.json">{escape(build["revision"])}</a> · {escape(build["platform"])} ·
site {escape(str(build["positionMeters"]))} m</p>
<p>Hover for time and value. Only consecutive measurements are joined. Missing values carry no mark.
Absolute work sums magnitudes across owners, after integration within each owner.</p>
{compare_mixing(routes)}
{"".join(sections)}""", encoding="utf-8")
    return destination


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--seconds", type=Fraction, nargs=2, help="offline plot window in exact elapsed seconds")
    options = parser.parse_args()
    print(plot(options.directory, options.seconds))
