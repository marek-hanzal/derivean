"""Predict a submitted thermal pixel from the current S04 temperature and exposure."""

import hashlib
from pathlib import Path
import re
import struct
import sys

SIMULATION = Path(__file__).resolve().parents[3] / "@simulation"
sys.path.insert(0, str(SIMULATION / "test/material"))
from BlackbodyReference import integrate


def observer_samples():
    # CIE 018:2019 Table 6, docs/credits.md. Verify the bundled data against every fifth original
    # CSV row, packed as four little-endian binary64 values each. No live network dependency.
    table = (SIMULATION / "src/material/constant/StandardObserver.hpp").read_text()
    rows = [tuple(map(float, row.split(","))) for row in re.findall(r"\{\s*(\d{3}\s*,[^{}]+)\}", table)]
    data = b"".join(struct.pack("<4d", *row) for row in rows)
    assert hashlib.sha256(data).hexdigest() == "312603555fc64eab5dcbeca132ace440183d3fe30bf91b1fb3ca8f2ff6603957"
    return rows


OBSERVER = observer_samples()


def globe_emission(temperature_kelvin):
    # The independent frequency integral counts one nanometre per input row at stride one.
    # These samples are already 5 nm apart. The globe's grey emissivity is 0.5.
    return [0.5 * 5 * value for value in integrate(temperature_kelvin, OBSERVER, 1)]


def display_color(emission, reflection=(0, 0, 0), *, half_response=100_000):
    # Eight additional stops of direct reflection, docs/planetary-light.md. ICC A.8 in docs/credits.md.
    exposed = [max(0, thermal + 256 * reflected) for thermal, reflected in zip(emission, reflection, strict=True)]
    peak = max(exposed)
    linear = [channel / (half_response + peak) for channel in exposed]
    return tuple(
        round(255 * (12.92 * value if value <= 0.0031308 else 1.055 * value ** (1 / 2.4) - 0.055))
        for value in linear
    )
