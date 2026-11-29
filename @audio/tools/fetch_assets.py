#!/usr/bin/env python3
"""
Reproducible CC0 / Public Domain natural audio asset fetcher & Opus encoder for DeRivean (@audio).

Downloads master recordings (BigSoundBank CC0, Freesound CC0, Wikimedia Commons PD) into
.out/audio-raw/ (git-ignored), trims/crossfades ambient beds, preserves full dynamic range
on isolated thunderclaps and splashes, encodes to 48 kHz Ogg Opus under @audio/assets/sfx/,
verifies peaks & crest factors, and writes @audio/assets/manifest.json.
"""

from __future__ import annotations

import datetime
import hashlib
import json
import subprocess
import sys
import time
import urllib.request
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = ROOT / ".out" / "audio-raw"
OUT_DIR = ROOT / "@audio" / "assets" / "sfx"
MANIFEST_PATH = ROOT / "@audio" / "assets" / "manifest.json"


@dataclass(frozen=True)
class AssetSpec:
    key: str
    source: str          # "BigSoundBank" | "Freesound" | "Wikimedia Commons"
    source_id: str
    page_url: str
    download_urls: tuple[str, ...]
    title: str
    author: str
    license: str
    role: str
    channels: int
    bitrate_kbps: int
    mode: str            # "oneshot", "foley", or "loop"
    start_sec: float = 0.0
    duration_sec: float = 0.0
    xfade_sec: float = 3.0
    extra_filter: str = ""


def bsb(key: str, bsb_id: str, slug: str, title: str, author: str, role: str,
        channels: int, bitrate_kbps: int, mode: str,
        start_sec: float = 0.0, duration_sec: float = 0.0, xfade_sec: float = 3.0,
        extra_filter: str = "") -> AssetSpec:
    return AssetSpec(
        key=key,
        source="BigSoundBank",
        source_id=f"s{bsb_id}",
        page_url=f"https://bigsoundbank.com/{slug}",
        download_urls=(
            f"https://bigsoundbank.com/UPLOAD/flac/{bsb_id}.flac",
            f"https://bigsoundbank.com/UPLOAD/ogg/{bsb_id}.ogg",
        ),
        title=title,
        author=author,
        license="CC0-1.0 (public-domain equivalent per BigSoundBank)",
        role=role,
        channels=channels,
        bitrate_kbps=bitrate_kbps,
        mode=mode,
        start_sec=start_sec,
        duration_sec=duration_sec,
        xfade_sec=xfade_sec,
        extra_filter=extra_filter,
    )


ASSETS: list[AssetSpec] = [
    # 8 isolated mono thunderclaps (no rain, 48 kHz / 24-bit CC0)
    bsb("sfx/thunder_01.opus", "3113", "thunder-2-s3113.html", "Thunder #2",  "Joseph SARDIN & Axeline T.", "Close crisp thunderclap (6 s)", 1, 64, "oneshot"),
    bsb("sfx/thunder_02.opus", "3114", "thunder-3-s3114.html", "Thunder #3",  "Joseph SARDIN & Axeline T.", "Close-mid thunderclap (12 s)", 1, 64, "oneshot"),
    bsb("sfx/thunder_03.opus", "3179", "thunder-6-s3179.html", "Thunder #6",  "Joseph SARDIN & Axeline T.", "Mid-range thunderclap (14 s)", 1, 64, "oneshot"),
    bsb("sfx/thunder_04.opus", "3115", "thunder-4-s3115.html", "Thunder #4",  "Joseph SARDIN & Axeline T.", "Full rolling thunder (18 s)", 1, 64, "oneshot"),
    bsb("sfx/thunder_05.opus", "3116", "thunder-5-s3116.html", "Thunder #5",  "Joseph SARDIN & Axeline T.", "Long rolling thunder (22 s)", 1, 64, "oneshot"),
    bsb("sfx/thunder_06.opus", "2718", "thunder-s2718.html",   "Thunder #1",  "Joseph SARDIN",              "Deep rolling thunder (23 s)", 1, 64, "oneshot"),
    bsb("sfx/thunder_07.opus", "3182", "thunder-9-s3182.html", "Thunder #9",  "Joseph SARDIN & Axeline T.", "Extended distant rumble (30 s)", 1, 64, "oneshot"),
    bsb("sfx/thunder_08.opus", "3184", "thunder-11-s3184.html","Thunder #11", "Joseph SARDIN & Axeline T.", "Massive storm rumble (36 s)", 1, 64, "oneshot"),

    # Open-air diffuse rain progression (light drizzle -> steady rain -> heavy downpour; zero discrete drop plops!)
    # Non-overlapping extracts of Rain_(1).ogg (44.96 s): steady=[0.0, 21.5 s], drizzle=[22.0, 43.5 s] (0.5 s gap).
    AssetSpec(
        key="sfx/rain_light.opus",
        source="Wikimedia Commons",
        source_id="File:Rain_(1).ogg",
        page_url="https://commons.wikimedia.org/wiki/File:Rain_(1).ogg",
        download_urls=("https://upload.wikimedia.org/wikipedia/commons/0/0e/Rain_%281%29.ogg",),
        title="Rain (1) — soft drizzle extract (22.0–43.5 s)",
        author="ezwa",
        license="Public Domain",
        role="Ultra-smooth drop-impact-free open-air light drizzle bed (disjoint 2nd half)",
        channels=1,
        bitrate_kbps=56,
        mode="loop",
        start_sec=22.0,
        duration_sec=18.5,
        xfade_sec=3.0,
        extra_filter="highpass=f=180,lowpass=f=5600,treble=g=-4.5:f=2600",
    ),
    AssetSpec(
        key="sfx/rain_steady.opus",
        source="Wikimedia Commons",
        source_id="File:Rain_(1).ogg",
        page_url="https://commons.wikimedia.org/wiki/File:Rain_(1).ogg",
        download_urls=("https://upload.wikimedia.org/wikipedia/commons/0/0e/Rain_%281%29.ogg",),
        title="Rain (1) — steady rain extract (0.0–21.5 s)",
        author="ezwa",
        license="Public Domain",
        role="Diffuse steady open-air rainfall bed (disjoint 1st half)",
        channels=1,
        bitrate_kbps=56,
        mode="loop",
        start_sec=0.0,
        duration_sec=18.5,
        xfade_sec=3.0,
        extra_filter="highpass=f=50",
    ),
    AssetSpec(
        key="sfx/rain_heavy.opus",
        source="Freesound",
        source_id="812615",
        page_url="https://freesound.org/people/Alex_hears_things/sounds/812615/",
        download_urls=("https://cdn.freesound.org/previews/812/812615_16760947-hq.mp3",),
        title="Heavy Rain Downpour",
        author="Alex_hears_things",
        license="CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)",
        role="Heavy pouring open-air rainstorm downpour bed",
        channels=2,
        bitrate_kbps=80,
        mode="loop",
        start_sec=1.0,
        duration_sec=20.0,
        xfade_sec=3.0,
        extra_filter="highpass=f=45",
    ),
    bsb("sfx/water_drops.opus", "1384", "drops-of-water-1-s1384.html", "Drops of water #1", "Joseph SARDIN", "Isolated cave / overhang dripping", 1, 48, "loop", start_sec=1.0, duration_sec=15.0, xfade_sec=2.0),

    # Ocean, rolling surf, storm cliff waves, underwater hydrophone, splashes, inland mountain stream
    bsb("sfx/ocean_waves.opus", "0698", "sea-waves-s0698.html", "Sea Waves", "Joseph SARDIN", "Atlantic ocean surf bed", 2, 80, "loop", start_sec=15.0, duration_sec=28.0, xfade_sec=3.5),
    bsb("sfx/ocean_beach.opus", "0266", "sea-waves-s0266.html", "Sea: Waves", "DenisChardonnet", "Moderate rolling sea waves & distant sea roar", 2, 80, "loop", start_sec=22.0, duration_sec=24.0, xfade_sec=3.0),
    bsb("sfx/ocean_cliff.opus", "2570", "cliff-1-s2570.html", "Cliff #1", "Joseph SARDIN", "Heavy storm surf crashing on cliffs", 2, 80, "loop", start_sec=20.0, duration_sec=26.0, xfade_sec=3.5),
    bsb("sfx/underwater.opus",  "3430", "underwater-s3430.html", "Underwater", "Joseph SARDIN & Axeline T.", "Hydrophone submerged water bed", 1, 56, "loop", start_sec=6.0, duration_sec=20.0, xfade_sec=2.5),
    bsb("sfx/splash_big.opus",  "1519", "splash-big-1-s1519.html", "Splash, Big #1", "Joseph SARDIN", "Heavy water splash / collapse impulse", 1, 56, "oneshot"),
    bsb("sfx/splash_small.opus","1529", "splash-small-1-s1529.html", "Splash, Small #1", "Joseph SARDIN", "Small water splash / droplet impact", 1, 56, "oneshot"),
    bsb("sfx/stream.opus",      "2754", "mountain-stream-1-s2754.html", "Mountain stream #1", "Pierre SIBANARCO", "Bird-free inland flowing mountain stream", 2, 80, "loop", start_sec=20.0, duration_sec=24.0, xfade_sec=3.0),

    # Pure wind layers (blended with procedural multi-band wind synthesis)
    bsb("sfx/wind_base.opus",    "0595", "wind-s0595.html",                    "Wind",                     "Joseph SARDIN", "Clean base wind bed", 1, 56, "loop", start_sec=10.0, duration_sec=24.0, xfade_sec=3.0),
    bsb("sfx/wind_whistle.opus", "0155", "whistling-of-the-wind-2-s0155.html", "Whistling of the Wind #2", "Joseph SARDIN", "Gale / hurricane / high-altitude howling", 1, 56, "loop", start_sec=5.0, duration_sec=20.0, xfade_sec=2.5),

    # Real CC0 foley one-shots (footsteps on stone/dirt/snow, digging rock/dirt, placing & collapsing rock)
    # Stone / rock footsteps (Freesound 813622, SecureSubset, CC0-1.0, 48 kHz, 171 dB SNR)
    AssetSpec("sfx/step_rock_01.opus", "Freesound", "813622", "https://freesound.org/people/SecureSubset/sounds/813622/", ("https://cdn.freesound.org/previews/813/813622_16752880-hq.mp3",), "Footsteps - Stone, Rock, Concrete, Cement (#1)", "SecureSubset", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real footstep on hard stone/rock (variant 1)", 1, 56, "foley", start_sec=0.00, duration_sec=0.38),
    AssetSpec("sfx/step_rock_02.opus", "Freesound", "813622", "https://freesound.org/people/SecureSubset/sounds/813622/", ("https://cdn.freesound.org/previews/813/813622_16752880-hq.mp3",), "Footsteps - Stone, Rock, Concrete, Cement (#2)", "SecureSubset", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real footstep on hard stone/rock (variant 2)", 1, 56, "foley", start_sec=1.00, duration_sec=0.38),
    AssetSpec("sfx/step_rock_03.opus", "Freesound", "813622", "https://freesound.org/people/SecureSubset/sounds/813622/", ("https://cdn.freesound.org/previews/813/813622_16752880-hq.mp3",), "Footsteps - Stone, Rock, Concrete, Cement (#3)", "SecureSubset", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real footstep on hard stone/rock (variant 3)", 1, 56, "foley", start_sec=2.17, duration_sec=0.40),
    AssetSpec("sfx/step_rock_04.opus", "Freesound", "813622", "https://freesound.org/people/SecureSubset/sounds/813622/", ("https://cdn.freesound.org/previews/813/813622_16752880-hq.mp3",), "Footsteps - Stone, Rock, Concrete, Cement (#4)", "SecureSubset", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real footstep on hard stone/rock (variant 4)", 1, 56, "foley", start_sec=3.42, duration_sec=0.38),

    # Dirt / sand / gravel footsteps (Freesound 264469, aglinder, CC0-1.0, 48 kHz, 67 dB SNR)
    AssetSpec("sfx/step_dirt_01.opus", "Freesound", "264469", "https://freesound.org/people/aglinder/sounds/264469/", ("https://cdn.freesound.org/previews/264/264469_1042839-hq.mp3",), "Footsteps Dirt 01 (#1)", "aglinder", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real footstep on dirt/sand/gravel (variant 1)", 1, 56, "foley", start_sec=8.56, duration_sec=0.36),
    AssetSpec("sfx/step_dirt_02.opus", "Freesound", "264469", "https://freesound.org/people/aglinder/sounds/264469/", ("https://cdn.freesound.org/previews/264/264469_1042839-hq.mp3",), "Footsteps Dirt 01 (#2)", "aglinder", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real footstep on dirt/sand/gravel (variant 2)", 1, 56, "foley", start_sec=10.72, duration_sec=0.36),
    AssetSpec("sfx/step_dirt_03.opus", "Freesound", "264469", "https://freesound.org/people/aglinder/sounds/264469/", ("https://cdn.freesound.org/previews/264/264469_1042839-hq.mp3",), "Footsteps Dirt 01 (#3)", "aglinder", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real footstep on dirt/sand/gravel (variant 3)", 1, 56, "foley", start_sec=11.77, duration_sec=0.38),
    AssetSpec("sfx/step_dirt_04.opus", "Freesound", "264469", "https://freesound.org/people/aglinder/sounds/264469/", ("https://cdn.freesound.org/previews/264/264469_1042839-hq.mp3",), "Footsteps Dirt 01 (#4)", "aglinder", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real footstep on dirt/sand/gravel (variant 4)", 1, 56, "foley", start_sec=13.09, duration_sec=0.38),

    # Crunchy snow footsteps (Freesound 559459, mshahen, CC0-1.0, 48 kHz, 48 dB SNR)
    AssetSpec("sfx/step_snow_01.opus", "Freesound", "559459", "https://freesound.org/people/mshahen/sounds/559459/", ("https://cdn.freesound.org/previews/559/559459_2679905-hq.mp3",), "Footsteps or Walking in Hard Crunchy Snow (#1)", "mshahen", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real crunchy footstep in snow (variant 1)", 1, 56, "foley", start_sec=2.00, duration_sec=0.58),
    AssetSpec("sfx/step_snow_02.opus", "Freesound", "559459", "https://freesound.org/people/mshahen/sounds/559459/", ("https://cdn.freesound.org/previews/559/559459_2679905-hq.mp3",), "Footsteps or Walking in Hard Crunchy Snow (#2)", "mshahen", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real crunchy footstep in snow (variant 2)", 1, 56, "foley", start_sec=2.82, duration_sec=0.54),
    AssetSpec("sfx/step_snow_03.opus", "Freesound", "559459", "https://freesound.org/people/mshahen/sounds/559459/", ("https://cdn.freesound.org/previews/559/559459_2679905-hq.mp3",), "Footsteps or Walking in Hard Crunchy Snow (#3)", "mshahen", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real crunchy footstep in snow (variant 3)", 1, 56, "foley", start_sec=3.71, duration_sec=0.62),
    AssetSpec("sfx/step_snow_04.opus", "Freesound", "559459", "https://freesound.org/people/mshahen/sounds/559459/", ("https://cdn.freesound.org/previews/559/559459_2679905-hq.mp3",), "Footsteps or Walking in Hard Crunchy Snow (#4)", "mshahen", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real crunchy footstep in snow (variant 4)", 1, 56, "foley", start_sec=4.56, duration_sec=0.64),

    # Breaking / excavating solid rock (Freesound 512243, NeoSpica, CC0-1.0, 48 kHz, 84 dB SNR)
    AssetSpec("sfx/dig_rock_01.opus", "Freesound", "512243", "https://freesound.org/people/NeoSpica/sounds/512243/", ("https://cdn.freesound.org/previews/512/512243_7704891-hq.mp3",), "Rock Smash (#1)", "NeoSpica", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real rock fracture / digging impact (variant 1)", 1, 64, "foley", start_sec=0.32, duration_sec=0.65),
    AssetSpec("sfx/dig_rock_02.opus", "Freesound", "512243", "https://freesound.org/people/NeoSpica/sounds/512243/", ("https://cdn.freesound.org/previews/512/512243_7704891-hq.mp3",), "Rock Smash (#2)", "NeoSpica", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real rock fracture / digging impact (variant 2)", 1, 64, "foley", start_sec=2.60, duration_sec=0.85),
    AssetSpec("sfx/dig_rock_03.opus", "Freesound", "512243", "https://freesound.org/people/NeoSpica/sounds/512243/", ("https://cdn.freesound.org/previews/512/512243_7704891-hq.mp3",), "Rock Smash (#3)", "NeoSpica", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Real rock fracture / digging impact (variant 3)", 1, 64, "foley", start_sec=4.14, duration_sec=0.90),

    # Digging loose soil / sand / gravel / snow (BigSoundBank s1305, Joseph Sardin, 48 kHz FLAC, CC0)
    bsb("sfx/dig_dirt_01.opus", "1305", "dig-with-a-shovel-s1305.html", "Dig With a Shovel (#1)", "Joseph SARDIN", "Real digging in loose soil/sand/gravel (variant 1)", 1, 56, "foley", start_sec=1.25, duration_sec=0.62),
    bsb("sfx/dig_dirt_02.opus", "1305", "dig-with-a-shovel-s1305.html", "Dig With a Shovel (#2)", "Joseph SARDIN", "Real digging in loose soil/sand/gravel (variant 2)", 1, 56, "foley", start_sec=28.64, duration_sec=0.68),
    bsb("sfx/dig_dirt_03.opus", "1305", "dig-with-a-shovel-s1305.html", "Dig With a Shovel (#3)", "Joseph SARDIN", "Real digging in loose soil/sand/gravel (variant 3)", 1, 56, "foley", start_sec=32.42, duration_sec=0.62),

    # Heavy rock placement & structural rockfall collapse (BigSoundBank s1022 FLAC + Freesound 512243, CC0)
    bsb("sfx/place_rock.opus",       "1022", "fall-of-stone-s1022.html", "Fall of Stone (placement impact)", "Joseph SARDIN", "Real solid stone placement thud", 1, 56, "foley", start_sec=1.68, duration_sec=0.65),
    AssetSpec("sfx/collapse_rock_01.opus", "Freesound", "512243", "https://freesound.org/people/NeoSpica/sounds/512243/", ("https://cdn.freesound.org/previews/512/512243_7704891-hq.mp3",), "Rock Smash (#4 collapse)", "NeoSpica", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Heavy rock fracture & structural collapse (variant 1)", 1, 64, "foley", start_sec=6.56, duration_sec=1.10),
    bsb("sfx/collapse_rock_02.opus", "1022", "fall-of-stone-s1022.html", "Fall of Stone (rubble cascade)", "Joseph SARDIN", "Heavy falling rocks & debris collapse (variant 2)", 1, 64, "foley", start_sec=11.65, duration_sec=0.95),

    # Extreme storms, Arctic blizzard & glacier ice fractures (Freesound CC0-1.0)
    AssetSpec("sfx/storm_rumble.opus", "Freesound", "17785", "https://freesound.org/people/Halion/sounds/17785/", ("https://cdn.freesound.org/previews/17/17785_34454-hq.mp3",), "Earth-01.wav", "Halion", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Deep sub-bass tornado vortex & hurricane eyewall surround rumble", 2, 64, "loop", start_sec=12.0, duration_sec=22.0, xfade_sec=3.0, extra_filter="highpass=f=22"),
    AssetSpec("sfx/blizzard.opus", "Freesound", "117136", "https://freesound.org/people/cobratronik/sounds/117136/", ("https://cdn.freesound.org/previews/117/117136_732072-hq.mp3",), "Wind__Artic__Cold.wav", "cobratronik", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Arctic snowstorm & blowing spindrift blizzard wind", 2, 72, "loop", start_sec=10.0, duration_sec=22.0, xfade_sec=3.0, extra_filter="highpass=f=40"),
    AssetSpec("sfx/ice_crack_01.opus", "Freesound", "737896", "https://freesound.org/people/Vrymaa/sounds/737896/", ("https://cdn.freesound.org/previews/737/737896_13973196-hq.mp3",), "Ice - Lake fractures (#1)", "Vrymaa", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Deep glacier / frozen-lake thermal ice fracture (variant 1)", 1, 64, "foley", start_sec=8.04, duration_sec=2.28),
    AssetSpec("sfx/ice_crack_02.opus", "Freesound", "737896", "https://freesound.org/people/Vrymaa/sounds/737896/", ("https://cdn.freesound.org/previews/737/737896_13973196-hq.mp3",), "Ice - Lake fractures (#2)", "Vrymaa", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Deep glacier / frozen-lake thermal ice fracture (variant 2)", 1, 64, "foley", start_sec=23.18, duration_sec=2.28),
    AssetSpec("sfx/ice_crack_03.opus", "Freesound", "737896", "https://freesound.org/people/Vrymaa/sounds/737896/", ("https://cdn.freesound.org/previews/737/737896_13973196-hq.mp3",), "Ice - Lake fractures (#3)", "Vrymaa", "CC0-1.0 (https://creativecommons.org/publicdomain/zero/1.0/)", "Deep glacier / frozen-lake thermal ice fracture (variant 3)", 1, 64, "foley", start_sec=39.96, duration_sec=2.28),
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def find_tool(name: str) -> str:
    for candidate in (f"/opt/homebrew/bin/{name}", f"/usr/local/bin/{name}", name):
        if candidate == name or Path(candidate).is_file():
            return candidate
    raise RuntimeError(f"{name} not found")


def safe_raw_name(spec: AssetSpec, url: str) -> str:
    ext = url.rsplit(".", 1)[-1].split("?")[0].lower()
    sid = "".join(c if c.isalnum() else "_" for c in spec.source_id)
    prefix = spec.source.lower().split()[0]
    return f"{prefix}_{sid}.{ext}"


def download_master(spec: AssetSpec) -> tuple[Path, str]:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    # Check existing cache in .out/audio-raw/ (including legacy bsb_ filenames)
    for url in spec.download_urls:
        dest = RAW_DIR / safe_raw_name(spec, url)
        if dest.is_file() and dest.stat().st_size > 4096:
            return dest, url
        if spec.source == "BigSoundBank":
            ext = url.rsplit(".", 1)[-1]
            legacy = RAW_DIR / f"bsb_{spec.source_id[1:]}.{ext}"
            if legacy.is_file() and legacy.stat().st_size > 4096:
                return legacy, url

    for url in spec.download_urls:
        dest = RAW_DIR / safe_raw_name(spec, url)
        req = urllib.request.Request(
            url,
            headers={
                "User-Agent": "Mozilla/5.0 DeRiveanAudioCurator/1.0",
                "Referer": spec.page_url,
            },
        )
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                payload = resp.read()
                if len(payload) > 4096:
                    dest.write_bytes(payload)
                    print(f"  [dl] {dest.name} ({len(payload)/1024:.0f} KB)")
                    time.sleep(0.25)
                    return dest, url
        except Exception:
            continue
    raise RuntimeError(f"Failed to download audio for {spec.key} ({spec.page_url})")


def measure_peak_db(ffmpeg: str, path: Path, filter_expr: Optional[str] = None) -> tuple[float, float]:
    cmd = [ffmpeg, "-hide_banner", "-nostats", "-i", str(path)]
    cmd += ["-af", f"{filter_expr},volumedetect" if filter_expr else "volumedetect"]
    cmd += ["-f", "null", "-"]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    max_vol, mean_vol = -99.0, -99.0
    for line in proc.stderr.splitlines():
        if "max_volume:" in line:
            max_vol = float(line.split("max_volume:")[1].split("dB")[0].strip())
        elif "mean_volume:" in line:
            mean_vol = float(line.split("mean_volume:")[1].split("dB")[0].strip())
    return max_vol, mean_vol


def probe_duration(ffprobe: str, path: Path) -> float:
    proc = subprocess.run(
        [ffprobe, "-v", "error", "-show_entries", "format=duration", "-of", "default=noprint_wrappers=1:nokey=1", str(path)],
        capture_output=True, text=True, check=True,
    )
    return float(proc.stdout.strip())


def encode_asset(ffmpeg: str, ffprobe: str, spec: AssetSpec, raw_path: Path, download_url: str) -> dict:
    out_path = ROOT / "@audio" / "assets" / spec.key
    out_path.parent.mkdir(parents=True, exist_ok=True)
    raw_dur = probe_duration(ffprobe, raw_path)

    if spec.mode == "oneshot":
        base_filter = "highpass=f=18,silenceremove=start_periods=1:start_threshold=-60dB:start_silence=0.02,areverse,silenceremove=start_periods=1:start_threshold=-60dB:start_silence=0.05,areverse"
        max_db, _ = measure_peak_db(ffmpeg, raw_path, base_filter)
        gain_db = min(18.0, -1.0 - max_db) if max_db > -90.0 else 0.0
        full_filter = f"{base_filter},volume={gain_db:.2f}dB,alimiter=limit=0.95:attack=1:release=20"
        subprocess.run([
            ffmpeg, "-y", "-hide_banner", "-loglevel", "error",
            "-i", str(raw_path), "-af", full_filter,
            "-ar", "48000", "-ac", str(spec.channels),
            "-c:a", "libopus", "-b:a", f"{spec.bitrate_kbps}k",
            "-vbr", "on", "-compression_level", "10", "-application", "audio",
            str(out_path),
        ], check=True)
        ops = f"highpass=18Hz, silence-trim(-60dB), peak-norm(-1.0dBFS, gain={gain_db:+.2f}dB), opus({spec.bitrate_kbps}kbps, 48kHz, {spec.channels}ch)"
    elif spec.mode == "foley":
        start = max(0.0, min(spec.start_sec, max(0.0, raw_dur - 0.1)))
        dur = min(spec.duration_sec, max(0.1, raw_dur - start))
        fade_out = min(0.045, dur * 0.25)
        fade_out_st = max(0.0, dur - fade_out)
        base_filter = (
            f"highpass=f=35,atrim=start={start:.3f}:duration={dur:.3f},asetpts=PTS-STARTPTS,"
            f"afade=t=in:st=0:d=0.004,afade=t=out:st={fade_out_st:.3f}:d={fade_out:.3f}"
        )
        max_db, _ = measure_peak_db(ffmpeg, raw_path, base_filter)
        gain_db = max(-12.0, min(22.0, -1.5 - max_db)) if max_db > -90.0 else 0.0
        full_filter = f"{base_filter},volume={gain_db:.2f}dB,alimiter=limit=0.92:attack=1:release=20:level=false"
        subprocess.run([
            ffmpeg, "-y", "-hide_banner", "-loglevel", "error",
            "-i", str(raw_path), "-af", full_filter,
            "-ar", "48000", "-ac", str(spec.channels),
            "-c:a", "libopus", "-b:a", f"{spec.bitrate_kbps}k",
            "-vbr", "on", "-compression_level", "10", "-application", "audio",
            str(out_path),
        ], check=True)
        ops = f"highpass=35Hz, trim({start:.2f}s+{dur:.2f}s), fade(4ms/45ms), peak-norm(-1.5dBFS, gain={gain_db:+.2f}dB), opus({spec.bitrate_kbps}kbps, 48kHz, {spec.channels}ch)"
    else:
        xf = spec.xfade_sec
        dur = min(spec.duration_sec, max(6.0, raw_dur - xf - 1.0))
        start = min(spec.start_sec, max(0.0, raw_dur - dur - xf - 0.5))
        pre = spec.extra_filter if spec.extra_filter else "highpass=f=20"
        loop_complex = (
            f"[0:a]{pre},atrim=start={start:.3f}:duration={dur + xf:.3f},asetpts=PTS-STARTPTS,asplit=2[a][b];"
            f"[a]atrim=start=0:duration={dur:.3f},asetpts=PTS-STARTPTS[main];"
            f"[b]atrim=start={dur:.3f}:duration={xf:.3f},asetpts=PTS-STARTPTS[tail];"
            f"[main]asplit=2[mhead][mbody];"
            f"[mhead]atrim=start=0:duration={xf:.3f},asetpts=PTS-STARTPTS,afade=t=in:st=0:d={xf:.3f}:curve=qsin[head_in];"
            f"[tail]afade=t=out:st=0:d={xf:.3f}:curve=qsin[tail_out];"
            f"[head_in][tail_out]amix=inputs=2:normalize=0:duration=first[seam];"
            f"[mbody]atrim=start={xf:.3f}:duration={dur - xf:.3f},asetpts=PTS-STARTPTS[rest];"
            f"[seam][rest]concat=n=2:v=0:a=1[looped]"
        )
        tmp_wav = RAW_DIR / f"tmp_{Path(spec.key).stem}.wav"
        subprocess.run([
            ffmpeg, "-y", "-hide_banner", "-loglevel", "error",
            "-i", str(raw_path), "-filter_complex", loop_complex,
            "-map", "[looped]", "-ar", "48000", "-ac", str(spec.channels),
            str(tmp_wav),
        ], check=True)
        max_db, mean_db = measure_peak_db(ffmpeg, tmp_wav)
        target_mean = -20.0
        gain_db = target_mean - mean_db if mean_db > -80.0 else 0.0
        if max_db + gain_db > -1.5:
            gain_db = -1.5 - max_db
        gain_db = max(-18.0, min(34.0, gain_db))
        subprocess.run([
            ffmpeg, "-y", "-hide_banner", "-loglevel", "error",
            "-i", str(tmp_wav),
            "-af", f"volume={gain_db:.2f}dB,alimiter=limit=0.92:attack=2:release=40",
            "-ar", "48000", "-ac", str(spec.channels),
            "-c:a", "libopus", "-b:a", f"{spec.bitrate_kbps}k",
            "-vbr", "on", "-compression_level", "10", "-application", "audio",
            str(out_path),
        ], check=True)
        tmp_wav.unlink(missing_ok=True)
        ops = f"{pre}, trim({start:.1f}s+{dur:.1f}s), circular-qsin-xfade({xf:.1f}s), rms-norm(-20dBFS, gain={gain_db:+.2f}dB), opus({spec.bitrate_kbps}kbps, 48kHz, {spec.channels}ch)"

    out_dur = probe_duration(ffprobe, out_path)
    out_peak, out_mean = measure_peak_db(ffmpeg, out_path)
    out_size = out_path.stat().st_size
    print(f"  [ok] {spec.key:26s} | {out_dur:5.1f}s | {out_size/1024:6.1f} KB | peak={out_peak:5.1f} dB | mean={out_mean:5.1f} dB")

    return {
        "key": spec.key,
        "source": spec.source,
        "source_id": spec.source_id,
        "source_url": spec.page_url,
        "download_url": download_url,
        "title": spec.title,
        "author": spec.author,
        "license": spec.license,
        "fetched_date": datetime.date.today().isoformat(),
        "raw_file": raw_path.name,
        "raw_sha256": sha256_file(raw_path),
        "opus_sha256": sha256_file(out_path),
        "opus_bytes": out_size,
        "duration_sec": round(out_dur, 3),
        "sample_rate_hz": 48000,
        "channels": spec.channels,
        "mode": spec.mode,
        "role": spec.role,
        "processing": ops,
        "verified_peak_db": out_peak,
        "verified_mean_db": out_mean,
    }


def main() -> int:
    ffmpeg = find_tool("ffmpeg")
    ffprobe = find_tool("ffprobe")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # Remove obsolete .opus files no longer in ASSETS
    expected = {Path(a.key).name for a in ASSETS}
    for old in OUT_DIR.glob("*.opus"):
        if old.name not in expected:
            print(f"  [rm] obsolete {old.name}")
            old.unlink()

    entries = []
    total_bytes = 0
    print(f"Fetching & encoding {len(ASSETS)} CC0/PD natural sounds into {OUT_DIR}...")
    for spec in ASSETS:
        raw_path, dl_url = download_master(spec)
        entry = encode_asset(ffmpeg, ffprobe, spec, raw_path, dl_url)
        entries.append(entry)
        total_bytes += entry["opus_bytes"]

    manifest = {
        "schema": "derivean-audio-manifest-v1",
        "generated_at": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "total_assets": len(entries),
        "total_opus_bytes": total_bytes,
        "assets": entries,
    }
    MANIFEST_PATH.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"\nDone! {len(entries)} Opus assets | Total embedded size: {total_bytes/1024/1024:.2f} MB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
