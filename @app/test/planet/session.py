"""One private game per observation, with durable local MCP and image evidence."""

import json
import os
import signal
import struct
import subprocess
import sys
import time
from contextlib import contextmanager
from pathlib import Path

from readings import FIRST, check_inventory

application = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(application / "test/mcp"), str(application / "tools")]
from derivean_mcp import invoke
from mcp_client import connected, discover, game_process
from window_count import window_count


def open_pixels(path, width, height):
    # Decode with macOS ImageIO. Keep the original PNG and discard the temporary bitmap.
    bitmap = path.with_suffix(".bmp")
    try:
        subprocess.run(
            ["/usr/bin/sips", "-s", "format", "bmp", path, "--out", bitmap],
            check=True,
            stdout=subprocess.DEVNULL,
            timeout=15,
        )
        data = bitmap.read_bytes()
    finally:
        bitmap.unlink(missing_ok=True)
    offset = struct.unpack_from("<I", data, 10)[0]
    columns, rows, planes, bits, compression = struct.unpack_from("<iiHHI", data, 18)
    assert data[:2] == b"BM" and (columns, abs(rows), planes) == (width, height, 1)
    assert (bits, compression) in ((24, 0), (32, 0), (32, 3)), (bits, compression)
    if compression == 3:
        assert struct.unpack_from("<III", data, 54) == (0xFF0000, 0xFF00, 0xFF)
    stride = ((width * bits + 31) // 32) * 4
    assert len(data) >= offset + height * stride

    def color(column, row):
        assert 0 <= column < width and 0 <= row < height, (column, row)
        line = row if rows < 0 else height - row - 1
        start = offset + line * stride + column * (bits // 8)
        return tuple(reversed(data[start : start + 3]))

    return color


def reap(process):
    # A per-child high-water mark excludes sips, the engine control and other game runs.
    process.send_signal(signal.SIGTERM)
    deadline = time.monotonic() + 15
    while time.monotonic() < deadline:
        identifier, status, usage = os.wait4(process.pid, os.WNOHANG)
        if identifier:
            process.returncode = os.waitstatus_to_exitcode(status)
            assert process.returncode == 0, process.returncode
            return usage.ru_maxrss  # bytes on macOS
        time.sleep(0.01)
    raise TimeoutError("Game shutdown exceeded 15 seconds")


class Session:
    def __init__(self, client, endpoint, directory, started, review):
        self.client = client
        self.endpoint = endpoint
        self.directory = directory
        self.started = started
        self.review = review
        self.metrics = {}
        self.last_state = None
        self.last_reply = time.monotonic()

    def record(self, **observation):
        with (self.directory / "observations.jsonl").open("a") as stream:
            print(json.dumps({"seconds": time.monotonic() - self.started, **observation}, allow_nan=False), file=stream)

    def call(self, tool, **arguments):
        sent = time.monotonic()
        idle = sent - self.last_reply
        result = self.client.call(tool, arguments)
        self.last_reply = time.monotonic()
        if tool != "game_get_state" or self.last_state != result:
            self.record(
                tool=tool,
                arguments=arguments,
                result=result,
                betweenRequestsSeconds=idle,
                roundTripSeconds=self.last_reply - sent,
            )
        self.last_state = result if tool == "game_get_state" else None
        if result.get("worldAvailable") and tool not in ("game_screenshot", "game_query", "game_query_local"):
            check_inventory(result, self.metrics.setdefault("inventory", {}))
        return result

    def reject(self, tool, **arguments):
        sent = time.monotonic()
        response = self.client.request("tools/call", {"name": tool, "arguments": arguments})["result"]
        self.last_reply = time.monotonic()
        self.last_state = None
        self.record(tool=tool, arguments=arguments, rejection=response, roundTripSeconds=self.last_reply - sent)
        assert response.get("isError") and "structuredContent" not in response, response
        assert response["content"][0]["text"].strip(), response

    def capture(self, label):
        began = time.monotonic()
        try:
            frame = self.call("game_screenshot")
        except TimeoutError:
            self.record(failedScreenshot=label, timeoutSeconds=time.monotonic() - began)
            raise
        captured = self.last_reply
        source = Path(frame["path"])
        assert source.parent == self.endpoint.parent and not source.is_symlink(), source
        destination = self.directory / f"{label}.png"
        with destination.open("xb") as stream:
            stream.write(source.read_bytes())
        copied = time.monotonic()
        color = open_pixels(destination, frame["width"], frame["height"])
        self.record(
            image=destination.name,
            source=str(source),
            copySeconds=copied - captured,
            decodeSeconds=time.monotonic() - copied,
        )
        if self.review and label in ("startup", "42-0-globe"):
            print(f"Review {destination}", flush=True)
            input("Press Return after opening the PNG. ")
        return frame, color, captured


@contextmanager
def observe(binary, directory, *, window=False, render=True, review=False, required_tools=(), environment=None):
    directory.mkdir()
    if not render:
        environment = dict(environment or os.environ, SDL_VIDEO_DRIVER="invalid", SDL_GPU_DRIVER="invalid")
    started = time.monotonic()
    with game_process(binary, headless=not window, environment=environment) as (process, endpoint):
        instances = invoke({"name": "game_instances"})["structuredContent"]["instances"]
        assert {"instance": endpoint.parent.name, "pid": process.pid} in instances
        with connected(endpoint) as client:
            tools = discover(client)
            required = {
                "game_start_planet",
                "game_advance",
                "game_run_to",
                "game_pause",
                "game_resume",
                "game_set_view",
                "game_query",
                "game_screenshot",
                "game_get_state",
                "game_enter_day_time",
                "game_advance_day_time",
            }
            missing = (required | set(required_tools)) - tools.keys()
            assert not missing, missing
            game = Session(client, endpoint, directory, started, review)
            game.metrics.update(instance=endpoint.parent.name, processIdentifier=process.pid)
            game.record(instance=endpoint.parent.name, processIdentifier=process.pid, tools=tools)
            if render:
                frame, _, captured = game.capture("startup")
                game.metrics["startupToImageSeconds"] = captured - started
                assert not frame.get("worldAvailable") and "step" not in frame, frame
            state = game.call("game_get_state")
            assert state["headless"] is not window and not state["worldAvailable"], state
            # No worker can publish until the first start. A query after that command may already succeed.
            game.reject("game_query", positionMeters=FIRST)
            assert window_count(process) == int(window)
            yield game
        game.metrics["peakResidentBytes"] = reap(process)
        game.record(metrics=game.metrics)


@contextmanager
def reconnect(game):
    disconnected_at = time.monotonic()
    game.client.close()
    # Leave the endpoint unconnected long enough for the native loop to observe EOF.
    time.sleep(0.05)
    with connected(game.endpoint) as client:
        reconnected_at = time.monotonic()
        assert "game_get_state" in discover(client)
        game.client = client
        game.last_reply = time.monotonic()
        yield disconnected_at, reconnected_at
