"""Exercise the local endpoint with and without a desktop, renderer, or attached host."""
# 257 lines. Endpoint and frame checks share the same child process and socket lifecycle.

import json
import os
from pathlib import Path
import socket
import struct
import subprocess
import sys
import time

from mcp_client import connected, discover, game_process
from mcp_bridge import connect, select_instance
from window_count import window_count

TOOLS = Path(__file__).resolve().parents[2] / "tools"


def call_bridge(script, messages, *options):
    initialization = {"method": "initialize", "params": {"protocolVersion": "2025-11-25"}}
    payload = "".join(json.dumps({"jsonrpc": "2.0", "id": index, **request}) + "\n"
                      for index, request in enumerate([initialization, *messages]))
    response = subprocess.run([sys.executable, TOOLS / script, *options], input=payload, text=True,
                              capture_output=True, timeout=30, check=True)
    replies = [json.loads(line) for line in response.stdout.splitlines()]
    assert len(replies) == len(messages) + 1, response
    return [reply["result"] for reply in replies[1:]]


def verify_discovery(binary):
    invalid = subprocess.run([binary, "--headless"], capture_output=True, timeout=5,
                             env=dict(os.environ, SDL_VIDEO_DRIVER="invalid"))
    assert invalid.returncode != 0 and b"--mcp --headless" in invalid.stderr
    with game_process(binary) as (first, endpoint), game_process(binary) as (other, second):
        assert select_instance(first.pid) == endpoint != select_instance(other.pid) == second
        if os.name != "nt":
            assert endpoint.parent.stat().st_mode & 0o077 == 0
        try:
            select_instance()
            raise AssertionError("Multiple games require an explicit selection")
        except OSError as error:
            assert "Multiple" in str(error)
        step = {"method": "tools/call", "params": {"name": "game_step", "arguments": {"seconds": 2}}}
        assert call_bridge("mcp_bridge.py", [step], "--pid", str(first.pid))[0]["structuredContent"]["acceptedTicks"] == 1
        with connected(second) as client:
            discover(client)
            assert client.call("game_get_state")["acceptedTicks"] == 0
        listing = {"method": "tools/call", "params": {"name": "game_instances"}}
        call = {"method": "tools/call", "params": {"name": "game_call",
                "arguments": {"instance": endpoint.parent.name, "name": "game_get_state"}}}
        live, state = call_bridge("derivean_mcp.py", [listing, call])
        assert first.pid in {entry["pid"] for entry in live["structuredContent"]["instances"]}
        assert state["structuredContent"]["acceptedTicks"] == 1
        with connected(endpoint) as client:
            assert client.request("tools/list")["error"]["code"] == -32000
            discover(client)
            client.send_raw("x" * 32769 + "\n")
            assert client.receive()["error"]["code"] == -32700
            assert client.await_step()["elapsedSeconds"] == 2
            client.send_raw('{"jsonrpc":"2.0","id":9')
        with connected(endpoint) as client:
            discover(client)
            assert client.call("game_get_state")["elapsedSeconds"] == 2
    try:
        connect(endpoint)
        raise AssertionError("Closed game still accepted a connection")
    except OSError:
        pass
    assert call_bridge("derivean_mcp.py", [call])[0]["isError"]
    print("Private endpoints, explicit selection, raw and project bridges, framing, reconnect and cleanup passed")


def verify_backpressure(binary):
    with game_process(binary) as (process, endpoint):
        with connected(endpoint) as client:
            discover(client)
            client.connection.setsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF, 4096)
            # Do not drain replies. The slow reader must lose only its own connection.
            client.send_raw("".join(json.dumps({"jsonrpc": "2.0", "id": number, "method": "tools/list"},
                                               separators=(",", ":")) + "\n" for number in range(70)))
            time.sleep(12)
            assert process.poll() is None
            client.connection.settimeout(4)
            try:
                while client.connection.recv(65536):
                    pass
            except ConnectionResetError:
                pass
        with connected(endpoint) as client:
            discover(client)
            assert client.call("game_get_state")["completedTicks"] == 0
    print("Stalled client released without stopping the game")


def verify_no_renderer(binary):
    environment = dict(os.environ, SDL_GPU_DRIVER="unavailable", SDL_VIDEO_DRIVER="unavailable")
    with game_process(binary, environment=environment) as (process, endpoint), connected(endpoint) as client:
        discover(client)
        client.call("game_step", {"seconds": 0.25})
        state = client.await_step()
        client.call("game_screenshot", expect_error=True)
        assert client.call("game_get_state")["elapsedClock"] == state["elapsedClock"]
        assert client.call("game_get_planet_cell", {"cellIndex": 42})["snapshotRevision"] == state["snapshotRevision"]
        client.call("game_step", {"seconds": 0.25})
        assert client.await_step()["elapsedSeconds"] == 0.5 and window_count(process) == 0
    print("Headless steps and cell reads survived disabled video and GPU drivers")


def read_frame(client, directory, view):
    start = time.monotonic()
    image = client.call("game_screenshot")
    path = Path(image["path"])
    assert image["view"] == view and path.parent == directory and path.is_file(), image
    data = path.read_bytes()
    assert data.startswith(b"\x89PNG\r\n\x1a\n") and data.endswith(b"IEND\xaeB`\x82")
    assert struct.unpack(">II", data[16:24]) == (image["width"], image["height"])
    print(path.name, view["projection"], view["layer"], len(data), "bytes", round(time.monotonic()-start, 3), "s")
    return image, data


def verify_frames(binary, headless):
    with game_process(binary, "--generation-inspector", headless=headless) as (process, endpoint):
        with connected(endpoint) as client:
            tools = discover(client)
            assert "game_screenshot" in tools
            layers = tools["game_set_view"]["properties"]["layer"]["enum"]
            assert set(layers) == {"cell-area", "natural-surface", "solar-irradiance", "solar-energy",
                                   "surface-contact-temperature", "silicate-vapor", "free-surface",
                                   "pressure", "pressure-anomaly", "flow-speed", "density", "advected-mass",
                                   "magma-temperature", "magma-buoyancy", "cell-volume", "specific-internal-energy", "melt-fraction"}
            first = client.call("game_screenshot")
            assert first["view"]["hudVisible"] is (not headless)
            assert window_count(process) == int(not headless)
            initial = client.call("game_set_running", {"running": False})
            client.call("game_step", {"seconds": 0.5})
            state = client.await_step()
            assert state["snapshotRevision"] == initial["snapshotRevision"] + 1 and state["completedTicks"] == 1
            assert state["elapsedSeconds"] == 0.5 and state["running"] is False
            for invalid in ({"projection": "invalid"}, {"layer": "invalid", "grid": False},
                            {"unexpected": True}, {"depthMeters": state["planetRadiusMeters"] + 1},
                            {"depthMeters": state["planetRadiusMeters"] - state["outerRadiusMeters"] - 1}, {}):
                client.call("game_set_view", invalid, expect_error=True)
            assert client.call("game_get_state")["view"] == state["view"]
            for layer in layers:
                assert client.call("game_set_view", {"layer": layer})["layer"] == layer
            if headless:
                client.call("game_set_view", {"hudVisible": True}, expect_error=True)
            variations = [{"projection": "globe", "layer": "cell-area", "grid": False,
                           "hudVisible": False},
                          {"grid": True}, {"layer": "cell-volume", "depthMeters": state["planetRadiusMeters"]},
                          {"projection": "flat", "layer": "cell-area"}, {"layer": "solar-irradiance"},
                          {"layer": "solar-energy"}, {"layer": "free-surface"}, {"layer": "magma-temperature"},
                          {"layer": "specific-internal-energy", "depthMeters": state["magmaOcean"]["upperLayerDepthMeters"]},
                          {"layer": "pressure"}, {"layer": "pressure-anomaly"},
                          {"layer": "flow-speed"}, {"layer": "density"}, {"layer": "advected-mass"},
                          {"layer": "surface-contact-temperature"}, {"layer": "silicate-vapor"},
                          {"layer": "magma-buoyancy"}, {"layer": "cell-volume", "depthMeters": -2000},
                          {"depthMeters": state["planetRadiusMeters"]},
                          {"layer": "melt-fraction"}, {"layer": "natural-surface"}]
            if headless:
                client.call("game_set_view", {"inspectorPage": "planet"}, expect_error=True)
            else:
                client.call("game_set_view", {"inspectorPage": "unknown"}, expect_error=True)
                variations.append({"hudVisible": True, "inspectorPage": "planet"})
                variations.append({"inspectorPage": "location"})
            previous = None
            for settings in variations:
                view = client.call("game_set_view", settings)
                image, data = read_frame(client, endpoint.parent, view)
                assert data != previous, settings
                previous = data
                for field in ("snapshotRevision", "worldRunIdentifier", "elapsedClock"):
                    assert image[field] == state[field]
                last = Path(image["path"])
            assert client.call("game_get_state")["elapsedClock"] == state["elapsedClock"]
        with connected(endpoint) as client:
            discover(client)
            again = client.call("game_get_state")
            for field in ("snapshotRevision", "worldRunIdentifier", "elapsedClock", "acceptedTicks", "completedTicks"):
                assert again[field] == state[field]
            assert window_count(process) == int(not headless)
            assert last.read_bytes() == previous
            reset = client.call("game_reset")
            image = client.call("game_screenshot")
            assert image["worldRunIdentifier"] == reset["worldRunIdentifier"] != state["worldRunIdentifier"]
            assert image["elapsedClock"] == reset["elapsedClock"]
            assert len(list(endpoint.parent.glob("*.png"))) <= 8
    assert not last.exists()
    print("Headless" if headless else "Window", "confirmed globe, flat map, cell areas, cubed-sphere grid and reset passed")


def verify_player_reset(binary):
    settings = {"projection": "flat", "layer": "natural-surface", "grid": False, "hudVisible": False}
    with game_process(binary, headless=False) as (_, endpoint), connected(endpoint) as client:
        discover(client)
        client.call("game_reset")
        client.call("game_set_view", {"probeCellIndex": 0}, expect_error=True)
        client.call("game_set_view", {"layer": "cell-area"})
        reset = client.call("game_reset")
        view = client.call("game_set_view", settings)
        image, direct = read_frame(client, endpoint.parent, view)
        client.call("game_set_view", {"layer": "cell-area"})
        assert client.call("game_set_view", settings) == view
        control, restored = read_frame(client, endpoint.parent, view)
        assert image["snapshotRevision"] == control["snapshotRevision"] == reset["snapshotRevision"]
        assert direct == restored, "Player reset left stale map overlays"
    print("Player reset restores matching map and mesh")


def verify_archive(binary):
    with game_process(binary) as (_, endpoint), connected(endpoint) as client:
        discover(client)
        client.call("game_set_view", {"projection": "globe"})
        client.call("game_set_view", {"projection": "surface"})
        original = client.call("game_screenshot")
        assert original["view"]["projection"] == "surface"
        client.call("game_set_view", {"projection": "flat", "layer": "cell-area"})
        assert client.call("game_set_view", original["view"]) == original["view"]
        reopened = client.call("game_set_view", {"layer": original["view"]["layer"]})
        assert reopened["projection"] == original["view"]["mapProjection"] == "globe"
        client.call("game_set_view", {"projection": "flat", "mapProjection": "globe"}, expect_error=True)
        client.call("game_set_view", original["view"])
        files = [Path(original["path"])] + [Path(client.call("game_screenshot")["path"]) for _ in range(7)]
        blocked = endpoint.parent / "frame-9.png"
        blocked.mkdir()
        try:
            client.call("game_screenshot", expect_error=True)
        finally:
            blocked.rmdir()
        assert all(path.is_file() for path in files) and not list(endpoint.parent.glob("*.part"))
        assert Path(client.call("game_screenshot")["path"]).is_file()
        assert not files[0].exists() and all(path.is_file() for path in files[1:])
    if os.name != "nt":
        limit = ("import os, resource, signal, sys; signal.signal(signal.SIGXFSZ,signal.SIG_IGN); "
                 "resource.setrlimit(resource.RLIMIT_FSIZE,(4096,4096)); os.execv(sys.argv[1],sys.argv[1:])")
        with game_process(binary, launcher=(sys.executable, "-c", limit)) as (_, endpoint), connected(endpoint) as client:
            discover(client)
            client.call("game_screenshot", expect_error=True)
            assert not list(endpoint.parent.glob("frame-*"))
            client.call("game_step", {"seconds": 2})
            assert client.await_step()["elapsedSeconds"] == 2
    print("Failed image writes preserve the archive and the simulation")


def verify_local(binary):
    verify_discovery(binary)
    verify_no_renderer(binary)
    verify_frames(binary, True)
    verify_frames(binary, False)
    verify_player_reset(binary)
    verify_archive(binary)
    verify_backpressure(binary)


if __name__ == "__main__":
    verify_local(Path(sys.argv[1] if len(sys.argv) > 1 else ".out/app/derivean").resolve())
