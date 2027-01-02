"""Exercise the local endpoint with and without a desktop, renderer, or attached host."""

import json
import math
import os
from pathlib import Path
import socket
import struct
import subprocess
import sys
import time

from mcp_client import connected, discover, game_process
from mcp_bridge import connect, select_instance
from verify_planet_capture import verify_captures
from verify_planet_control import MAXIMUM, NATIVE_TOOLS, START, verify_precision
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


def verify_storage_refusals(client, schemas):
    save_schema = schemas["game_save_planet"]
    assert "required" not in save_schema and set(save_schema["properties"]) == {"slot", "path"}, save_schema
    load_schema = schemas["game_load_planet"]
    assert "required" not in load_schema and set(load_schema["properties"]) == {
        "slot",
        "path",
        "checkpointStep",
    }, load_schema
    for tool in ("game_save_planet", "game_load_planet"):
        slot_schema = schemas[tool]["properties"]["slot"]
        assert (slot_schema["type"], slot_schema["minLength"], slot_schema["maxLength"]) == ("string", 1, 32)
        for slot in (None, True, 12, "", ".", "..", "../planet", "world/slot", "world\\slot",
                     "/tmp/world", "C:\\planet", "world\x00slot", "world\n", "Planet", "planéta", "x" * 33):
            client.call(tool, {"slot": slot}, expect_error=True)
        client.call(tool, {"path": "world.planet"}, expect_error=True)
        client.call(tool, {"slot": "valid", "path": "world.drvplanet"}, expect_error=True)
    client.call("game_save_planet", expect_error=True)
    client.call("game_load_planet", {"slot": "nonexistent-slot"}, expect_error=True)


def verify_diagnostics_discovery(client, schemas):
    tool = "game_get_planet_diagnostics"
    schema = schemas[tool]
    assert "required" not in schema and set(schema["properties"]) == {"previous"}, schema
    previous = schema["properties"]["previous"]
    keys = {"runIdentity", "revision", "timeMode"}
    assert previous["type"] == "object" and previous["additionalProperties"] is False, previous
    assert set(previous["properties"]) == set(previous["required"]) == keys, previous
    assert previous["properties"]["timeMode"]["enum"] == ["deepTime", "dayTime"], previous
    assert previous["properties"]["runIdentity"]["oneOf"] == previous["properties"]["revision"]["oneOf"]

    cursor = {"runIdentity": MAXIMUM, "revision": 1, "timeMode": "deepTime"}
    expected = {"worldAvailable": False, "continuity": {"status": "gap", "reason": "noWorld"},
                "lastInterval": {"availability": "unavailable", "reason": "noWorld"}}
    assert client.call(tool) == client.call(tool, {"previous": cursor}) == expected
    for invalid in (None, [], {}, {"runIdentity": "1", "revision": "1"}, {**cursor, "extra": False},
                    {**cursor, "runIdentity": str(2**64)}, {**cursor, "revision": "01"},
                    {**cursor, "revision": 2**53}, {**cursor, "timeMode": "unknown"}):
        client.call(tool, {"previous": invalid}, expect_error=True)
    client.call(tool, cursor, expect_error=True)


def verify_discovery(binary):
    invalid = subprocess.run([binary, "--headless"], capture_output=True, timeout=5,
                             env=dict(os.environ, SDL_VIDEO_DRIVER="invalid"))
    assert invalid.returncode != 0 and b"--mcp --headless" in invalid.stderr
    with game_process(binary) as (first, endpoint), game_process(binary, "--inspect") as (other, second):
        assert select_instance(first.pid) == endpoint != select_instance(other.pid) == second
        if os.name != "nt":
            assert endpoint.parent.stat().st_mode & 0o077 == 0
        try:
            select_instance()
            raise AssertionError("Multiple games require an explicit selection")
        except OSError as error:
            assert "Multiple" in str(error)
        query = {"method": "tools/call", "params": {"name": "game_get_state"}}
        assert_worldless_state(call_bridge("mcp_bridge.py", [query], "--pid", str(first.pid))[0]["structuredContent"], True)
        with connected(second) as client:
            discover(client)
            assert_worldless_state(client.call("game_get_state"), True, True)
        listing = {"method": "tools/call", "params": {"name": "game_instances"}}
        call = {"method": "tools/call", "params": {"name": "game_call",
                "arguments": {"instance": endpoint.parent.name, "name": "game_get_state"}}}
        discovery = {"method": "tools/call", "params": {"name": "game_call",
                     "arguments": {"instance": endpoint.parent.name}}}
        live, native, reply = call_bridge("derivean_mcp.py", [listing, discovery, call])
        assert {tool["name"] for tool in native["structuredContent"]["tools"]} == NATIVE_TOOLS
        assert first.pid in {entry["pid"] for entry in live["structuredContent"]["instances"]}
        assert_worldless_state(reply["structuredContent"], True)
        with connected(endpoint) as client:
            assert client.request("tools/list")["error"]["code"] == -32000
            schemas = discover(client)
            verify_storage_refusals(client, schemas)
            verify_diagnostics_discovery(client, schemas)
            for name, arguments in (("game_get_state", []), ("game_screenshot", None), ("game_pause", 42)):
                response = client.request("tools/call", {"name": name, "arguments": arguments})
                assert response["error"]["code"] == -32602, response
            client.send_raw("x" * 32769 + "\n")
            assert client.receive()["error"]["code"] == -32700
            assert_worldless_state(client.call("game_get_state"), True)
            client.send_raw('{"jsonrpc":"2.0","id":9')
        with connected(endpoint) as client:
            discover(client)
            assert_worldless_state(client.call("game_get_state"), True)
        # Half-closed client (shutdown SHUT_WR immediately after sending request) must still receive its reply.
        with connected(endpoint) as client:
            half_close_payload = (
                json.dumps({"jsonrpc": "2.0", "id": 1, "method": "initialize",
                            "params": {"protocolVersion": "2025-11-25"}}) + "\n"
                + json.dumps({"jsonrpc": "2.0", "id": 2, "method": "tools/call",
                              "params": {"name": "game_get_state", "arguments": {}}}) + "\n"
            )
            client.send_raw(half_close_payload)
            client.connection.shutdown(socket.SHUT_WR)
            init_reply = client.receive()
            state_reply = client.receive()
            assert init_reply["id"] == 1 and "result" in init_reply, init_reply
            assert state_reply["id"] == 2, state_reply
            assert_worldless_state(state_reply["result"]["structuredContent"], True)
        start = {"method": "tools/call", "params": {"name": "game_call",
                 "arguments": {"instance": endpoint.parent.name, "name": "game_start_planet",
                               "arguments": {**START, "seed": MAXIMUM}}}}
        accepted, observed = call_bridge("derivean_mcp.py", [start, call])
        assert accepted["structuredContent"]["seed"] == observed["structuredContent"]["seed"] == MAXIMUM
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
                                               separators=(",", ":")) + "\n" for number in range(100)))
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
            assert_worldless_state(client.call("game_get_state"), True)
    print("Stalled client released without stopping the game")


WORLDLESS_STATE_KEYS = {
    "worldAvailable",
    "headless",
    "inspectorVisible",
    "performanceOverlayVisible",
    "clayGeometryMode",
    "temporalResolutionMode",
    "temporalFixedRenderScale",
    "framePacing",
    "displayOutput",
    "frameProfiler",
}
TEMPORAL_RESOLUTION_MODES = {"native", "fixed", "auto60", "auto120"}
FRAME_PACING_POLICIES = {"adaptive", "cap60", "cap120", "quietLaptop"}
QUIET_LAPTOP_MODES = {"auto", "on", "off"}
THROTTLE_STATES = {"active", "inputWake", "batteryCap", "modalQuiet", "unfocusedQuiet", "minimized"}
PRESENT_MODES = {"vsync", "mailbox", "immediate"}
POWER_SUPPLY_STATES = {"unknown", "onBattery", "pluggedIn"}
HIGH_DYNAMIC_RANGE_PREFERENCES = {"auto", "off"}
DISPLAY_OUTPUT_MODES = {"sdr", "edr", "hdr10"}
SWAPCHAIN_COMPOSITIONS = {"sdr", "sdrLinear", "hdrExtendedLinear", "hdr10St2084"}
SWAPCHAIN_TEXTURE_FORMATS = {
    "B8G8R8A8_UNORM",
    "R8G8B8A8_UNORM",
    "R16G16B16A16_FLOAT",
    "R10G10B10A2_UNORM",
    "other",
}
FRAME_PACING_KEYS = {
    "policy",
    "quietLaptopMode",
    "throttleState",
    "presentMode",
    "allowedFramesInFlight",
    "powerSupplyState",
    "detectedDisplayRefreshHertz",
    "activeTargetFrameRateHertz",
    "frameTimeJitterMilliseconds",
    "ninetyFifthPercentileJitterMilliseconds",
    "ninetyNinthPercentileJitterMilliseconds",
    "jitterSampleCount",
    "quietLaptopModeActive",
}
DISPLAY_OUTPUT_KEYS = {
    "hdrPreference",
    "activeOutputMode",
    "swapchainComposition",
    "swapchainTextureFormat",
    "displayHdrCapable",
    "supportsHdrExtendedLinear",
    "supportsHdr10St2084",
    "displayHdrHeadroom",
    "sdrPaperWhiteNits",
    "displayPeakLuminanceNits",
}
FRAME_PROFILER_KEYS = {
    "compileTimeEnabled",
    "frameSequenceNumber",
    "rollingFrameSampleCount",
    "lastFrameDurationMilliseconds",
    "fiftiethPercentileFrameTimeMilliseconds",
    "ninetyFifthPercentileFrameTimeMilliseconds",
    "ninetyNinthPercentileFrameTimeMilliseconds",
    "lastCpuZonesTotalMilliseconds",
    "lastGpuZonesTotalMilliseconds",
    "mallocCountPerFrame",
    "operatorNewCountPerFrame",
    "externalAllocationCountPerFrame",
    "allocatedBytesPerFrame",
    "rollingNinetyNinthPercentileMallocCount",
    "workQueueUtilization",
    "workQueueActiveWorkerMilliseconds",
    "workQueueCompletedBatchCount",
    "workQueueInFlightThreadCount",
    "workQueueThreadCapacity",
    "overflowedZoneCount",
    "topCpuZones",
    "topGpuZones",
}
FRAME_PROFILER_ZONE_KEYS = {
    "name",
    "identifier",
    "lastFrameMilliseconds",
    "fiftiethPercentileMilliseconds",
    "ninetyNinthPercentileMilliseconds",
    "maximumMilliseconds",
    "lastFrameCallCount",
    "rollingSampleCount",
}


def is_non_negative_integer(value):
    return isinstance(value, int) and not isinstance(value, bool) and value >= 0


def is_finite_non_negative_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value) and value >= 0.0


def assert_frame_pacing_schema(frame_pacing):
    assert isinstance(frame_pacing, dict) and set(frame_pacing) == FRAME_PACING_KEYS, frame_pacing
    assert frame_pacing["policy"] in FRAME_PACING_POLICIES, frame_pacing
    assert frame_pacing["quietLaptopMode"] in QUIET_LAPTOP_MODES, frame_pacing
    assert frame_pacing["throttleState"] in THROTTLE_STATES, frame_pacing
    assert frame_pacing["presentMode"] in PRESENT_MODES, frame_pacing
    assert is_non_negative_integer(frame_pacing["allowedFramesInFlight"]) and frame_pacing["allowedFramesInFlight"] >= 1, frame_pacing
    assert frame_pacing["powerSupplyState"] in POWER_SUPPLY_STATES, frame_pacing
    for key in (
        "detectedDisplayRefreshHertz",
        "activeTargetFrameRateHertz",
        "frameTimeJitterMilliseconds",
        "ninetyFifthPercentileJitterMilliseconds",
        "ninetyNinthPercentileJitterMilliseconds",
    ):
        assert is_finite_non_negative_number(frame_pacing[key]), (key, frame_pacing)
    assert is_non_negative_integer(frame_pacing["jitterSampleCount"]), frame_pacing
    assert isinstance(frame_pacing["quietLaptopModeActive"], bool), frame_pacing


def assert_display_output_schema(display_output):
    assert isinstance(display_output, dict) and set(display_output) == DISPLAY_OUTPUT_KEYS, display_output
    assert display_output["hdrPreference"] in HIGH_DYNAMIC_RANGE_PREFERENCES, display_output
    assert display_output["activeOutputMode"] in DISPLAY_OUTPUT_MODES, display_output
    assert display_output["swapchainComposition"] in SWAPCHAIN_COMPOSITIONS, display_output
    assert display_output["swapchainTextureFormat"] in SWAPCHAIN_TEXTURE_FORMATS, display_output
    for key in ("displayHdrCapable", "supportsHdrExtendedLinear", "supportsHdr10St2084"):
        assert isinstance(display_output[key], bool), (key, display_output)
    assert is_finite_non_negative_number(display_output["displayHdrHeadroom"]) and display_output["displayHdrHeadroom"] >= 1.0, display_output
    assert is_finite_non_negative_number(display_output["sdrPaperWhiteNits"]) and display_output["sdrPaperWhiteNits"] > 0.0, display_output
    assert is_finite_non_negative_number(display_output["displayPeakLuminanceNits"]) and display_output["displayPeakLuminanceNits"] > 0.0, display_output


def assert_frame_profiler_schema(frame_profiler):
    assert isinstance(frame_profiler, dict) and set(frame_profiler) == FRAME_PROFILER_KEYS, frame_profiler
    assert isinstance(frame_profiler["compileTimeEnabled"], bool), frame_profiler
    for key in (
        "frameSequenceNumber",
        "rollingFrameSampleCount",
        "mallocCountPerFrame",
        "operatorNewCountPerFrame",
        "externalAllocationCountPerFrame",
        "allocatedBytesPerFrame",
        "rollingNinetyNinthPercentileMallocCount",
        "workQueueCompletedBatchCount",
        "workQueueInFlightThreadCount",
        "workQueueThreadCapacity",
        "overflowedZoneCount",
    ):
        assert is_non_negative_integer(frame_profiler[key]), (key, frame_profiler)
    for key in (
        "lastFrameDurationMilliseconds",
        "fiftiethPercentileFrameTimeMilliseconds",
        "ninetyFifthPercentileFrameTimeMilliseconds",
        "ninetyNinthPercentileFrameTimeMilliseconds",
        "lastCpuZonesTotalMilliseconds",
        "lastGpuZonesTotalMilliseconds",
        "workQueueUtilization",
        "workQueueActiveWorkerMilliseconds",
    ):
        assert is_finite_non_negative_number(frame_profiler[key]), (key, frame_profiler)
    for zone_list_key in ("topCpuZones", "topGpuZones"):
        zones = frame_profiler[zone_list_key]
        assert isinstance(zones, list), (zone_list_key, frame_profiler)
        for zone in zones:
            assert isinstance(zone, dict) and set(zone) == FRAME_PROFILER_ZONE_KEYS, zone
            assert isinstance(zone["name"], str) and isinstance(zone["identifier"], str), zone
            for metric_key in (
                "lastFrameMilliseconds",
                "fiftiethPercentileMilliseconds",
                "ninetyNinthPercentileMilliseconds",
                "maximumMilliseconds",
            ):
                assert is_finite_non_negative_number(zone[metric_key]), (metric_key, zone)
            assert is_non_negative_integer(zone["lastFrameCallCount"]), zone
            assert is_non_negative_integer(zone["rollingSampleCount"]), zone


def assert_worldless_state(observed, headless, inspector=False, performance_overlay=False, clay_geometry_mode=False):
    assert isinstance(observed, dict) and set(observed) == WORLDLESS_STATE_KEYS, observed
    assert observed["worldAvailable"] is False, observed
    assert observed["headless"] is headless, observed
    assert observed["inspectorVisible"] is inspector, observed
    assert observed["performanceOverlayVisible"] is performance_overlay, observed
    assert observed["clayGeometryMode"] is clay_geometry_mode, observed
    assert observed["temporalResolutionMode"] in TEMPORAL_RESOLUTION_MODES, observed
    render_scale = observed["temporalFixedRenderScale"]
    assert is_finite_non_negative_number(render_scale) and 0.6 <= render_scale <= 1.0, observed
    assert_frame_pacing_schema(observed["framePacing"])
    assert_display_output_schema(observed["displayOutput"])
    assert_frame_profiler_schema(observed["frameProfiler"])


def verify_no_renderer(binary):
    environment = dict(os.environ, SDL_GPU_DRIVER="unavailable", SDL_VIDEO_DRIVER="unavailable")
    with game_process(binary, environment=environment) as (process, endpoint), connected(endpoint) as client:
        discover(client)
        client.call("game_screenshot", expect_error=True)
        assert_worldless_state(client.call("game_get_state"), True)
        assert window_count(process) == 0
    print("Headless control works without video or graphics drivers")


def verify_start(binary, headless, inspect):
    arguments = ["--inspect"] if inspect else []
    with game_process(binary, *arguments, headless=headless) as (process, endpoint):
        with connected(endpoint) as client:
            assert set(discover(client)) == NATIVE_TOOLS
            image = client.call("game_screenshot")
            assert set(image) == {"path", "width", "height", "inspectorVisible"}
            assert image["inspectorVisible"] is inspect
            path = Path(image["path"])
            assert path.parent == endpoint.parent
            data = path.read_bytes()
            assert data.startswith(b"\x89PNG\r\n\x1a\n") and data.endswith(b"IEND\xaeB`\x82")
            assert struct.unpack(">II", data[16:24]) == (image["width"], image["height"])
            assert window_count(process) == int(not headless)
            assert_worldless_state(client.call("game_get_state"), headless, inspect)
            for tool in ("game_get_planet_cell", "game_step", "game_reset", "game_save_checkpoint", "game_unknown"):
                result = client.request("tools/call", {"name": tool, "arguments": {"cellIndex": 42}})["result"]
                message = result["content"][0]["text"]
                assert result["isError"] and "no planet" in message and "structuredContent" not in result
                assert "Unknown game tool" in message and "tools/list" in message and "game_start_planet" not in message
            handled_without_run = {"game_get_state", "game_get_planet_diagnostics", "game_screenshot", "game_start_planet",
                                   "game_save_planet", "game_load_planet"}
            for name in NATIVE_TOOLS - handled_without_run:
                result = client.request("tools/call", {"name": name})["result"]
                assert result["isError"] and "no planet" in result["content"][0]["text"] and "structuredContent" not in result
            client.call("game_get_state", {"seed": 42}, expect_error=True)
        with connected(endpoint) as client:
            discover(client)
            assert_worldless_state(client.call("game_get_state"), headless, inspect)
            assert path.read_bytes() == data
    assert not path.exists()
    print("No world, screenshot, rejection, reconnect and clean shutdown passed", {"headless": headless, "inspector": inspect})


def verify_archive(binary):
    with game_process(binary) as (_, endpoint), connected(endpoint) as client:
        discover(client)
        files = [Path(client.call("game_screenshot")["path"]) for _ in range(8)]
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
            assert_worldless_state(client.call("game_get_state"), True)
    print("Failed image writes preserve the archive and availability")


def verify_local(binary):
    verify_discovery(binary)
    verify_no_renderer(binary)
    for headless in (True, False):
        for inspect in (False, True):
            verify_start(binary, headless, inspect)
    verify_archive(binary)
    verify_precision(binary)
    verify_captures(binary)
    verify_backpressure(binary)
