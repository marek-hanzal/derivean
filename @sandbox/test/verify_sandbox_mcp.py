"""Headless MCP smoke verification for standalone derivean-sandbox."""

from argparse import ArgumentParser
import json
from pathlib import Path
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "@app" / "tools"))

from mcp_bridge import connect, instances  # noqa: E402


EXPECTED_TOOLS = {
    "sandbox_get_state",
    "sandbox_list_scenes",
    "sandbox_select_scene",
    "sandbox_move_surface",
    "sandbox_screenshot",
    "game_inspect_surface_point",
}


class SandboxMcpClient:
    def __init__(self, endpoint):
        self.connection = connect(endpoint)
        self.reader = self.connection.makefile("rb")
        self.connection.settimeout(60)
        self.next_identifier = 1

    def close(self):
        try:
            self.reader.close()
        finally:
            self.connection.close()

    def send(self, payload):
        self.connection.sendall((json.dumps({"jsonrpc": "2.0", **payload}) + "\n").encode())

    def request(self, method, params=None):
        identifier = self.next_identifier
        self.next_identifier += 1
        self.send({"id": identifier, "method": method, "params": params or {}})
        line = self.reader.readline()
        if not line:
            raise RuntimeError(f"Sandbox MCP socket closed while waiting for {method}")
        response = json.loads(line)
        if response.get("id") != identifier or "result" not in response:
            raise RuntimeError(f"Unexpected MCP response for {method}: {response}")
        return response["result"]

    def call_tool(self, tool_name, arguments=None, expect_error=False):
        result = self.request("tools/call", {"name": tool_name, "arguments": arguments or {}})
        if expect_error:
            if not result.get("isError"):
                raise AssertionError(f"Expected error for {tool_name}, got: {result}")
            return result
        if result.get("isError") or "structuredContent" not in result:
            raise AssertionError(f"Tool {tool_name} failed: {result}")
        return result["structuredContent"]


def wait_for_endpoint(process_identifier, timeout_seconds=30.0):
    deadline = time.monotonic() + timeout_seconds
    while time.monotonic() < deadline:
        for pid, endpoint in instances():
            if pid == process_identifier:
                return endpoint
        time.sleep(0.05)
    raise TimeoutError(f"Timed out waiting for derivean-sandbox MCP socket (pid={process_identifier})")


def verify_sandbox(executable_path, refinements):
    command = [
        str(executable_path),
        "--headless",
        "--mcp",
        "--refinements",
        str(refinements),
        "--width",
        "960",
        "--height",
        "540",
    ]
    process = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    client = None
    try:
        endpoint = wait_for_endpoint(process.pid)
        client = SandboxMcpClient(endpoint)
        init = client.request(
            "initialize",
            {
                "protocolVersion": "2025-11-25",
                "capabilities": {},
                "clientInfo": {"name": "sandbox-smoke", "version": "1.0"},
            },
        )
        assert init["serverInfo"]["name"] == "derivean-sandbox", init
        client.send({"method": "notifications/initialized"})

        tool_definitions = {tool["name"]: tool for tool in client.request("tools/list")["tools"]}
        assert set(tool_definitions) == EXPECTED_TOOLS, tool_definitions
        duration_schema = tool_definitions["sandbox_move_surface"]["inputSchema"]["properties"]["durationSeconds"]
        assert (duration_schema["minimum"], duration_schema["maximum"]) == (0, 60), duration_schema

        # 1. Boots directly into 3D sandbox surface with no Home/orbital step required.
        initial_state = client.call_tool("sandbox_get_state")
        assert initial_state["application"] == "derivean-sandbox", initial_state
        assert initial_state["worldAvailable"] is True, initial_state
        assert initial_state["surface"]["active"] is True, initial_state
        assert initial_state["clayGeometryMode"] is False, initial_state
        assert initial_state["surface"]["clayGeometryMode"] is False, initial_state
        assert initial_state["weatherPreset"] == "cumulus-high", initial_state
        assert initial_state["activeScene"]["identifier"] == "jointed-arenite-pillars", initial_state

        # 2. Lists all 10 deterministic showcase islands.
        scene_listing = client.call_tool("sandbox_list_scenes")
        assert scene_listing["sceneCount"] == 10 and len(scene_listing["scenes"]) == 10, scene_listing
        scene_ids = {scene["identifier"] for scene in scene_listing["scenes"]}
        assert {
            "jointed-arenite-pillars",
            "carbonate-cascade-terrace",
            "prismatic-basalt-outcrop",
            "bolide-impact-field",
            "humus-canopy-floor",
        }.issubset(scene_ids), scene_ids

        # 3. Capture PNG on default scene (Jointed Arenite Pillar Field) and verify non-blank image.
        first_shot = client.call_tool("sandbox_screenshot")
        first_png = Path(first_shot["path"]).read_bytes()
        assert first_png.startswith(b"\x89PNG"), first_shot
        assert first_shot["width"] == 960 and first_shot["height"] == 540, first_shot
        assert first_shot["nonBlank"] is True, first_shot
        assert first_shot["activeScene"]["identifier"] == "jointed-arenite-pillars", first_shot

        # 3b. Exercise game_inspect_surface_point with live Meso & 4-section provenance + overlay toggle.
        inspected = client.call_tool("game_inspect_surface_point", {"showOverlay": True})
        assert inspected["hit"] is True and inspected["overlayVisible"] is True, inspected
        assert inspected["isolationKeys"]["sandboxSceneIdentifier"] == "jointed-arenite-pillars", inspected
        assert len(inspected["geologyAndMeso"]["archetypeWeights"]) >= 1, inspected
        overlay_shot = client.call_tool("sandbox_screenshot")
        overlay_png = Path(overlay_shot["path"]).read_bytes()
        assert overlay_png.startswith(b"\x89PNG") and overlay_png != first_png, overlay_shot
        closed_inspector = client.call_tool("game_inspect_surface_point", {"showOverlay": False})
        assert closed_inspector["overlayVisible"] is False, closed_inspector

        # 4. Instantly switch to Carbonate Cascade Terrace, move/adjust lighting, and capture a second non-blank PNG.
        switched = client.call_tool(
            "sandbox_select_scene",
            {"scene": "carbonate-cascade-terrace", "lightingPreset": "golden"},
        )
        assert switched["activeScene"]["identifier"] == "carbonate-cascade-terrace", switched
        assert switched["lightingPreset"] == "golden", switched
        assert abs(switched["surface"]["latitudeDegrees"] - (-12.0)) < 1.0, switched
        assert abs(switched["surface"]["longitudeDegrees"] - (-38.0)) < 1.0, switched

        moved = client.call_tool(
            "sandbox_move_surface",
            {"forward": 1.0, "durationSeconds": 0.25, "flashlightMode": "pocket"},
        )
        assert moved["surface"]["flashlightMode"] == "pocket", moved
        client.call_tool("sandbox_move_surface", {"forward": 1.0, "durationSeconds": 60.1}, expect_error=True)
        client.call_tool("sandbox_move_surface", {"forward": 1.0, "durationSeconds": -1.0}, expect_error=True)

        # Verify setAltitudeMeters takes effect while already flying (#852).
        high_flight = client.call_tool("sandbox_move_surface", {"flying": True, "altitudeMeters": 25.0})
        assert high_flight["surface"]["flying"] is True, high_flight
        higher_flight = client.call_tool("sandbox_move_surface", {"altitudeMeters": 45.0})
        assert abs(higher_flight["surface"]["altitudeMeters"] - 45.0) < 0.5, higher_flight

        second_shot = client.call_tool("sandbox_screenshot", {"hideUserInterface": True})
        second_png = Path(second_shot["path"]).read_bytes()
        assert second_png.startswith(b"\x89PNG") and second_png != first_png, second_shot
        assert second_shot["nonBlank"] is True, second_shot
        assert second_shot["clayGeometryMode"] is False, second_shot
        assert second_shot["activeScene"]["identifier"] == "carbonate-cascade-terrace", second_shot

        # 5. Toggle Clay Mode on/off via MCP and confirm neutral matte grey rendering differs from PBR.
        clay_enabled = client.call_tool("sandbox_move_surface", {"clayGeometryMode": True})
        assert clay_enabled["clayGeometryMode"] is True, clay_enabled
        assert clay_enabled["surface"]["clayGeometryMode"] is True, clay_enabled
        clay_shot = client.call_tool("sandbox_screenshot", {"hideUserInterface": True})
        clay_png = Path(clay_shot["path"]).read_bytes()
        assert clay_png.startswith(b"\x89PNG") and clay_png != second_png, clay_shot
        assert clay_shot["nonBlank"] is True and clay_shot["clayGeometryMode"] is True, clay_shot
        clay_disabled = client.call_tool("sandbox_move_surface", {"clayGeometryMode": False})
        assert clay_disabled["clayGeometryMode"] is False, clay_disabled
        assert clay_disabled["surface"]["clayGeometryMode"] is False, clay_disabled

        # 5b. Switch Cloud / Weather presets via MCP and reject invalid preset names cleanly.
        for weather_identifier in ("clear", "alpine-low", "d6-overcast", "cumulus-high"):
            weather_state = client.call_tool("sandbox_move_surface", {"weatherPreset": weather_identifier})
            assert weather_state["weatherPreset"] == weather_identifier, weather_state
        client.call_tool("sandbox_move_surface", {"weatherPreset": "nonexistent-weather"}, expect_error=True)

        # 6. Reject invalid scene identifiers cleanly.
        client.call_tool("sandbox_select_scene", {"scene": "nonexistent-island"}, expect_error=True)

        print(
            f"[sandbox-mcp-smoke] PASS scenes={scene_listing['sceneCount']} "
            f"shot1(luma={first_shot['meanLuminance']:.3f},std={first_shot['standardDeviationLuminance']:.3f}) "
            f"shot2(luma={second_shot['meanLuminance']:.3f},std={second_shot['standardDeviationLuminance']:.3f}) "
            f"clay(luma={clay_shot['meanLuminance']:.3f},std={clay_shot['standardDeviationLuminance']:.3f})"
        )
    finally:
        if client is not None:
            client.close()
        process.send_signal(signal.SIGTERM)
        stdout_text, stderr_text = process.communicate(timeout=15)
        if process.returncode != 0:
            raise AssertionError(
                f"derivean-sandbox exited with code {process.returncode}\nstdout:\n{stdout_text}\nstderr:\n{stderr_text}"
            )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, nargs="?", default=Path(".out/sandbox/derivean-sandbox"))
    parser.add_argument("--refinements", type=int, default=4, help="Voronoi subdivision level for smoke run")
    parsed_arguments = parser.parse_args()
    verify_sandbox(parsed_arguments.executable.resolve(), parsed_arguments.refinements)
