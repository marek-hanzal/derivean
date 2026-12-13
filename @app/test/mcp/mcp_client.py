"""Socket JSON-RPC client and independent game process for MCP verification."""

from contextlib import contextmanager
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from mcp_bridge import connect, select_instance


class Client:
    def __init__(self, connection):
        self.connection = connection
        connection.settimeout(30)
        self.responses = connection.makefile("rb")
        self.identifier = 0

    def close(self):
        self.responses.close()
        self.connection.close()

    def send(self, message):
        self.send_raw(json.dumps({"jsonrpc": "2.0", **message}) + "\n")

    def send_raw(self, message):
        self.connection.sendall(message.encode("utf-8"))

    def receive(self):
        line = self.responses.readline()
        assert line, "The game closed its socket"
        response = json.loads(line)
        assert response["jsonrpc"] == "2.0", response
        return response

    def request(self, method, parameters=None):
        self.identifier += 1
        self.send({"id": self.identifier, "method": method, "params": parameters or {}})
        response = self.receive()
        assert response["id"] == self.identifier, response
        return response

    def call(self, name, arguments=None, *, expect_error=False):
        result = self.request("tools/call", {"name": name, "arguments": arguments or {}})["result"]
        if expect_error:
            assert result["isError"] and result["content"][0]["text"], result
            return
        assert not result.get("isError"), result
        data = result["structuredContent"]
        assert json.loads(result["content"][0]["text"]) == data, result
        return data

    def step(self, seconds):
        queued = self.call("game_step", {"seconds": seconds})
        state = self.await_step()
        assert state["status"] == "ready" and not state["running"], state["status"]
        assert state["worldRunIdentifier"] == queued["worldRunIdentifier"]
        assert state["elapsedClock"] == state["targetClock"] == queued["targetClock"]
        assert state["acceptedTicks"] == state["completedTicks"] == queued["acceptedTicks"]
        return state

    def await_step(self, timeout_seconds=600):
        start = time.monotonic()
        deadline = start + timeout_seconds
        previous_progress = 0.0
        pending_snapshot = None
        while time.monotonic() < deadline:
            readings = self.call("game_get_state")
            progress = readings["pendingStepProgressFraction"]
            if readings["status"] != "computing":
                assert progress is None, progress
                return readings
            assert previous_progress <= progress <= 1.0, (previous_progress, progress)
            previous_progress = progress
            snapshot = tuple(readings[field] for field in (
                "worldRunIdentifier", "snapshotRevision", "elapsedClock", "targetClock", "generationProgressFraction"))
            assert pending_snapshot is None or snapshot == pending_snapshot, (pending_snapshot, snapshot)
            pending_snapshot = snapshot
            time.sleep(0.02 if time.monotonic() - start < 1 else 0.2)
        raise AssertionError(f"Step timed out after {timeout_seconds}s at {previous_progress:.2%}, {pending_snapshot}")


@contextmanager
def game_process(binary, *arguments, headless=True, environment=None, launcher=()):
    flags = subprocess.CREATE_NEW_PROCESS_GROUP if os.name == "nt" else 0
    command = [*launcher, binary, "--mcp", *(["--headless"] if headless else []), *arguments]
    process = subprocess.Popen(command, stdin=subprocess.DEVNULL, env=environment, creationflags=flags)
    endpoint = None
    try:
        deadline = time.monotonic() + 30
        while time.monotonic() < deadline:
            assert process.poll() is None, process.returncode
            try:
                endpoint = select_instance(process.pid)
                break
            except OSError:
                time.sleep(0.03)
        assert endpoint, "No local socket"
        yield process, endpoint
    finally:
        if process.poll() is None:
            process.send_signal(signal.CTRL_BREAK_EVENT if os.name == "nt" else signal.SIGTERM)
        try:
            assert process.wait(timeout=15) == 0
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()
            raise
        if endpoint:
            assert not endpoint.parent.exists(), endpoint


@contextmanager
def connected(endpoint):
    client = Client(connect(endpoint))
    try:
        yield client
    finally:
        client.close()


@contextmanager
def open_game(binary, *arguments):
    with game_process(binary, *arguments) as (_, endpoint), connected(endpoint) as client:
        yield client


def discover(client):
    response = client.request("initialize", {
        "protocolVersion": "2025-11-25",
        "capabilities": {},
        "clientInfo": {"name": "derivean-socket-test", "version": "1.0.0"},
    })
    assert response["result"]["protocolVersion"] == "2025-11-25", response
    client.send({"method": "notifications/initialized"})
    definitions = client.request("tools/list")["result"]["tools"]
    assert all(tool["description"] and tool["inputSchema"]["type"] == "object" for tool in definitions)
    return {tool["name"]: tool["inputSchema"] for tool in definitions}
