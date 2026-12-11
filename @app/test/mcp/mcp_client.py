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

    # Full generation resolves the first mechanical transition before publishing.
    def await_step(self, timeout_seconds=300):
        deadline = time.monotonic() + timeout_seconds
        while time.monotonic() < deadline:
            readings = self.call("game_get_state")
            if readings["status"] != "computing":
                return readings
            time.sleep(0.02)
        raise AssertionError("The scheduled simulation step timed out")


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
