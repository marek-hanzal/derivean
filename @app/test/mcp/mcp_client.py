"""Stdio JSON-RPC client and game process context manager for DeRivean MCP verification."""

from contextlib import contextmanager
import json
import queue
import subprocess
import threading
import time


class Client:
    def __init__(self, process):
        self.process = process
        self.responses = queue.Queue()
        self.identifier = 0
        threading.Thread(target=self.read_responses, daemon=True).start()

    def read_responses(self):
        for line in self.process.stdout:
            self.responses.put(line)
        self.responses.put(None)

    def send(self, message):
        self.send_raw(json.dumps({"jsonrpc": "2.0", **message}) + "\n")

    def send_raw(self, message):
        self.process.stdin.write(message)
        self.process.stdin.flush()

    def receive(self):
        line = self.responses.get(timeout=15)
        assert line is not None, "The game closed its stdout"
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
def open_game(binary, *arguments):
    with subprocess.Popen([binary, "--mcp", *arguments], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          text=True, encoding="utf-8") as process:
        client = Client(process)
        try:
            yield client
            process.stdin.close()
            assert process.wait(timeout=10) == 0
        finally:
            if process.poll() is None:
                process.kill()


def discover(client):
    response = client.request("initialize", {
        "protocolVersion": "2025-11-25",
        "capabilities": {},
        "clientInfo": {"name": "derivean-stdio-test", "version": "1.0.0"},
    })
    assert response["result"]["protocolVersion"] == "2025-11-25", response
    client.send({"method": "notifications/initialized"})
    definitions = client.request("tools/list")["result"]["tools"]
    assert all(tool["description"] and tool["inputSchema"]["type"] == "object" for tool in definitions)
    return {tool["name"]: tool["inputSchema"] for tool in definitions}
