"""Local project MCP entry point. Discovery works even if Codex starts before the game."""

import json
import sys

from mcp_bridge import connect, instances


def definition(name, description, properties, required):
    return {"name": name, "description": description,
            "inputSchema": {"type": "object", "properties": properties,
                            "required": required, "additionalProperties": False}}


TOOLS = [
    definition("game_instances", "List local DeRivean instances. No game is launched.", {}, []),
    definition("game_call", "Call a tool on one listed instance. Omit name to discover live tool schemas. "
               "Start visual inspection with game_screenshot and open its local PNG path before reading measurements. "
               "Use game_set_view for layers and projections.",
               {"instance": {"type": "string"}, "name": {"type": "string"}, "arguments": {"type": "object"}},
               ["instance"]),
]


def content(data):
    return {"content": [{"type": "text", "text": json.dumps(data)}], "structuredContent": data}


def call_game(endpoint, name, arguments):
    with connect(endpoint) as connection, connection.makefile("rb") as reader:
        connection.settimeout(30)

        def send(message):
            connection.sendall((json.dumps({"jsonrpc": "2.0", **message}) + "\n").encode())

        def request(identifier, method, parameters):
            send({"id": identifier, "method": method, "params": parameters})
            line = reader.readline()
            if not line:
                raise OSError("Socket closed or busy. Check game_instances.")
            response = json.loads(line)
            if response.get("id") != identifier or "result" not in response:
                raise ValueError(response.get("error", {}).get("message", "Invalid game response"))
            return response["result"]

        request(1, "initialize", {"protocolVersion": "2025-11-25", "capabilities": {},
                                 "clientInfo": {"name": "derivean-local", "version": "1.0"}})
        send({"method": "notifications/initialized"})
        if name is None:
            return content(request(2, "tools/list", {}))
        return request(2, "tools/call", {"name": name, "arguments": arguments})


def invoke(parameters):
    name = parameters.get("name")
    options = parameters.get("arguments", {})
    if not isinstance(options, dict):
        raise ValueError("Expected object arguments.")
    available = {path.parent.name: (identifier, path) for identifier, path in instances()}
    if name == "game_instances" and not options:
        return content({"instances": [{"instance": key, "pid": process} for key, (process, _) in available.items()]})
    if name != "game_call" or set(options) - {"instance", "name", "arguments"}:
        raise ValueError("Unknown tool or arguments.")
    instance = options.get("instance")
    if not isinstance(instance, str) or instance not in available:
        raise ValueError("Select an active instance using game_instances.")
    return call_game(available[instance][1], options.get("name"), options.get("arguments", {}))


def serve():
    initialized = False
    for line in sys.stdin.buffer:
        reply = {"jsonrpc": "2.0", "id": None}
        try:
            request = json.loads(line)
            if not isinstance(request, dict) or request.get("jsonrpc") != "2.0":
                raise ValueError("Expected JSON-RPC 2.0.")
            if "id" not in request:
                continue
            reply["id"] = request["id"]
            method = request.get("method")
            parameters = request.get("params", {})
            if not isinstance(parameters, dict):
                raise ValueError("Expected object params.")
            if method == "initialize":
                initialized = True
                reply["result"] = {"protocolVersion": "2025-11-25", "capabilities": {"tools": {}},
                                   "serverInfo": {"name": "derivean", "version": "1.0"}}
            elif method == "ping":
                reply["result"] = {}
            elif not initialized:
                reply["error"] = {"code": -32000, "message": "Initialize first."}
            elif method == "tools/list":
                reply["result"] = {"tools": TOOLS}
            elif method == "tools/call":
                try:
                    reply["result"] = invoke(parameters)
                except (OSError, ValueError) as error:
                    reply["result"] = {"isError": True, "content": [{"type": "text", "text": str(error)}]}
            else:
                reply["error"] = {"code": -32601, "message": "Method not found."}
        except ValueError as error:
            reply["error"] = {"code": -32600, "message": str(error)}
        print(json.dumps(reply, allow_nan=False), flush=True)


if __name__ == "__main__":
    serve()
