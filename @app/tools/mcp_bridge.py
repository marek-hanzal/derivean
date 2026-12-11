"""Connect a stdio MCP host to an already-running local DeRivean instance."""

import argparse
import ctypes
import os
from pathlib import Path
import socket
import stat
import struct
import sys
import threading


def running(identifier):
    if os.name == "nt":
        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.OpenProcess.restype = ctypes.c_void_p
        handle = kernel.OpenProcess(0x00100000, False, identifier)  # SYNCHRONIZE
        if not handle:
            return False
        try:
            return kernel.WaitForSingleObject(ctypes.c_void_p(handle), 0) == 258  # WAIT_TIMEOUT
        finally:
            kernel.CloseHandle(ctypes.c_void_p(handle))
    try:
        os.kill(identifier, 0)
        return True
    except (OSError, OverflowError):
        return False


def instances():
    windows = os.name == "nt"
    root = Path(os.environ["LOCALAPPDATA"]) if windows else Path("/tmp")
    prefix = "derivean-" if windows else f"derivean-{os.geteuid()}-"
    for directory in sorted(root.glob(prefix + "*-*")):
        process, _, suffix = directory.name[len(prefix):].partition("-")
        if not process.isdecimal() or not suffix or len(process) > 10:
            continue
        endpoint = directory / "mcp.sock"
        try:
            info = directory.lstat()
            if not stat.S_ISDIR(info.st_mode):
                continue
            if windows:
                if info.st_file_attributes & stat.FILE_ATTRIBUTE_REPARSE_POINT:
                    continue
                endpoint.lstat()
            elif info.st_uid != os.geteuid() or info.st_mode & 0o077 or not stat.S_ISSOCK(endpoint.lstat().st_mode):
                continue
        except OSError:
            continue
        if running(int(process)):
            yield int(process), endpoint


def select_instance(identifier=None):
    matches = [path for process, path in instances() if identifier is None or identifier == process]
    if not matches:
        raise OSError("No matching DeRivean --mcp socket. Check --list.")
    if len(matches) != 1:
        raise OSError("Multiple DeRivean sockets. Use --list and select one with --pid.")
    return matches[0]


def connect(endpoint):
    # CPython on Windows can create an AF_UNIX socket but cannot pack its pathname.
    connection = socket.socket(getattr(socket, "AF_UNIX", 1), socket.SOCK_STREAM)
    try:
        if os.name == "nt":
            path = str(endpoint).encode("utf-8")
            if len(path) >= 108:
                raise OSError("Windows AF_UNIX path is too long")
            address = struct.pack("=H108s", 1, path)
            winsock = ctypes.WinDLL("Ws2_32")
            if winsock.connect(ctypes.c_size_t(connection.fileno()), address, len(address)):
                raise ctypes.WinError(winsock.WSAGetLastError())
        else:
            connection.connect(str(endpoint))
        return connection
    except BaseException:
        connection.close()
        raise


def forward_input(connection):
    try:
        while chunk := os.read(sys.stdin.fileno(), 65536):
            connection.sendall(chunk)
        connection.shutdown(socket.SHUT_WR)
    except OSError:
        connection.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--pid", type=int, help="process ID from --list")
    mode.add_argument("--list", action="store_true", help="list live endpoints and exit")
    arguments = parser.parse_args()
    if arguments.list:
        for identifier, path in instances():
            print(identifier, path)
        return
    with connect(select_instance(arguments.pid)) as connection:
        threading.Thread(target=forward_input, args=(connection,), daemon=True).start()
        while chunk := connection.recv(65536):
            sys.stdout.buffer.write(chunk)
            sys.stdout.buffer.flush()


if __name__ == "__main__":
    try:
        main()
    except OSError as error:
        sys.exit(f"[derivean-mcp] {error}")
