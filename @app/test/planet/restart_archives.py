"""Keep every restart fixture in a private macOS application support directory."""

import os
import secrets
import struct
import subprocess

from voxel_archives import FORMAT_VERSION_OFFSET, GRAPH_VERSION_OFFSET, MAX_ARCHIVE_BYTES, material_tables, with_replacement

REJECTIONS = {
    "missing": None,
    "truncated": "length",
    "oversized": "byte limit",
    "damaged": "checksum",
    "legacy": "unsupported planet archive version",
    "oldPhysics": "physics graph",
    "staticPhysics": "physics graph",
    "reference": "component",
    "geometry": "material volume",
    "balance": "positive finite mass",
}


class Archives:
    def __init__(self, home):
        home.mkdir(mode=0o700)
        self.home = home.resolve()
        self.environment = dict(os.environ, CFFIXED_USER_HOME=str(self.home))
        support = subprocess.run(
            [
                "/usr/bin/osascript",
                "-l",
                "JavaScript",
                "-e",
                'ObjC.import("Foundation"); ObjC.deepUnwrap($.NSSearchPathForDirectoriesInDomains('
                "$.NSApplicationSupportDirectory, $.NSUserDomainMask, true))[0]",
            ],
            env=self.environment,
            capture_output=True,
            text=True,
            check=True,
            timeout=15,
        ).stdout.strip()
        assert self.home / "Library" / "Application Support" == self.home.joinpath(support).resolve(strict=False), support
        self.directory = self.home / "Library" / "Application Support" / "Marek Hanzal" / "DeRivean" / "mcp-planets"
        self.slots = {
            name: "s09a-" + secrets.token_hex(8)
            for name in ("zero", "five", "final", "day", *REJECTIONS)
        }
        assert len(set(self.slots.values())) == len(self.slots), self.slots
        assert all(not self.path(name).exists() for name in self.slots), self.directory

    def path(self, name):
        path = self.directory / f"slot-{self.slots[name]}.drvplanet"
        assert path.resolve().is_relative_to(self.home) and not path.is_symlink(), path
        return path

    def damage(self):
        original = self.path("five").read_bytes()
        tables = material_tables(original)
        points = tables["pointOffset"]
        components = tables["componentOffset"]
        # Keep the checksum valid to reach table validation. Collapse two vertices and zero a point inventory.
        corner_pair = struct.calcsize("<III3d")
        first_key, _, second_key, _ = struct.unpack_from("<IdId", original, components)
        for name, contents in (
            ("truncated", original[: len(original) // 2]),
            ("damaged", original[:-1] + bytes((original[-1] ^ 1,))),
            ("legacy", with_replacement(original, FORMAT_VERSION_OFFSET, struct.pack("<I", 1))),
            ("oldPhysics", with_replacement(original, GRAPH_VERSION_OFFSET, struct.pack("<I", 1))),
            ("staticPhysics", with_replacement(original, GRAPH_VERSION_OFFSET, struct.pack("<I", 2))),
            ("reference", with_replacement(original, points + 4, struct.pack("<I", 0))),
            ("geometry", with_replacement(original, points + corner_pair, bytes(struct.calcsize("<6d")))),
            ("balance", with_replacement(original, components, struct.pack("<IdId", first_key, 0, second_key, 0))),
        ):
            with self.path(name).open("xb") as stream:
                stream.write(contents)
        with self.path("oversized").open("xb") as stream:
            stream.truncate(MAX_ARCHIVE_BYTES + 1)

    def sizes(self, names):
        return {name: self.path(name).stat().st_size for name in names}
