"""Keep every restart fixture in a private macOS application support directory."""

import os
import secrets
import subprocess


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
            for name in ("zero", "five", "final", "day", "missing", "truncated", "damaged")
        }
        assert len(set(self.slots.values())) == len(self.slots), self.slots
        assert all(not self.path(name).exists() for name in self.slots), self.directory

    def path(self, name):
        path = self.directory / f"slot-{self.slots[name]}.drvplanet"
        assert path.resolve().is_relative_to(self.home) and not path.is_symlink(), path
        return path

    def damage(self):
        original = self.path("five").read_bytes()
        assert len(original) > 1, len(original)
        # Preserve envelope length in one copy and change only the CRC trailer (docs/planet-archive.md).
        for name, contents in (
            ("truncated", original[: len(original) // 2]),
            ("damaged", original[:-1] + bytes((original[-1] ^ 1,))),
        ):
            with self.path(name).open("xb") as stream:
                stream.write(contents)

    def sizes(self, names):
        return {name: self.path(name).stat().st_size for name in names}
