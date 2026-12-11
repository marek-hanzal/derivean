"""Pack the original IMCCE La2004 tables into the binary used by the game."""

import hashlib
from pathlib import Path
import struct
import sys

# Preserve the original precision and units. Include four guard rows at each end
# for a centered eight-point interpolation at the supported time limits.
def read_table(directory, name, checksum, direction):
    data = (directory / name).read_bytes()
    if hashlib.sha256(data).hexdigest() != checksum:
        raise ValueError(f"Unexpected La2004 source file: {name}")
    samples = []
    for index, line in enumerate(data.splitlines()):
        epoch, eccentricity, obliquity, perihelion = map(float, line.replace(b"D", b"E").split())
        if epoch != index * direction:
            raise ValueError(f"Missing epoch in {name} at row {index + 1}")
        samples.append(struct.pack("<ddd", eccentricity, obliquity, perihelion))
    return samples


def import_earth_orbit(directory):
    past = read_table(directory, "INSOLN.LA2004.BTL.ASC",
                      "3f13b9f8e69085baf40bc67a2669e6f6af4148fef9218ed2158772aa91e35f8c", -1)
    future = read_table(directory, "INSOLP.LA2004.BTL.ASC",
                        "8e5ac423374802a4ce2a0958672271ed408054cc70214056c0c221c3d5b14750", 1)
    if past[0] != future[0]:
        raise ValueError("Inconsistent J2000 elements")
    samples = past[40004:0:-1] + future[:20005]
    target = Path(__file__).resolve().parents[1] / "assets" / "EarthOrbitLa2004.bin"
    target.write_bytes(b"".join(samples))


if __name__ == "__main__":
    import_earth_orbit(Path(sys.argv[1]))
