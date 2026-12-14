# Planet file storage

[`PlanetFile.hpp`](../@engine/src/planet-file/fn/PlanetFile.hpp) provides synchronous byte storage to engine workers and the restart checks. The caller selects the slot path and passes the archive's inclusive read limit. Reading opens an existing regular file, measures that same open file and checks the limit before allocating. Unexpected end of file or growth fails the read. The archive owns validation of the returned bytes.

The engine reserves an already resolved slot as it accepts a save, before snapshot capture or archive encoding. The parent directory exists before reservation. The native writer lock remains held through publication, so a separate game targeting the same slot receives an immediate error even while the accepted save is still encoding. An abandoned or completed request releases its reservation. An explicit later request can save any valid world or revision. The direct path-based writer used by file checks creates the parent when needed and takes the same lock.

The empty `<slot>.write-lock` file stays in place so every process locks the same file. The operating system releases the lock on close or process exit. Remove the sidecar only when all writers to that slot have stopped.

Each writer exclusively creates its own temporary file in the destination directory. It writes and flushes every byte before publishing with one native same-volume rename that can replace the prior slot. The save completes at that rename. Up to that point a reader can still open the previous complete file, and a failed write or replacement preserves it. On Windows, a concurrent open can produce a sharing error. A successful read sees a complete file. [Platform file API credits](credits.md#planet-restart)

The writer removes its temporary file on a returned failure. An abrupt exit can leave a hidden `.derivean-planet-write.*` sibling. The game opens slot paths directly, so this sibling never becomes loadable as a slot and cannot block a later save. The guarantee covers process interruption and applies to the local game preference filesystem. Power-loss persistence depends on the filesystem and storage device.
