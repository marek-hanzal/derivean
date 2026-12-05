#pragma once

#include "core/service/Workers.hpp"
#include "grid/type/PlanetaryGrids.hpp"
#include "planet/fn/WorldSnapshot.hpp"

#include <cstdint>
#include <filesystem>
#include <memory>
#include <mutex>
#include <vector>

namespace derivean::app {

struct SavedWorldInfo {
    uint64_t seed{};
    double latestAgeYears{};
    double earliestAgeYears{};
    std::vector<double> checkpointAges;
    uint64_t totalBytes{};
    std::filesystem::file_time_type lastUpdated{};
};

// Versioned, CRC32-verified, LZ-compressed on-disk cache of committed planetary geological checkpoints.
// Files live under `SDL_GetPrefPath("DeRivean", "DeRivean")/checkpoints/v<schema>_p<physics>/` (or an explicit root in tests).
class CheckpointStore {
public:
    static constexpr size_t kDefaultMaxFiles = 128;
    static constexpr uint64_t kDefaultMaxTotalBytes = 2ULL * 1024ULL * 1024ULL * 1024ULL; // 2 GiB LRU cap

    explicit CheckpointStore(std::filesystem::path directory = {},
                             size_t maxFiles = kDefaultMaxFiles,
                             uint64_t maxTotalBytes = kDefaultMaxTotalBytes);

    [[nodiscard]] const std::filesystem::path& directory() const noexcept { return dir_; }

    // Atomically serializes and persists `planet`, then enforces LRU file-count & byte caps.
    bool save(const planet::Planet& planet);

    // Returns the newest valid checkpoint for `(seed, gridSpec)` with `minAgeYears < committedAgeYears <= maxAgeYears`,
    // automatically skipping corrupted or incompatible files and avoiding disk decompression when no file beats `minAgeYears`.
    [[nodiscard]] std::shared_ptr<const planet::Planet> loadNearest(
        uint64_t seed, double maxAgeYears, core::Workers* workers = nullptr,
        double minAgeYears = -1.0,
        grid::PlanetaryGridSpec gridSpec = planet::productionGridSpec());

    // Enumerates all valid saved worlds matching the current schema/physics version and `gridSpec`,
    // sorted most-recently-updated first. Corrupt, truncated, or mismatched files are skipped safely.
    [[nodiscard]] std::vector<SavedWorldInfo> listSavedWorlds(
        grid::PlanetaryGridSpec gridSpec = planet::productionGridSpec()) const;

    // Returns the path to the newest compatible on-disk `.drvc` checkpoint for `(seed, gridSpec)` at or before `maxAgeYears`.
    [[nodiscard]] std::filesystem::path findNearestPath(
        uint64_t seed, double maxAgeYears,
        grid::PlanetaryGridSpec gridSpec = planet::productionGridSpec()) const;

private:
    void pruneLocked();

    std::filesystem::path dir_;
    size_t maxFiles_{kDefaultMaxFiles};
    uint64_t maxTotalBytes_{kDefaultMaxTotalBytes};
    mutable std::mutex mutex_;
    uint64_t tempSeq_{0};
};

} // namespace derivean::app
