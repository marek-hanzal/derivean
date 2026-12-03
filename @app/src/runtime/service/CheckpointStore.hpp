#pragma once

#include "core/service/Workers.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <cstdint>
#include <filesystem>
#include <memory>
#include <mutex>

namespace derivean::app {

// Versioned, CRC32-verified, LZ-compressed on-disk cache of committed `SpherePlanet` geological checkpoints.
// Files live under `SDL_GetPrefPath("DeRivean", "DeRivean")/checkpoints/v<schema>/` (or an explicit root in tests).
class CheckpointStore {
public:
    explicit CheckpointStore(std::filesystem::path directory = {}, size_t maxFiles = 32);

    [[nodiscard]] const std::filesystem::path& directory() const noexcept { return dir_; }

    // Atomically serializes and persists `planet`, then prunes oldest entries above `maxFiles_`.
    bool save(const sim::SpherePlanet& planet);

    // Returns the newest valid checkpoint for `(seed, icoLevel)` with `minAgeYears < committedAgeYears <= maxAgeYears`,
    // automatically skipping corrupted or incompatible files and avoiding disk decompression when no file beats `minAgeYears`.
    [[nodiscard]] std::shared_ptr<const sim::SpherePlanet> loadNearest(
        uint64_t seed, int icoLevel, double maxAgeYears, core::Workers* workers = nullptr,
        double minAgeYears = -1.0);

private:
    void pruneLocked();

    std::filesystem::path dir_;
    size_t maxFiles_{32};
    std::mutex mutex_;
    uint64_t tempSeq_{0};
};

} // namespace derivean::app
