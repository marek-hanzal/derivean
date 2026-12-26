#pragma once

#include <cstdint>
#include <unordered_map>

namespace derivean::render::world {

struct ScreenedRockFormationTile {
    double centerElevationMeters = 0.0;
    bool activates = false;
};

// Per-frame-identity cache of (tileIndexX, tileIndexZ) elevation and activation screening results so unbuilt
// rock-formation tiles within 320 m are evaluated once per chart frame rather than re-sampled on every rotation frame.
class RockFormationTileScreenCache final {
  public:
    static constexpr std::size_t maximumEntries = 4'096U;

    void clear() noexcept {
        entries_.clear();
    }

    [[nodiscard]] const ScreenedRockFormationTile* find(int tileIndexX, int tileIndexZ) const noexcept {
        const auto iterator = entries_.find(packTileKey(tileIndexX, tileIndexZ));
        return iterator != entries_.end() ? &iterator->second : nullptr;
    }

    void insert(int tileIndexX, int tileIndexZ, ScreenedRockFormationTile entry) {
        if (entries_.size() >= maximumEntries) {
            entries_.clear();
        }
        entries_.insert_or_assign(packTileKey(tileIndexX, tileIndexZ), entry);
    }

  private:
    [[nodiscard]] static std::uint64_t packTileKey(int tileIndexX, int tileIndexZ) noexcept {
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(tileIndexX)) << 32U) |
               static_cast<std::uint64_t>(static_cast<std::uint32_t>(tileIndexZ));
    }

    std::unordered_map<std::uint64_t, ScreenedRockFormationTile> entries_;
};

} // namespace derivean::render::world
