#pragma once
#include "matter/fn/MaterialFields.hpp"
#include "spatial-index/schema/MatterSnapshot.hpp"

namespace derivean::world {

using MatterView = std::shared_ptr<const MatterSnapshot>;
[[nodiscard]] std::expected<MatterView, std::string> makeMatterView(std::span<const MaterialPointInput> points,
                                                                    std::uint64_t revision, SpatialLayout layout);
[[nodiscard]] std::expected<MatterView, std::string> rebuildIndex(const MatterView& current, SpatialLayout layout);
[[nodiscard]] std::vector<std::uint32_t> candidates(const MatterSnapshot& snapshot, SpaceBox bounds);
// All owners whose index bounds may touch a closed box, including face, edge and vertex contacts.
[[nodiscard]] std::vector<std::uint32_t> closedCandidates(const MatterSnapshot& snapshot, SpaceBox bounds);
[[nodiscard]] std::size_t indexStorageBytes(const MatterSnapshot& snapshot);
} // namespace derivean::world
