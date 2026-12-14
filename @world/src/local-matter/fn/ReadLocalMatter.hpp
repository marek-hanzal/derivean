#pragma once
#include "local-matter/schema/ExposedMatterContribution.hpp"
#include "matter-query/schema/VolumeContribution.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"

namespace derivean::world {
struct LocalMatterRegion;
using LocalMatter = std::shared_ptr<const LocalMatterRegion>;

// Retain the committed fields and amortize candidate lookup over sub-box reads.
// All bounds use planet coordinates. A valid region outside all matter is empty.
[[nodiscard]] std::expected<LocalMatter, std::string> prepareLocalMatter(const MatterView& view, SpaceBox region);

// One positive intersection per point, in point-index order. Values use the same
// units and point-index space as readVolume.
[[nodiscard]] std::expected<std::vector<VolumeContribution>, std::string> readLocalVolume(const LocalMatter& matter,
                                                                                          SpaceBox box);

// True exterior boundary within the box, grouped by source point. Faces on a
// box boundary belong to the box on their material side. The cut makes no faces.
[[nodiscard]] std::expected<std::vector<ExposedMatterContribution>, std::string> readLocalExposure(
    const LocalMatter& matter, SpaceBox box);
// Keep only adjacent exterior reachable from matter in the source through
// positive-area material contacts inside the two face-adjacent boxes.
[[nodiscard]] std::expected<std::vector<ExposedMatterContribution>, std::string> readConnectedLocalExposure(
    const LocalMatter& matter, SpaceBox sourceBox, SpaceBox adjacentBox);
} // namespace derivean::world
