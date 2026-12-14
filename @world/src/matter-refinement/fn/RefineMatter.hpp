#pragma once
#include "matter-refinement/schema/MatterRefinement.hpp"
#include "matter-refinement/schema/MatterRefinementLimits.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace derivean::world {
// Select source owner numbers, for example refineMatter(view, std::array{std::uint32_t{4}}).
// The immutable result is private. Both views keep the source material revision. Match the
// source view identity for an in-flight trial. S03 assigns the public revision at publication.
[[nodiscard]] std::expected<MatterRefinement, std::string> refineMatter(const MatterView& source,
                                                                        std::span<const std::uint32_t> owners,
                                                                        MatterRefinementLimits limits = {});
} // namespace derivean::world
