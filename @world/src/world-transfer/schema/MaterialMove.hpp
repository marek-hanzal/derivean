#pragma once
#include "world-balance/schema/PartIdentity.hpp"
#include "world-voxel/schema/MetricCube.hpp"
#include <optional>

namespace derivean::world {

// A missing part selects the stationary inventory at the metric site.
// A holder occupies its actual pose. The spatial index is never an owner.
struct MaterialMove {
    MetricCube source;
    MetricCube recipient;
    std::optional<PartIdentity> sourcePart{};
    std::optional<PartIdentity> recipientPart{};
    bool arrestOnAttachment{};
};
} // namespace derivean::world
