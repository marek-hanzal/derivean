#pragma once

#include "world-body/schema/PartPatchAddress.hpp"
#include "world-contact/schema/CutPlane.hpp"
#include "world-layout/schema/MaterialFill.hpp"
#include "world-volume/schema/VolumeAddress.hpp"
#include "world-volume/schema/VolumeBounds.hpp"

namespace derivean::world {

// Temporary disjoint box in the material frame, intersected with its root and probe.
struct SpatialPiece {
    VolumeAddress root;
    VolumeBounds bounds;
    const MaterialFill* fill{};
    std::size_t share{};
    double completeCubicMeters{};
    std::vector<CutPlane> separators{};
    std::vector<CutPlane> boundaries{};
    std::optional<PartPatchAddress> moving{};
};

} // namespace derivean::world
