#pragma once

#include "world-body/schema/PartPatchAddress.hpp"
#include "world-contact/schema/CutPlane.hpp"
#include "world-cut/schema/CarriedCut.hpp"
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
    const MaterialFill* replacement{};
    std::optional<CarriedCut> cut{};
    const CarriedCut* interface{};
    std::optional<std::size_t> stratumOrdinal{};
    std::array<double, 2> radialLimitsMeters{}; // Zero means no internal cut at this end.
};

} // namespace derivean::world
