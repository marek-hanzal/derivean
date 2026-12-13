#pragma once

#include "fault-history/schema/FaultMarker.hpp"
#include "world-fracture/fn/FaultSection.hpp"
#include "world-terrain/fn/RiftSection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numbers>
#include <optional>

namespace derivean::simulation::planet {

// Resolve one representative block from the accepted material contact.
// All offsets are equivalent metres. Only the combined terrain becomes radial.
[[nodiscard]] inline std::optional<world::TerrainRift> resolveRift(const FaultMarker& marker, std::uint32_t markerIndex,
                                                                   double radiusMeters,
                                                                   double thicknessMeters) noexcept {
    const auto& response = marker.response;
    const auto strike = world::computeCrossProduct(marker.direction, marker.normal);
    const world::MaterialFrame frame{world::scaleVector(marker.direction, radiusMeters),
                                     {marker.normal, strike, marker.direction}};
    if (!response.fractured || !(thicknessMeters > 0. && std::isfinite(thicknessMeters)) ||
        !(marker.depthMeters <= marker.lengthMeters && marker.lengthMeters <= 2. * radiusMeters) ||
        !world::validFaultSection({frame, marker.lengthMeters, marker.depthMeters, response.openingMeters,
                                   response.strikeSlipMeters, response.verticalSlipMeters})) {
        return std::nullopt;
    }

    const double depthMeters = std::min(marker.depthMeters, thicknessMeters);
    const double verticalTravelMeters = std::abs(response.verticalSlipMeters);
    const double strikeTravelMeters = std::abs(response.strikeSlipMeters);
    const double overlapMeters = std::max(0., depthMeters - verticalTravelMeters);

    // Assume one joint per overlapping wall height across the gauge. Bai & Pollard
    // (2000), Fig. 2 and §5.3 motivate the order of the spacing in an internal layer.
    // The free surface and the use of overlap as thickness are extrapolations.
    const double meanOpeningMeters = response.openingMeters * (overlapMeters / marker.lengthMeters);
    // Interpolate from parallel walls to a narrowing roof (Lenart & Pánek 2013,
    // Figs. 4–5). Use the surviving fraction directly at vanishing overlap.
    const double mouthShare = 0.5 * (overlapMeters / depthMeters);
    world::TerrainRift rift{
        .markerIndex = markerIndex,
        .frame = frame,
        .halfMouthMeters = meanOpeningMeters * mouthShare,
        .halfBaseMeters = meanOpeningMeters * (1. - mouthShare),
        .overlapMeters = overlapMeters,
        .halfStepMeters = 0.5 * response.verticalSlipMeters,
        .flankWidthMeters = depthMeters + verticalTravelMeters,
    };

    // Use the surface span of one semicircular crack (He & Hutchinson 2000, Fig. 1a).
    // Regional slip can remove common wall length, but does not extend one crack.
    if (strikeTravelMeters >= marker.lengthMeters || (response.openingMeters == 0. && verticalTravelMeters == 0.)) {
        return rift;
    }
    rift.halfLengthMeters = std::min(0.5 * (marker.lengthMeters - strikeTravelMeters), depthMeters);
    // Keep the axial area of a semi-ellipse. At unit central depth
    // the two linear tips together remove exactly one tip length.
    rift.tipLengthMeters = (2. - std::numbers::pi / 2.) * rift.halfLengthMeters;

    // Clipping the void at a flank or the flanks at a projection pole
    // would break the equal-area balance of the transverse section.
    const double halfWidthMeters = world::riftHalfWidthMeters(rift);
    if (rift.halfBaseMeters > halfWidthMeters || halfWidthMeters > radiusMeters) {
        return std::nullopt;
    }
    return rift;
}

} // namespace derivean::simulation::planet
