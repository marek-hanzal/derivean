#include "refinement-request/fn/RefinementRegion.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "refinement-numerics/fn/OutwardRounding.hpp"
#include "refinement-request/schema/RefinementRegion.hpp"
#include "spatial-dependency/fn/ClosedSpatialRegion.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <cmath>
#include <expected>
#include <optional>
#include <string>

namespace derivean::simulation::refinement {
namespace {
std::optional<world::SpaceBox> boxAround(world::Vector3Double centerMeters, double reachMeters) {
    const auto reach = world::rationalCoordinate(reachMeters);
    world::SpaceBox box{};
    for (const auto coordinate : world::coordinateAxes) {
        const auto center = world::rationalCoordinate(centerMeters.*coordinate);
        const auto lower = finiteOutwardBound(center - reach, false);
        const auto upper = finiteOutwardBound(center + reach, true);
        if (!lower || !upper) {
            return std::nullopt;
        }
        box.lowerMeters.*coordinate = *lower;
        box.upperMeters.*coordinate = *upper;
    }
    return box;
}
} // namespace

bool validRefinementRegion(const RefinementRegion& region) {
    return validClosedSpatialRegion(region.accuracy) && validClosedSpatialRegion(region.reads) &&
           world::containsBox(region.reads, region.accuracy);
}

std::expected<RefinementRegion, std::string> makeRefinementRegion(world::Vector3Double centerMeters,
                                                                  double accuracyReachMeters, double readReachMeters) {
    if (!world::finitePosition(centerMeters) || !std::isfinite(accuracyReachMeters) ||
        !std::isfinite(readReachMeters) || accuracyReachMeters < 0 || readReachMeters < accuracyReachMeters) {
        return std::unexpected("refinement requires a finite center and ordered nonnegative reaches");
    }
    const auto accuracy = boxAround(centerMeters, accuracyReachMeters);
    const auto reads = boxAround(centerMeters, readReachMeters);
    if (!accuracy || !reads) {
        return std::unexpected("refinement region exceeds finite planetary coordinates");
    }
    return RefinementRegion{*accuracy, *reads};
}
} // namespace derivean::simulation::refinement
