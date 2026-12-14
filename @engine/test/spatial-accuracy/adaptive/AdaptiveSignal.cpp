#include "AdaptiveSignal.hpp"

#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-range/schema/RangeQuantity.hpp"
#include "refinement-evidence/fn/AssessActivity.hpp"
#include "refinement-evidence/schema/ActivityEvidence.hpp"
#include "spatial-accuracy/SpatialReadingFixtures.hpp"
#include <algorithm>
#include <array>
#include <span>

namespace derivean::engine::test::spatialAccuracy::adaptive {
namespace {
namespace refinement = simulation::refinement;
using fixtures::checked;
} // namespace

refinement::ActivityAssessment laneActivity(const world::MatterView& matter, world::SpaceBox region,
                                            std::optional<refinement::ActivitySource> imposedSignal, bool known) {
    constexpr double quietThresholdJoulesPerCubicMeter = 650;
    const auto material =
        checked(refinement::readMaterialActivity(
                    matter, region,
                    {world::RangeQuantity::internalEnergyDensity, 0, 1e-8, quietThresholdJoulesPerCubicMeter}, 0),
                "bound represented lane energy");
    if (!imposedSignal) {
        return checked(refinement::assessActivity(std::span(&material, 1)), "assess the resting lane");
    }

    // Prescribed upper and lower bounds on the maximum of a test signal in watts over the sample.
    // The energy field can still certify a zero-to-threshold result while this signal requires work.
    constexpr double thresholdWatts = 0.0625;
    constexpr double boundWatts = 0.125;
    const auto bound = known ? std::optional{boundWatts} : std::nullopt;
    const std::array evidence{material, refinement::ActivityEvidence{*imposedSignal, thresholdWatts, bound, bound}};
    return checked(refinement::assessActivity(evidence), "assess lane with a prescribed signal");
}

std::size_t countLaneOwners(const world::MatterView& matter, world::SpaceBox region) {
    return checked(world::readAnalyticVolume(matter, region), "count lane owners").contributions.size();
}

double largestLaneOwnerCubicMeters(const world::MatterView& matter, world::SpaceBox region) {
    const auto occupied = checked(world::readAnalyticVolume(matter, region), "check lane owner sizes");
    double largest = 0;
    for (const auto& contribution : occupied.contributions) {
        const auto& extent = matter->fields->extents.at(contribution.point);
        largest = std::max(largest, world::materialVolumeCubicMeters(extent));
    }
    return largest;
}
} // namespace derivean::engine::test::spatialAccuracy::adaptive
