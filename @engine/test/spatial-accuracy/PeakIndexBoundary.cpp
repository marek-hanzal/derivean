#include "PeakReadingCase.hpp"

#include "SpatialReadingFixtures.hpp"
#include "matter-field/schema/ComponentDensity.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-query/schema/PointReading.hpp"
#include "matter-query/schema/QueryNumericalQuality.hpp"
#include "matter-query/schema/VolumeContribution.hpp"
#include "matter-range/fn/ReadRange.hpp"
#include "matter-range/schema/RangeQuantity.hpp"
#include "matter-range/schema/RangeRequest.hpp"
#include "matter/schema/ComponentMass.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <cstdint>
#include <cstdio>

namespace derivean::engine::test::spatialAccuracy::fixtures {
namespace {
constexpr double boundaryMeters = 0.5;
constexpr double cellWidthMeters = 0.25;
constexpr double cropWidthMeters = 0.0625;
constexpr world::Vector3Double positionMeters{boundaryMeters, 0.25, 0.5};

std::uint32_t traceOwner(const world::MatterView& view, double towardX, double expectedDensity) {
    const world::Vector3Double toward{towardX, 0, 0};
    const auto point = checked(world::readPosition(view, positionMeters, toward), "index wall oriented point");
    require(point.fields == view->fields && point.material && point.sample && point.towardDirection == toward,
            "index wall lost the explicitly selected incident trace");
    const auto component =
        std::ranges::find(point.sample->components, backgroundComponent, &world::ComponentDensity::component);
    require(component != point.sample->components.end(), "index wall trace omitted the background constituent");
    compare(component->kilogramsPerCubicMeter, expectedDensity, peakDensityToleranceKilogramsPerCubicMeter,
            "index wall trace (kg/m^3)");
    return point.material->point;
}

void checkWallRange(const world::MatterView& view, world::SpaceBox box, bool hasVolume) {
    const world::RangeRequest request{world::RangeQuantity::componentDensity, backgroundComponent,
                                      peakDensityToleranceKilogramsPerCubicMeter, 2.0};
    const auto range = checked(world::readRange(view, box, request), "index wall closed range");
    require(range.fields == view->fields && range.quality == world::QueryNumericalQuality::certifiedEnclosure &&
                range.touchesMatter && range.hasPositiveVolume == hasVolume && range.minimum && range.maximum &&
                range.strictExceedance == world::StrictExceedance::yes,
            "range at the exact index wall must bound both traces and report the correct volume status");
    compare(range.minimum->lower, 1, peakDensityToleranceKilogramsPerCubicMeter, "wall minimum lower bound (kg/m^3)");
    compare(range.minimum->upper, 1, peakDensityToleranceKilogramsPerCubicMeter, "wall minimum upper bound (kg/m^3)");
    compare(range.maximum->lower, 3, peakDensityToleranceKilogramsPerCubicMeter, "wall maximum lower bound (kg/m^3)");
    compare(range.maximum->upper, 3, peakDensityToleranceKilogramsPerCubicMeter, "wall maximum upper bound (kg/m^3)");
}

void checkWallCrop(const world::MatterView& view, world::SpaceBox box, std::uint32_t interiorOwner,
                   std::uint32_t touchingOwner, double expectedDensity) {
    const auto interior = world::candidates(*view, box);
    const auto closed = world::closedCandidates(*view, box);
    require(std::ranges::contains(interior, interiorOwner) && !std::ranges::contains(interior, touchingOwner),
            "interior candidate lookup crossed the exact index wall or dropped the occupied side");
    require(std::ranges::contains(closed, interiorOwner) && std::ranges::contains(closed, touchingOwner),
            "closed candidate lookup omitted an incident owner across the exact index wall");

    checkWallRange(view, box, true);

    const auto volume = checked(world::readVolume(view, box), "index wall volume");
    require(volume.fields == view->fields &&
                !std::ranges::contains(volume.contributions, touchingOwner, &world::VolumeContribution::point),
            "the touching owner contributed positive volume across the index wall");
    const auto component = std::ranges::find(volume.components, backgroundComponent, &world::ComponentMass::component);
    require(component != volume.components.end(), "index wall crop lost the background mass");
    compare(volume.occupiedCubicMeters, cropWidthMeters, 1e-10, "index wall crop occupied volume (m^3)");
    compare(component->kilograms, cropWidthMeters * expectedDensity, peakMassToleranceKilograms,
            "index wall crop mass from only the interior side (kg)");
    std::printf("peak index wall x=[%.4f, %.4f] m | %zu interior/%zu closed candidates\n", box.lowerMeters.coordinateX,
                box.upperMeters.coordinateX, interior.size(), closed.size());
}
} // namespace

void checkPeakIndexBoundary() {
    const auto view =
        checked(world::makeMatterView(peakInputs(boundaryMeters, {}), peakRevision, peakLayout(cellWidthMeters)),
                "commit separate index wall peak");
    const auto leftOwner = traceOwner(view, -1, 1);
    const auto rightOwner = traceOwner(view, 1, 3);
    require(leftOwner != rightOwner, "index wall point selected the same inventory owner for opposite directions");
    const auto plane = peakBox(boundaryMeters, boundaryMeters);
    const auto planeCandidates = world::closedCandidates(*view, plane);
    require(std::ranges::contains(planeCandidates, leftOwner) && std::ranges::contains(planeCandidates, rightOwner),
            "closed lookup on the grid plane omitted an incident owner");
    checkWallRange(view, plane, false);
    std::printf("peak index wall plane x=%.4f m | %zu closed candidates and zero volume\n", boundaryMeters,
                planeCandidates.size());
    checkWallCrop(view, peakBox(boundaryMeters - cropWidthMeters, boundaryMeters), leftOwner, rightOwner, 1);
    checkWallCrop(view, peakBox(boundaryMeters, boundaryMeters + cropWidthMeters), rightOwner, leftOwner, 3);
}
} // namespace derivean::engine::test::spatialAccuracy::fixtures
