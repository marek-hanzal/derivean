#include "RefinementDensity.hpp"

#include "../PeakReadingCase.hpp"
#include "../SpatialReadingFixtures.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/ComponentDensity.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "matter-range/schema/RangeQuantity.hpp"
#include "matter/schema/MaterialPointInput.hpp"
#include "refinement-evidence/fn/AssessActivity.hpp"
#include "refinement-evidence/schema/ActivitySource.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cstddef>
#include <optional>
#include <vector>

namespace derivean::engine::test::spatialAccuracy::refinementView {
namespace {
constexpr double coordinateY = 0.375;
constexpr double coordinateZ = 0.625;
} // namespace

world::MatterView densityFixture(std::optional<double> peakMeters) {
    auto inputs = peakMeters ? fixtures::peakInputs(*peakMeters, world::Vector3Double{})
                             : std::vector<world::MaterialPointInput>{};
    if (!peakMeters) {
        for (std::size_t index = 1; index < coarseCoordinatesMeters.size(); ++index) {
            const double lowerMeters = coarseCoordinatesMeters[index - 1];
            const double upperMeters = coarseCoordinatesMeters[index];
            fixtures::appendBox(inputs, fixtures::peakBox(lowerMeters, upperMeters),
                                [mass = (upperMeters - lowerMeters) / 6](const world::MaterialVolume& extent) {
                                    return world::MaterialPointInput{
                                        extent, {{fixtures::backgroundComponent, mass}}, 0, {}};
                                });
        }
    }
    return fixtures::checked(world::makeMatterView(inputs, fixtures::peakRevision, fixtures::peakLayout(0.25)),
                             "commit S09e display control");
}

double densityReading(const world::MatterView& source, double coordinateMeters) {
    const world::Vector3Double position{coordinateMeters, coordinateY, coordinateZ};
    const world::Vector3Double inward{coordinateMeters == coarseCoordinatesMeters.back() ? -1.0 : 1.0, 0, 0};
    const auto point = fixtures::checked(world::readPosition(source, position, inward), "S09e display point");
    fixtures::require(point.fields == source->fields && point.sample.has_value(),
                      "S09e display point lost its source or material sample");
    const auto component =
        std::ranges::find(point.sample->components, fixtures::peakComponent, &world::ComponentDensity::component);
    return component == point.sample->components.end() ? 0 : component->kilogramsPerCubicMeter;
}

world::SpaceBox densityTrace(double lowerMeters, double upperMeters) {
    return {{lowerMeters, coordinateY, coordinateZ}, {upperMeters, coordinateY, coordinateZ}};
}

ProfileLinear densityReference(std::optional<double> peakMeters) {
    if (!peakMeters) {
        return {{{0, 0}, {0.5, 0}, {1, 0}}};
    }
    return {{{*peakMeters - fixtures::peakHalfWidthMeters, 0},
             {*peakMeters, fixtures::peakHalfWidthMeters * fixtures::peakSlopeKilogramsPerFourthPowerMeter},
             {*peakMeters + fixtures::peakHalfWidthMeters, 0}}};
}

DensityEvidence densityEvidence(const world::MatterView& source, double tolerance, std::optional<double> witnessOnly) {
    using namespace simulation::refinement;
    const auto bounds =
        witnessOnly ? ActivityEvidence{ActivitySource::materialRange, tolerance, witnessOnly, std::nullopt}
                    : fixtures::checked(readMaterialActivity(source, densityTrace(0, 1),
                                                             {world::RangeQuantity::componentDensity,
                                                              fixtures::peakComponent, referenceAllowance, tolerance},
                                                             0.0),
                                        "read S09e activity enclosure");
    const std::array evidence{bounds};
    return {fixtures::checked(assessActivity(evidence), "assess the S09e density control"), bounds};
}
} // namespace derivean::engine::test::spatialAccuracy::refinementView
