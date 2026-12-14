#include "RefinementVolumeError.hpp"

#include "../PeakReadingCase.hpp"
#include "../SpatialReadingFixtures.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/schema/ComponentMass.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::engine::test::spatialAccuracy::refinementControl {
namespace {
using world::ExactMaterialFieldNumber;

ExactMaterialFieldNumber square(const ExactMaterialFieldNumber& value) {
    return value * value;
}

double roundedUpperRoot(const ExactMaterialFieldNumber& meanSquaredError) {
    fixtures::require(meanSquaredError >= 0, "negative squared density error in the refinement control control");
    double result = std::sqrt(world::roundRationalToBinary64(meanSquaredError));
    while (square(world::rationalCoordinate(result)) < meanSquaredError) {
        result = std::nextafter(result, std::numeric_limits<double>::infinity());
    }
    return result;
}
} // namespace

double volumeDensityError(const world::MatterView& source) {
    const auto& fields = *source->fields;
    ExactMaterialFieldNumber totalVolume = 0;
    ExactMaterialFieldNumber integratedVariance = 0;
    for (std::uint32_t point = 0; point < fields.extents.size(); ++point) {
        const auto& extent = fields.extents[point];
        const auto geometry = world::exactMaterialFieldGeometry(extent);
        const auto gradient = world::exactMaterialFieldPosition(
            world::fieldGradient(world::pointFieldGradients(fields, point), world::MaterialFieldQuantity::componentMass,
                                 fixtures::peakComponent));

        // Lasserre (2021), theorem 1.1 at degree two, preprint v2 (2020), p. 2 (docs/credits.md).
        // Centered vertex values sum to zero.
        ExactMaterialFieldNumber squaredDeviations = 0;
        for (const auto& corner : extent.cornersMeters) {
            const auto cornerPosition = world::exactMaterialFieldPosition(corner);
            ExactMaterialFieldNumber deviation = 0;
            for (std::size_t axis = 0; axis < gradient.size(); ++axis) {
                deviation += gradient[axis] * (cornerPosition[axis] - geometry.centroidMeters[axis]);
            }
            squaredDeviations += square(deviation);
        }
        totalVolume += geometry.volumeCubicMeters;
        integratedVariance += geometry.volumeCubicMeters * squaredDeviations / 20;
    }
    fixtures::require(totalVolume > 0, "the density error control requires a positive volume");
    return roundedUpperRoot(integratedVariance / totalVolume);
}

double referenceVolumeDensityError(const world::MatterView& source, const ProfileLinear& reference,
                                   world::SpaceBox body) {
    const auto& fields = *source->fields;
    const ExactMaterialFieldNumber base = world::rationalCoordinate(reference.back().coordinateMetres) -
                                          world::rationalCoordinate(reference.front().coordinateMetres);
    const auto peak = world::rationalCoordinate(reference[1].densityKilogramsPerCubicMetre);
    const auto lower = world::exactMaterialFieldPosition(body.lowerMeters);
    const auto upper = world::exactMaterialFieldPosition(body.upperMeters);
    const ExactMaterialFieldNumber crossSection = (upper[1] - lower[1]) * (upper[2] - lower[2]);
    const ExactMaterialFieldNumber volume = crossSection * (upper[0] - lower[0]);
    // Each ramp contributes its volume times peak density squared divided by three.
    ExactMaterialFieldNumber error = crossSection * base * square(peak) / 3;
    for (std::size_t point = 0; point < fields.extents.size(); ++point) {
        const auto components = world::pointComponents(fields, point);
        const auto found = std::ranges::find(components, fixtures::peakComponent, &world::ComponentMass::component);
        if (found != components.end()) {
            const auto ownerVolume = world::exactMaterialFieldGeometry(fields.extents[point]).volumeCubicMeters;
            error -= square(world::rationalCoordinate(found->kilograms)) / ownerVolume;
        }
    }
    return roundedUpperRoot(error / volume);
}
} // namespace derivean::engine::test::spatialAccuracy::refinementControl
