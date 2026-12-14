#include "PeakReadingCase.hpp"

#include "SpatialReadingFixtures.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "matter-field/schema/MaterialFieldQuantity.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::engine::test::spatialAccuracy::fixtures {
world::SpaceBox peakBox(double left, double right, world::Vector3Double translation) {
    return world::planetBox({{left, 0, 0}, {right, 1, 1}}, translation);
}

world::SpatialLayout peakLayout(double cellWidthMeters, world::Vector3Double translation) {
    return {world::planetBox({{-1, -1, -1}, {2, 2, 2}}, translation), cellWidthMeters, 8192};
}

std::vector<world::MaterialPointInput> peakInputs(double peakMeters, world::Vector3Double translation) {
    const std::array knots{0.0, peakMeters - peakHalfWidthMeters, peakMeters, peakMeters + peakHalfWidthMeters, 1.0};
    std::vector<world::MaterialPointInput> result;
    for (std::size_t interval = 0; interval + 1 < knots.size(); ++interval) {
        const auto box = peakBox(knots[interval], knots[interval + 1], translation);
        const double widthMeters = box.upperMeters.coordinateX - box.lowerMeters.coordinateX;
        const double tetrahedronCubicMeters = widthMeters / 6;
        const bool ascending = interval == 1;
        const bool descending = interval == 2;
        const double backgroundMass = interval < 2 ? tetrahedronCubicMeters : widthMeters / 2;
        appendBox(result, box, [&](const world::MaterialVolume& extent) {
            world::MaterialPointInput input{extent, {{backgroundComponent, backgroundMass}}, 0, {}};
            if (ascending || descending) {
                const double highDensitySideMeters =
                    ascending ? box.upperMeters.coordinateX : box.lowerMeters.coordinateX;
                const auto highCorners = std::ranges::count_if(extent.cornersMeters, [&](world::Vector3Double corner) {
                    return corner.coordinateX == highDensitySideMeters;
                });
                const double averageDensity =
                    peakSlopeKilogramsPerFourthPowerMeter * widthMeters * (static_cast<double>(highCorners) / 4);
                double massKilograms = tetrahedronCubicMeters * averageDensity;
                // Bias the rounded input upward by enough ulps for the three arithmetic stages. This preserves the
                // exact nonnegative endpoint invariant at the zero-density edge on the stored binary64 geometry.
                for (int roundingStep = 0; roundingStep < 4; ++roundingStep) {
                    massKilograms = std::nextafter(massKilograms, std::numeric_limits<double>::infinity());
                }
                input.components.push_back({peakComponent, massKilograms});
                input.fieldGradients.push_back(
                    {world::MaterialFieldQuantity::componentMass,
                     peakComponent,
                     {ascending ? peakSlopeKilogramsPerFourthPowerMeter : -peakSlopeKilogramsPerFourthPowerMeter, 0,
                      0}});
            }
            return input;
        });
    }
    return result;
}

double expectedPeakMassKilograms(double leftMeters, double rightMeters, double peakMeters) {
    // The primitive is the area of a triangle with base u and height 40*u, or the full area minus the
    // unvisited right triangle. Multiplication by the 1 m^2 cross-section converts density area to mass.
    const auto primitive = [=](double coordinateMeters) {
        const double offsetMeters = coordinateMeters - peakMeters;
        const double remainingMeters = std::max(0.0, peakHalfWidthMeters - std::abs(offsetMeters));
        const double triangleKilograms = 20 * remainingMeters * remainingMeters;
        return offsetMeters <= 0 ? triangleKilograms : 0.10 - triangleKilograms;
    };
    return primitive(rightMeters) - primitive(leftMeters);
}
} // namespace derivean::engine::test::spatialAccuracy::fixtures
