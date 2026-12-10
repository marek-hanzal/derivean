#include "post-impact-planet-insolation/fn/ComputePostImpactInsolation.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"

#include <cmath>

namespace derivean::simulation::postImpact {

std::array<double, postImpactPlanetRegionCount> computePostImpactInsolation(
    const sphere::VoronoiSphereGrid& grid) noexcept {
    const auto astronomy = astronomy::evaluatePlanetaryAstronomy({}, 0.0);
    std::array<double, postImpactPlanetRegionCount> dailyMean{};
    double weightedSum = 0.0;
    for (std::size_t region = 0; region < dailyMean.size(); ++region) {
        const auto& direction = grid.cellDirections[region];
        // At equinox the daily mean is proportional to cosine(latitude) (Berger 1978).
        dailyMean[region] = std::hypot(direction.coordinateX, direction.coordinateZ);
        weightedSum += dailyMean[region] * grid.cellAreasSquareMeters[region];
    }
    // Correct the centroid quadrature to the sphere's exact projected area: one quarter of its surface.
    const double scale =
        astronomy.solarConstantWattsPerSquareMeter * grid.totalSurfaceAreaSquareMeters / (4.0 * weightedSum);
    for (auto& flux : dailyMean) {
        flux *= scale;
    }
    return dailyMean;
}

} // namespace derivean::simulation::postImpact
