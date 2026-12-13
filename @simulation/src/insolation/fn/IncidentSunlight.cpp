#include "insolation/fn/IncidentSunlight.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "insolation/fn/ProjectedSunlitSolidAngle.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "solar-orbit/fn/SolarIrradiance.hpp"
#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <span>
#include <utility>

namespace derivean::simulation::insolation {
namespace {

double projectedCell(std::span<const math::Vector3Double> polygon, const math::Vector3Double& normalIntegral,
                     const math::Vector3Double& sun) noexcept {
    // A convex geodesic cell lies in a hemisphere if all its vertices
    // do. Only a crossing requires fresh intersections and arc angles.
    bool illuminated = false;
    bool dark = false;
    for (const auto& corner : polygon) {
        const double height = math::computeDotProduct(corner, sun);
        illuminated |= height > 0.0;
        dark |= height < 0.0;
        if (illuminated && dark) {
            return projectedSunlitSolidAngle(polygon, sun);
        }
    }
    return illuminated ? math::computeDotProduct(normalIntegral, sun) : 0.0;
}

// One sky for all polygons at a common physical instant. A unit weight
// yields W/m². A quadrature weight in seconds contributes J/m².
bool accumulateSunlight(const world::WorldGrid& grid, const astronomy::PlanetaryAstronomyState& planet, double weight,
                        std::span<double> values) {
    if (values.empty() || grid.cellNormalIntegrals.size() != values.size() ||
        grid.cellPolygonCornerDirections.size() != values.size() ||
        grid.cellAreasSquareMeters.size() != values.size()) {
        return false;
    }
    const auto& sun = planet.sunDirectionUnit;
    const double normalFlux = astronomy::solarIrradianceAtDistance(planet.referenceSolarIrradianceWattsPerSquareMeter,
                                                                   planet.sunDistanceMeters);
    if (!std::isfinite(normalFlux) || normalFlux < 0.0 || !(planet.sunDistanceMeters > 0.0) ||
        !std::isfinite(planet.sunDistanceMeters) || !std::isfinite(sun.coordinateX) ||
        !std::isfinite(sun.coordinateY) || !std::isfinite(sun.coordinateZ)) {
        return false;
    }
    const double radiusSquared = grid.planetRadiusMeters * grid.planetRadiusMeters;
    for (std::size_t cell = 0; cell < values.size(); ++cell) {
        const auto& polygon = grid.cellPolygonCornerDirections[cell];
        const double projectedArea = radiusSquared * projectedCell(polygon, grid.cellNormalIntegrals[cell], sun);
        const double flux = normalFlux * projectedArea / grid.cellAreasSquareMeters[cell];
        if (!std::isfinite(flux) || flux < 0.0 || flux > normalFlux) {
            return false;
        }
        values[cell] += weight * flux;
    }
    return true;
}
} // namespace

bool evaluateIncidentIrradiance(const world::WorldGrid& grid, const astronomy::PlanetaryAstronomyState& planet,
                                std::vector<double>& wattsPerSquareMeter) {
    wattsPerSquareMeter.assign(grid.totalCellCount, 0.0);
    return accumulateSunlight(grid, planet, 1.0, wattsPerSquareMeter);
}

bool integrateIncidentSunlight(const world::WorldGrid& grid, const astronomy::PlanetaryOrbitConfiguration& orbit,
                               time::SimulationClock start, time::SimulationClock target, double solarDaySeconds,
                               std::optional<IncidentSolarEnergy>& result, planet::StepProgress* progress) {
    const double durationSeconds = time::computeSimulationClockDifferenceSeconds(target, start);
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0) || !std::isfinite(solarDaySeconds) ||
        !(solarDaySeconds > 0.0)) {
        return false;
    }
    // Compare split endpoints. Subtracting them first can round a
    // requested full solar day slightly above the starting period.
    if (time::compareSimulationClocks(target, time::advanceSimulationClock(start, solarDaySeconds)) > 0) {
        result.reset();
        return true;
    }
    // Goosse et al. (2010), section 2.1.3.3, integrated with the moving
    // terminator and orbital geometry at each node. NIST DLMF table 3.5.1.
    constexpr std::array nodes{-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831, 0.9061798459386640};
    constexpr std::array weights{0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665,
                                 0.2369268850561891};
    constexpr double panelsPerDay = 512.0;
    const double panels = std::clamp(std::ceil(panelsPerDay * (durationSeconds / solarDaySeconds)), 1.0, panelsPerDay);
    const double halfWidthSeconds = durationSeconds / (2.0 * panels);
    IncidentSolarEnergy energy{durationSeconds, std::vector<double>(grid.totalCellCount)};
    for (std::size_t panel = 0; panel < static_cast<std::size_t>(panels); ++panel) {
        if (progress) {
            if (progress->cancelled.load(std::memory_order_relaxed)) {
                return false;
            }
            progress->fraction.store(static_cast<double>(panel) / panels, std::memory_order_relaxed);
        }
        for (std::size_t node = 0; node < nodes.size(); ++node) {
            const double offsetSeconds = (2.0 * static_cast<double>(panel) + 1.0 + nodes[node]) * halfWidthSeconds;
            const auto clock = time::advanceSimulationClock(start, offsetSeconds);
            const auto planet = astronomy::evaluatePlanetaryAstronomy(orbit, clock);
            if (!accumulateSunlight(grid, planet, weights[node] * halfWidthSeconds, energy.joulesPerSquareMeter)) {
                return false;
            }
        }
    }
    result = std::move(energy);
    return true;
}

} // namespace derivean::simulation::insolation
