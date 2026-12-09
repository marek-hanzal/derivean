#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "post-impact-cooling/fn/EvaluatePostImpactCooling.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

int runPostImpactPlanetCoolingTests() {
    using namespace postImpact;
    constexpr double tenDays = 10.0 * 86400.0;
    const auto start = evaluatePostImpactPlanetCooling(0.0);
    const auto uniform = evaluatePostImpactPlanetCooling(tenDays, false);
    const auto radial = evaluatePostImpactCooling(tenDays);
    const auto sunlit = evaluatePostImpactPlanetCooling(tenDays);
    if (!start || !uniform || !radial || !sunlit) return 1;

    const auto& grid = postImpactPlanetGrid();
    const auto [low, high] = std::ranges::minmax(sunlit->surfaceTemperaturesKelvin);
    const double residual = sunlit->storedEnergyLossJoules + sunlit->absorbedEnergyJoules - sunlit->radiatedEnergyJoules;
    const double projectedSunlight = astronomy::evaluatePlanetaryAstronomy({}, 0.0).solarConstantWattsPerSquareMeter *
        0.25 * grid.totalSurfaceAreaSquareMeters * tenDays;
    const bool uniformControl = std::ranges::all_of(start->surfaceTemperaturesKelvin, [](double temperature) {
        return temperature == mantlePotentialTemperatureKelvin;
    }) && std::ranges::all_of(uniform->surfaceTemperaturesKelvin, [&](double temperature) {
        return temperature == radial->surfaceTemperatureKelvin;
    }) && uniform->transferredHeatFromWarmRegionsJoules == 0.0 && uniform->absorbedEnergyJoules == 0.0;
    const bool sunlight = high > low && low >= radial->surfaceTemperatureKelvin &&
        sunlit->transferredHeatFromWarmRegionsJoules > 0.0 &&
        std::abs(sunlit->absorbedEnergyJoules - projectedSunlight) < 1.0e-12 * projectedSunlight &&
        std::abs(residual) < 1.0e-10 * sunlit->radiatedEnergyJoules;
    bool regions = grid.cellDirections.size() == postImpactPlanetRegionCount;
    for (std::size_t region = 0; region < grid.cellDirections.size(); ++region) {
        regions &= locatePostImpactPlanetRegion(grid.cellDirections[region]) == region;
    }
    std::printf("[post-impact-planet] %s | uniform=%d regions=%d; %.3f–%.3f K at 10 days, energy residual %+.3e\n",
        uniformControl && sunlight && regions ? "PASS" : "FAIL", uniformControl, regions,
        low, high, residual / sunlit->radiatedEnergyJoules);
    return uniformControl && sunlight && regions ? 0 : 1;
}

} // namespace derivean::simulation::test
