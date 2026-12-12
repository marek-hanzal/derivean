#include "planet/fn/InitializePlanetMaterials.hpp"

#include "atmosphere/fn/InitializeGasColumns.hpp"
#include "interior/fn/BuildMantleProfile.hpp"
#include "magma/constant/InitialSilicate.hpp"
#include "magma/fn/InitializeMagmaOcean.hpp"

#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::simulation::planet {

std::shared_ptr<const PlanetMaterials> initializePlanetMaterials(const sphere::VoronoiSphereGrid& grid,
                                                                 PlanetInterior solution) {
    auto& gas = solution.atmosphere;
    if (grid.planetRadiusMeters != solution.radiusMeters || !atmosphere::initializeGasColumns(gas, grid)) {
        return {};
    }
    const auto& core = solution.liquidCore;
    const auto& retained = solution.retainedSilicate;
    const double coreMass = std::accumulate(core.elements.begin(), core.elements.end(), 0.0);
    const double retainedMass = std::accumulate(retained.begin(), retained.end(), 0.0);
    const auto profile = interior::buildMantleProfile(
        grid.planetRadiusMeters, core.radiusMeters, coreMass, retainedMass, gas.surfacePressurePascals,
        solution.referencePotentialTemperatureKelvin, grid.totalCellCount);
    if (!profile ||
        !(std::abs(profile->shells.back().innerPressurePascals / core.boundaryPressurePascals - 1.0) <= 1.0e-11)) {
        return {};
    }
    auto ocean = magma::initializeMagmaOcean(grid, retained, *profile, solution.preImpact, solution.impactBudget);
    const double gasMass = std::accumulate(gas.elements.begin(), gas.elements.end(), 0.0);
    if (!ocean ||
        !(std::abs((gasMass + ocean->silicateMassKilograms) / magma::bulkSilicateMassKilograms - 1.0) <= 1.0e-11)) {
        return {};
    }
    return std::make_shared<const PlanetMaterials>(
        PlanetMaterials{solution.preImpact, solution.impactBudget, core, std::move(gas), std::move(*ocean)});
}

} // namespace derivean::simulation::planet
