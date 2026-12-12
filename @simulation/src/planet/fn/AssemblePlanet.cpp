#include "planet/fn/AssemblePlanet.hpp"
#include "planet/fn/ChemicalBalance.hpp"

#include "atmosphere/fn/InitializeGasColumns.hpp"
#include "interior/fn/BuildMantleProfile.hpp"
#include "magma/constant/InitialSilicate.hpp"
#include "magma/fn/InitializeMagmaOcean.hpp"
#include "magma/fn/SilicateInventory.hpp"
#include "world-grid/constant/Resolution.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <cmath>
#include <numeric>
#include <utility>
#include <vector>

namespace derivean::simulation::planet {
namespace {

std::vector<double> sphericalRadii(const interior::MantleProfile& profile, double surfaceRadiusMeters) {
    std::vector<double> radii;
    radii.reserve(profile.shells.size() * 2 + 1);
    for (auto shell = profile.shells.rbegin(); shell != profile.shells.rend(); ++shell) {
        radii.push_back(shell->innerRadiusMeters);
    }
    radii.push_back(surfaceRadiusMeters);
    // Mirror the same spacing above the surface for computational clearance.
    // The gas inventory is still column-integrated and sets no outer height.
    for (const auto& shell : profile.shells) {
        radii.push_back(surfaceRadiusMeters + (surfaceRadiusMeters - shell.innerRadiusMeters));
    }
    return radii;
}

} // namespace

std::optional<PlanetAssembly> assemblePlanet(PlanetInterior solution, std::uint32_t panelWidth) {
    if (!panelWidth || panelWidth > world::detailedPanelWidth) {
        return std::nullopt;
    }
    auto& gas = solution.atmosphere;
    const auto& core = solution.liquidCore;
    const auto& retained = solution.retainedSilicate;
    const double coreMass = std::accumulate(core.elements.begin(), core.elements.end(), 0.0);
    const double retainedMass = std::accumulate(retained.begin(), retained.end(), 0.0);
    // A horizontal split must leave every parent interval intact. Both
    // resolutions use the radial spacing of the detailed surface grid.
    constexpr auto referenceColumns = world::surfaceCellCount(world::detailedPanelWidth);
    const auto profile = interior::buildMantleProfile(solution.radiusMeters, core.radiusMeters, coreMass, retainedMass,
                                                      gas.surfacePressurePascals,
                                                      solution.referencePotentialTemperatureKelvin, referenceColumns);
    if (!profile || profile->shells.empty() ||
        !(std::abs(profile->shells.back().innerPressurePascals / core.boundaryPressurePascals - 1.0) <= 1.0e-11)) {
        return {};
    }
    const auto radii = sphericalRadii(*profile, solution.radiusMeters);
    auto grid = world::buildWorldGrid(panelWidth, radii, solution.radiusMeters);
    if (!grid || !atmosphere::initializeGasColumns(gas, *grid)) {
        return {};
    }
    auto inventory = magma::silicateInventory(grid, retained);
    if (!inventory) {
        return {};
    }
    auto ocean = magma::initializeMagmaOcean(*inventory, retained, *profile, solution.preImpact, solution.impactBudget);
    const double gasMass = std::accumulate(gas.elements.begin(), gas.elements.end(), 0.0);
    if (!ocean ||
        !(std::abs((gasMass + ocean->silicateMassKilograms) / magma::bulkSilicateMassKilograms - 1.0) <= 1.0e-11)) {
        return {};
    }
    auto materials = std::make_shared<const PlanetMaterials>(
        PlanetMaterials{solution.preImpact, solution.impactBudget, core, std::move(gas),
                        std::make_shared<const world::MaterialInventory>(std::move(*inventory)), std::move(*ocean)});
    if (!chemicalBalanceAfterRefresh(*materials)) {
        return {};
    }
    return PlanetAssembly{std::move(grid), std::move(materials)};
}

} // namespace derivean::simulation::planet
