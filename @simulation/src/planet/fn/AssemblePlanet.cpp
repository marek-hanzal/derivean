#include "planet/fn/AssemblePlanet.hpp"
#include "planet/fn/ChemicalBalance.hpp"

#include "interior/fn/BuildMantleProfile.hpp"
#include "magma/constant/InitialSilicate.hpp"
#include "magma/fn/ConservesMantleInventory.hpp"
#include "magma/fn/InitializeMagmaOcean.hpp"
#include "magma/fn/SilicateInventory.hpp"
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

std::optional<PlanetAssembly> assemblePlanet(PlanetInterior solution) {
    auto& gas = solution.atmosphere;
    const auto& core = solution.liquidCore;
    const auto& retained = solution.retainedSilicate;
    const auto& profile = solution.silicates.profile;
    if (profile.shells.empty() || profile.shells.back().innerPressurePascals != core.boundaryPressurePascals ||
        profile.shells.front().outerRadiusMeters != solution.radiusMeters ||
        profile.shells.back().innerRadiusMeters != core.radiusMeters) {
        return {};
    }
    const auto radii = sphericalRadii(profile, solution.radiusMeters);
    auto grid = world::buildWorldGrid(solution.silicates.panelWidth, radii, solution.radiusMeters);
    if (!grid || gas.columns.size() != grid->totalCellCount ||
        solution.silicates.surfaceElements.size() != grid->totalCellCount) {
        return {};
    }
    auto inventory =
        magma::silicateInventory(grid, solution.silicates.inheritedElements, solution.silicates.surfaceElements);
    if (!inventory) {
        return {};
    }
    auto ocean = magma::initializeMagmaOcean(*inventory, solution.silicates);
    const double gasMass = std::accumulate(gas.elements.begin(), gas.elements.end(), 0.0);
    if (!ocean || !magma::conservesMantleInventory(*ocean, retained) ||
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
