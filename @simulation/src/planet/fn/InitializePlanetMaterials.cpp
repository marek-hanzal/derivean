#include "planet/fn/InitializePlanetMaterials.hpp"

#include "atmosphere/fn/PartitionAtmosphere.hpp"
#include "chemistry/fn/InitialComposition.hpp"
#include "magma/constant/InitialSilicate.hpp"
#include "magma/fn/InitializeMagmaOcean.hpp"

#include <cmath>
#include <numeric>
#include <utility>

namespace derivean::simulation::planet {

std::shared_ptr<const PlanetMaterials> initializePlanetMaterials(const sphere::VoronoiSphereGrid& grid,
                                                                 std::uint64_t seed, double planetMassKilograms) {
    // All metal segregation predates the scenario. Neither core mass nor
    // core volatiles can also supply the atmosphere.
    const auto mantle = chemistry::initialPrimitiveMantle(magma::bulkSilicateMassKilograms, seed);
    const auto gas = atmosphere::partitionAtmosphere(mantle, planetMassKilograms, grid.planetRadiusMeters);
    if (!gas) {
        return {};
    }
    chemistry::ElementMasses retained{};
    for (std::size_t element = 0; element < mantle.size(); ++element) {
        retained[element] = mantle[element] - gas->elements[element];
    }
    auto ocean = magma::initializeMagmaOcean(grid, seed, retained);
    if (!ocean) {
        return {};
    }
    const auto core = chemistry::initialLiquidCore(planetMassKilograms - magma::bulkSilicateMassKilograms);
    const double coreMass = std::accumulate(core.begin(), core.end(), 0.0);
    const double gasMass = std::accumulate(gas->elements.begin(), gas->elements.end(), 0.0);
    if (!(std::abs((coreMass + gasMass + ocean->silicateMassKilograms) / planetMassKilograms - 1.0) <= 1.0e-11)) {
        return {};
    }
    return std::make_shared<const PlanetMaterials>(PlanetMaterials{core, *gas, std::move(*ocean)});
}

} // namespace derivean::simulation::planet
