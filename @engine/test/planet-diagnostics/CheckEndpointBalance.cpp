#include "CheckEndpointBalance.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"
#include "planet-interval/fn/CompareMaterialEndpoints.hpp"
#include "planet-run/RunExpectations.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <array>
#include <cstdio>

namespace derivean::engine::test {
namespace {
world::MaterialPointInput owner(double originMeters, double energyJoules) {
    const world::MaterialVolume support{{
        world::Vector3Double{originMeters, 0, 0},
        {originMeters + 1, 0, 0},
        {originMeters, 1, 0},
        {originMeters, 0, 1},
    }};
    return {support, {{simulation::thermodynamics::ironComponent, 2}}, energyJoules, {}};
}
} // namespace

bool checkPlanetEndpointBalance() try {
    constexpr double backgroundJoules = 0x1p60;
    const auto before =
        planetChecks::checked(world::assembleMaterialFields(std::array{owner(0, backgroundJoules), owner(2, 32)}, 1));
    const auto after =
        planetChecks::checked(world::assembleMaterialFields(std::array{owner(0, backgroundJoules), owner(2, 40)}, 2));
    const auto originalStock = planetDiagnostics::readPlanetMaterialTotals(*before);
    const auto changedStock = planetDiagnostics::readPlanetMaterialTotals(*after);
    require(originalStock && changedStock, "control material columns must have complete inventories");
    compare(originalStock->internalEnergyJoules, backgroundJoules, "original control stock in J");
    compare(changedStock->internalEnergyJoules, backgroundJoules, "changed control stock in J");

    const auto unchanged = planetInterval::compareMaterialEndpoints(*before, *before);
    const auto difference = planetInterval::compareMaterialEndpoints(*before, *after);
    require(unchanged && difference, "valid control endpoints must report their material balance");
    compare(unchanged->internalEnergyJoules, 0, "unchanged endpoint energy in J");
    compare(difference->internalEnergyJoules, 8, "unexplained endpoint energy in J");
    require(difference->components == std::vector{world::ComponentMass{simulation::thermodynamics::ironComponent, 0}} &&
                difference->linearMomentumKilogramMetersPerSecond == world::Vector3Double{} &&
                difference->angularMomentumKilogramMetersSquaredPerSecond == world::Vector3Double{} &&
                difference->resolvedKineticEnergyJoules == 0,
            "the energy-only control must preserve Fe, momentum and motion");
    std::puts("S09j | identical endpoint 0 J, unexplained +8 J despite equal rounded stocks PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09j endpoint control failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
