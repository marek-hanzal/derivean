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
world::MaterialPointInput owner(double originMeters, double energyJoules,
                                world::Vector3Double momentumKilogramMetersPerSecond = {}) {
    const world::MaterialVolume support{{
        world::Vector3Double{originMeters, 0, 0},
        {originMeters + 1, 0, 0},
        {originMeters, 1, 0},
        {originMeters, 0, 1},
    }};
    return {support, {{simulation::thermodynamics::ironComponent, 2}}, energyJoules, momentumKilogramMetersPerSecond};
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

    constexpr world::Vector3Double momentum{0, 4, 0};
    const auto moving = planetChecks::checked(
        world::assembleMaterialFields(std::array{owner(0, backgroundJoules), owner(2, 32, momentum)}, 2));
    const auto gained = planetInterval::compareMaterialEndpoints(*before, *moving);
    const auto lost = planetInterval::compareMaterialEndpoints(*moving, *before);
    require(gained && lost, "homogeneous motion must supply both signed endpoint comparisons");
    compare(gained->resolvedKineticEnergyJoules, 4, "moving 2 kg at 2 m/s gains kinetic energy in J");
    compare(lost->resolvedKineticEnergyJoules, -4, "return to rest loses kinetic energy in J");
    // Uniform momentum acts at the vertex mean (2.25, 0.25, 0.25) m. Its cross product with (0, 4, 0) kg m/s
    // about the origin is (-1, 0, 9) kg m²/s.
    const auto compareMoment = [](world::Vector3Double actual, world::Vector3Double expected, std::string_view label) {
        compare(actual.coordinateX, expected.coordinateX, std::format("{} X", label));
        compare(actual.coordinateY, expected.coordinateY, std::format("{} Y", label));
        compare(actual.coordinateZ, expected.coordinateZ, std::format("{} Z", label));
    };
    compareMoment(gained->linearMomentumKilogramMetersPerSecond, momentum, "moving gain kg m/s");
    compareMoment(lost->linearMomentumKilogramMetersPerSecond, {0, -4, 0}, "return to rest kg m/s");
    compareMoment(gained->angularMomentumKilogramMetersSquaredPerSecond, {-1, 0, 9}, "moving gain kg m²/s");
    compareMoment(lost->angularMomentumKilogramMetersSquaredPerSecond, {1, 0, -9}, "return to rest kg m²/s");
    std::puts("S09j | production motion differences ±4 J and ±(-1, 0, 9) kg m²/s PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09j endpoint control failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
