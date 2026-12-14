#include "CheckEndpointBalance.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-diagnostics/fn/ReadPlanetMaterialTotals.hpp"
#include "planet-interval/fn/CompareMaterialEndpoints.hpp"
#include "planet-run/RunExpectations.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <limits>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace derivean::engine::test {
namespace {
world::MaterialPointInput owner(double originMeters, double energyJoules,
                                world::Vector3Double momentumKilogramMetersPerSecond = {}, double massKilograms = 2) {
    const world::MaterialVolume support{{
        world::Vector3Double{originMeters, 0, 0},
        {originMeters + 1, 0, 0},
        {originMeters, 1, 0},
        {originMeters, 0, 1},
    }};
    return {support,
            {{simulation::thermodynamics::ironComponent, massKilograms}},
            energyJoules,
            momentumKilogramMetersPerSecond};
}

void checkEqualEnergyAcrossRevisions() {
    // All three energy coefficients are identical at both endpoints. Their orders of magnitude differ enough
    // to produce a spurious residual if the small remainders of the two reductions are accumulated in sequence.
    const std::array stored{
        owner(0, 0x1.780000000000cp+14, {}, 750),
        owner(2, 0x1.f000000000000p+66, {}, 750),
        owner(4, 0x1.200000000001cp+6, {}, 750),
    };
    const auto opening = planetChecks::checked(world::assembleMaterialFields(stored, 1));
    const auto closing = planetChecks::checked(world::assembleMaterialFields(stored, 2));
    const auto difference = planetInterval::compareMaterialEndpoints(*opening, *closing);
    require(difference.has_value(), "identical valid energy columns on revisions 1 and 2 must have a balance");
    require(difference->internalEnergyJoules == 0,
            std::format("identical energy columns on revisions 1 and 2 returned {:a} J, expected 0 J",
                        difference->internalEnergyJoules));
}

std::array<world::MaterialPointInput, 2> bisectControlOwner(const world::MaterialPointInput& parent) {
    auto children = std::array{parent, parent};
    // Cutting through one edge midpoint and the opposite edge partitions this dyadic support into equal halves.
    const auto& corners = parent.extent.cornersMeters;
    const auto midpoint = world::scaleVector(world::addVectors(corners[0], corners[1]), 0.5);
    children[0].extent.cornersMeters[1] = midpoint;
    children[1].extent.cornersMeters[0] = midpoint;
    for (auto& child : children) {
        child.internalEnergyJoules *= 0.5;
        child.components.front().kilograms *= 0.5;
        compare(world::materialVolumeCubicMeters(child.extent), world::materialVolumeCubicMeters(parent.extent) / 2,
                "bisected control support in m³");
    }
    require(!world::interiorsIntersect(children[0].extent, children[1].extent),
            "bisected control owners have overlapping interiors");
    return children;
}

void checkSubdivisionEnergyBalance() {
    const auto first = owner(0, 0x1p+109);
    const auto second = owner(2, 0x1.b333333333333p+55);
    const auto halves = bisectControlOwner(first);
    const auto secondHalves = bisectControlOwner(second);
    const auto firstQuarters = bisectControlOwner(secondHalves[0]);
    const auto secondQuarters = bisectControlOwner(secondHalves[1]);
    std::vector opening{first, second};
    std::vector closing{halves[0], firstQuarters[0], halves[1], firstQuarters[1], secondQuarters[0], secondQuarters[1]};
    std::string failures;
    const auto checkEndpoints = [&](std::span<const world::MaterialPointInput> starts,
                                    std::span<const world::MaterialPointInput> ends, double expectedJoules,
                                    std::string_view input) {
        const auto before = planetChecks::checked(world::assembleMaterialFields(starts, 1));
        const auto after = planetChecks::checked(world::assembleMaterialFields(ends, 2));
        const auto forward = planetInterval::compareMaterialEndpoints(*before, *after);
        const auto backward = planetInterval::compareMaterialEndpoints(*after, *before);
        require(forward && backward, std::format("{} | missing the material endpoint balances", input));
        const std::vector unchangedMass{world::ComponentMass{simulation::thermodynamics::ironComponent, 0}};
        require(forward->components == unchangedMass && backward->components == unchangedMass,
                std::format("{} | subdivision must preserve Fe in kg", input));
        const double expectedBackwardJoules = expectedJoules == 0 ? 0 : -expectedJoules;
        if (forward->internalEnergyJoules != expectedJoules ||
            backward->internalEnergyJoules != expectedBackwardJoules) {
            failures += std::format("\n{} | forward {:g}, backward {:g} J, expected {:g}, {:g} J", input,
                                    forward->internalEnergyJoules, backward->internalEnergyJoules, expectedJoules,
                                    expectedBackwardJoules);
        }
    };
    constexpr std::array positions{std::pair{0, 0}, std::pair{1, 3}, std::pair{2, 6}};
    for (const auto ordering : {"interleaved", "reversed"}) {
        checkEndpoints(opening, closing, 0, ordering);
        for (const auto [openingPosition, closingPosition] : positions) {
            auto starts = opening;
            auto ends = closing;
            starts.insert(starts.begin() + openingPosition, owner(4, 40));
            ends.insert(ends.begin() + closingPosition, owner(4, 40));
            const auto context =
                std::format("{} extra owner at slots {}/{}", ordering, openingPosition, closingPosition);
            checkEndpoints(starts, ends, 0, context + " retaining 40 J");
            ends[closingPosition].internalEnergyJoules = 32;
            checkEndpoints(starts, ends, -8, context + " changing 40 to 32 J");
        }
        std::ranges::reverse(opening);
        std::ranges::reverse(closing);
    }
    require(failures.empty(), "loss of precision in subdivision endpoint energy" + failures);
    std::puts("S09j | subdivision preserves Fe and 0 J and resolves an independent ±8 J change in both orders PASS");
}

void checkUnavailableInventory(const world::MaterialFields& valid, const world::MaterialFields& invalid,
                               std::string_view problem) {
    const auto stock = planetDiagnostics::readPlanetMaterialTotals(invalid);
    require(!stock && !stock.error().empty(), std::format("{} must make the material totals unavailable", problem));
    require(!planetInterval::compareMaterialEndpoints(valid, invalid) &&
                !planetInterval::compareMaterialEndpoints(invalid, valid),
            std::format("{} must make the balance unavailable at either endpoint", problem));
}
} // namespace

bool checkPlanetEndpointBalance() try {
    checkEqualEnergyAcrossRevisions();
    checkSubdivisionEnergyBalance();
    constexpr double backgroundJoules = 0x1p60;
    const auto before =
        planetChecks::checked(world::assembleMaterialFields(std::array{owner(0, backgroundJoules), owner(2, 32)}, 1));
    const auto after =
        planetChecks::checked(world::assembleMaterialFields(std::array{owner(0, backgroundJoules), owner(2, 40)}, 2));
    auto invalidEnergy = *after;
    invalidEnergy.internalEnergyJoules.back() = std::numeric_limits<double>::quiet_NaN();
    checkUnavailableInventory(*before, invalidEnergy, "non-finite energy");
    auto negativeMass = *after;
    negativeMass.components.back().kilograms = -1;
    checkUnavailableInventory(*before, negativeMass, "negative component mass");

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
