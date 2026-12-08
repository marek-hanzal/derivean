#include "granular-pile/fn/MeasureGranularPile.hpp"
#include "granular-pile/fn/RelaxGranularPile.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

int runGranularPileTests() {
    using namespace granularPile;
    int failures = 0;
    const auto check = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Granular pile: %s\n", message);
        }
    };
    const auto near = [](double actual, double expected) { return std::abs(actual - expected) < 1e-12; };
    // Each meter of height contains 10 kg, and the stopping grade corresponds to a 5 kg difference.
    constexpr granularSlope::GranularSlopeGeometry geometry{2.0, 1.0, 10.0};
    const granularMaterial::GranularMaterial material{5.0, std::numbers::pi / 4.0, std::atan(0.5)};
    constexpr GranularPileState symmetric{2.0, 19.0, 2.0, 2.0};
    const auto initial = measureGranularPile(geometry, material, symmetric);
    const auto settled = relaxGranularPile(geometry, material, symmetric);
    const auto final = settled ? measureGranularPile(geometry, material, *settled) : std::nullopt;
    check(initial && settled && final && near(settled->leftMassKilograms, 6.0) &&
        near(settled->rightMassKilograms, 6.0) && near(settled->centerMassKilograms, 11.0) &&
        near(final->leftOutwardSlopeRadians, std::atan(0.5)) && near(final->rightOutwardSlopeRadians, std::atan(0.5)) &&
        near(initial->totalMassKilograms, 23.0) && near(final->totalMassKilograms, 23.0),
        "the two faces share the center, moving 4 kg each and settling at the measured stopping grade");
    check(initial && settled && final && near(initial->gravitationalEnergyJoules, 184.5) &&
        near(final->gravitationalEnergyJoules, 96.5) && near(settled->dissipatedEnergyJoules, 90.0) &&
        near(initial->gravitationalEnergyJoules + symmetric.dissipatedEnergyJoules,
            final->gravitationalEnergyJoules + settled->dissipatedEnergyJoules),
        "both friction deposits close the independent center-of-mass energy balance");

    const auto asymmetric = relaxGranularPile(geometry, material, {2.0, 22.0, 5.0});
    const auto mirrored = relaxGranularPile(geometry, material, {5.0, 22.0, 2.0});
    check(asymmetric && mirrored && near(asymmetric->leftMassKilograms, 8.0) &&
        near(asymmetric->rightMassKilograms, 8.0) && near(asymmetric->centerMassKilograms, 13.0) &&
        near(asymmetric->dissipatedEnergyJoules, 108.0) &&
        asymmetric->leftMassKilograms == mirrored->rightMassKilograms &&
        asymmetric->rightMassKilograms == mirrored->leftMassKilograms &&
        asymmetric->centerMassKilograms == mirrored->centerMassKilograms &&
        asymmetric->dissipatedEnergyJoules == mirrored->dissipatedEnergyJoules,
        "unequal faces move 6 and 3 kg and give exactly the mirrored result when exchanged");

    const auto weakSide = relaxGranularPile(geometry, material, {2.0, 32.0, 21.0});
    const auto oneUnstable = relaxGranularPile(geometry, material, {2.0, 18.0, 8.0});
    check(weakSide && near(weakSide->leftMassKilograms, 14.5) && near(weakSide->centerMassKilograms, 19.5) &&
        weakSide->rightMassKilograms == 21.0 && oneUnstable && near(oneUnstable->leftMassKilograms, 7.5) &&
        near(oneUnstable->centerMassKilograms, 12.5) && oneUnstable->rightMassKilograms == 8.0,
        "one active face can remove the other face's excess; a face at the starting threshold stays still");

    // The first step reduces the left difference from 16 to 5 kg and raises the right difference from 8 to 13.5 kg.
    constexpr GranularPileState descendingRow{26.0, 10.0, 2.0};
    const auto firstStep = relaxGranularPile(geometry, material, descendingRow);
    const auto secondStep = firstStep ? relaxGranularPile(geometry, material, *firstStep) : std::nullopt;
    const auto stableRow = secondStep ? relaxGranularPile(geometry, material, *secondStep) : std::nullopt;
    const auto firstProfile = firstStep ? measureGranularPile(geometry, material, *firstStep) : std::nullopt;
    const auto secondProfile = secondStep ? measureGranularPile(geometry, material, *secondStep) : std::nullopt;
    check(firstStep && firstProfile && near(firstStep->leftMassKilograms, 20.5) &&
        near(firstStep->centerMassKilograms, 15.5) && firstStep->rightMassKilograms == 2.0 &&
        firstProfile->rightOutwardSlopeRadians > material.startAngleRadians,
        "the first step loads the middle cell and triggers the right face for the next step");
    check(secondStep && stableRow && near(secondStep->leftMassKilograms, 20.5) &&
        near(secondStep->centerMassKilograms, 11.25) && near(secondStep->rightMassKilograms, 6.25) &&
        stableRow->dissipatedEnergyJoules == secondStep->dissipatedEnergyJoules &&
        stableRow->centerMassKilograms == secondStep->centerMassKilograms,
        "only the newly triggered face moves in the second step and the third step is at rest");
    check(firstStep && secondStep && firstProfile && secondProfile &&
        near(firstProfile->totalMassKilograms, 38.0) && near(secondProfile->totalMassKilograms, 38.0) &&
        near(firstStep->dissipatedEnergyJoules, 57.75) && near(secondStep->dissipatedEnergyJoules, 97.0625) &&
        near(firstProfile->gravitationalEnergyJoules + firstStep->dissipatedEnergyJoules, 390.0) &&
        near(secondProfile->gravitationalEnergyJoules + secondStep->dissipatedEnergyJoules, 390.0),
        "both steps conserve mass and independently balance gravitational and frictional energy");

    const auto falling = relaxGranularPile(geometry, material, {30.0, 12.0, 0.0});
    const auto fallingMirrored = relaxGranularPile(geometry, material, {0.0, 12.0, 30.0});
    const auto filling = relaxGranularPile(geometry, material, {19.0, 2.0, 19.0});
    check(falling && fallingMirrored && near(falling->leftMassKilograms, 19.0) &&
        near(falling->centerMassKilograms, 14.0) && near(falling->rightMassKilograms, 9.0) &&
        near(falling->dissipatedEnergyJoules, 203.0) && falling->leftMassKilograms == fallingMirrored->rightMassKilograms &&
        falling->centerMassKilograms == fallingMirrored->centerMassKilograms &&
        falling->rightMassKilograms == fallingMirrored->leftMassKilograms &&
        falling->dissipatedEnergyJoules == fallingMirrored->dissipatedEnergyJoules,
        "simultaneous throughflow settles both faces and is symmetric under reflection");
    check(filling && near(filling->leftMassKilograms, 15.0) && near(filling->centerMassKilograms, 10.0) &&
        near(filling->rightMassKilograms, 15.0) && near(filling->dissipatedEnergyJoules, 88.0),
        "simultaneously unstable shoulders can fill the center");

    const auto mild = relaxGranularPile(geometry, material, {2.0, 12.0, 2.0, 2.0});
    const auto repeated = settled ? relaxGranularPile(geometry, material, *settled) : std::nullopt;
    auto weightless = geometry;
    weightless.gravityMetersPerSecondSquared = 0.0;
    const auto noGravity = relaxGranularPile(weightless, material, symmetric);
    check(mild && mild->centerMassKilograms == 12.0 && mild->dissipatedEnergyJoules == 2.0 &&
        repeated && settled && repeated->centerMassKilograms == settled->centerMassKilograms &&
        repeated->dissipatedEnergyJoules == settled->dissipatedEnergyJoules &&
        noGravity && noGravity->centerMassKilograms == symmetric.centerMassKilograms &&
        !relaxGranularPile(geometry, material, {0.0, -1.0, 0.0}) &&
        !measureGranularPile(geometry, material, {0.0, 1.0, std::numeric_limits<double>::quiet_NaN()}),
        "stable, settled and weightless states stay put and invalid inventory is rejected");
    return failures;
}

} // namespace derivean::simulation::test
