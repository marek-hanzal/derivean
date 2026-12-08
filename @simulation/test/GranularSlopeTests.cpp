#include "granular-slope/fn/MeasureGranularSlope.hpp"
#include "granular-slope/fn/RelaxGranularSlope.hpp"

#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

int runGranularSlopeTests() {
    using namespace granularSlope;
    int failures = 0;
    const auto check = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Granular slope: %s\n", message);
        }
    };
    const auto near = [](double actual, double expected) { return std::abs(actual - expected) < 1e-12; };
    // Two 2 m² cells separated by 1 m. With 5 kg/m³ each meter of height contains 10 kg.
    constexpr GranularSlopeGeometry geometry{2.0, 1.0, 10.0};
    const granularMaterial::GranularMaterial material{5.0, std::numbers::pi / 4.0, std::atan(0.5)};
    constexpr GranularSlopeState mild{14.0, 6.0, 2.0};
    constexpr GranularSlopeState steep{18.0, 2.0, 2.0};
    const auto unchanged = relaxGranularSlope(geometry, material, mild);
    const auto boundary = relaxGranularSlope(geometry, material, {15.0, 5.0, 2.0});
    check(unchanged && unchanged->leftMassKilograms == 14.0 && unchanged->rightMassKilograms == 6.0 &&
        unchanged->dissipatedEnergyJoules == 2.0 && boundary && boundary->leftMassKilograms == 15.0,
        "an inactive slope remains at rest between the stopping and starting angles, including at the starting angle");

    const auto initial = measureGranularSlope(geometry, material, steep);
    const auto settled = relaxGranularSlope(geometry, material, steep);
    const auto final = settled ? measureGranularSlope(geometry, material, *settled) : std::nullopt;
    check(initial && settled && final && near(settled->leftMassKilograms, 12.5) && near(settled->rightMassKilograms, 7.5) &&
        near(initial->totalMassKilograms, 20.0) && near(final->totalMassKilograms, 20.0) &&
        near(final->leftHeightMeters, 1.25) && near(final->rightHeightMeters, 0.75) && near(final->slopeRadians, std::atan(0.5)),
        "a moving pair reaches its measured stop grade by moving the same mass out of one cell and into the other");
    check(initial && settled && final && near(initial->gravitationalEnergyJoules, 164.0) &&
        near(final->gravitationalEnergyJoules, 106.25) && near(settled->dissipatedEnergyJoules, 59.75) &&
        near(initial->gravitationalEnergyJoules + steep.dissipatedEnergyJoules,
            final->gravitationalEnergyJoules + settled->dissipatedEnergyJoules),
        "friction work from the integrated height difference closes the independently measured energy balance");

    const auto reversed = relaxGranularSlope(geometry, material, {2.0, 18.0, 2.0});
    const auto repeated = settled ? relaxGranularSlope(geometry, material, *settled) : std::nullopt;
    const auto emptyReceiver = relaxGranularSlope(geometry, material, {20.0, 0.0, 0.0});
    check(reversed && near(reversed->leftMassKilograms, 7.5) && near(reversed->rightMassKilograms, 12.5) &&
        near(reversed->dissipatedEnergyJoules, 59.75) && repeated && settled &&
        repeated->leftMassKilograms == settled->leftMassKilograms && repeated->rightMassKilograms == settled->rightMassKilograms &&
        repeated->dissipatedEnergyJoules == settled->dissipatedEnergyJoules && emptyReceiver &&
        near(emptyReceiver->leftMassKilograms, 12.5) && near(emptyReceiver->rightMassKilograms, 7.5),
        "transfer is symmetric, accepts an empty receiver and remains still after settling");

    auto weightless = geometry;
    weightless.gravityMetersPerSecondSquared = 0.0;
    const auto noGravity = relaxGranularSlope(weightless, material, steep);
    const double invalid = std::numeric_limits<double>::quiet_NaN();
    check(noGravity && noGravity->leftMassKilograms == steep.leftMassKilograms &&
        !relaxGranularSlope(geometry, material, {invalid, 2.0, 0.0}) &&
        !relaxGranularSlope(geometry, {5.0, 0.4, 0.6}, steep) &&
        !measureGranularSlope(geometry, material, {-1.0, 1.0, 0.0}),
        "zero gravity preserves the pile and invalid state or threshold order is rejected");
    return failures;
}

} // namespace derivean::simulation::test
