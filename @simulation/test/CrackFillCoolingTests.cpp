#include "crack-fill-cooling/fn/EvaluateCrackFillCooling.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

using crackFillCooling::CrackFillFace;
using crackFillCooling::evaluateCrackFillCooling;

constexpr std::array faces{CrackFillFace{1.0, 900.0}, CrackFillFace{3.0, 800.0}};
constexpr conductiveLayerColumn::ConductiveColumnProperties properties{
    .material = {.phase = {1000.0, 1100.0, 100000.0}, .specificHeatCapacityJoulesPerKilogramKelvin = 1000.0},
    .conductivityWattsPerMeterKelvin = 2.0,
    .densityKilogramsPerCubicMeter = 1000.0,
};
constexpr double apertureMeters = 0.02;

[[nodiscard]] bool near(double first, double second, double tolerance = 1.0e-10) {
    return std::abs(first - second) < tolerance;
}

[[nodiscard]] bool areaRequiresSupplyAndFreezing() {
    const auto hot = evaluateCrackFillCooling(faces, apertureMeters, 20.0, 0.0, properties);
    const auto partFrozen = evaluateCrackFillCooling(faces, apertureMeters, 20.0, 50.0, properties);
    const auto cooled = evaluateCrackFillCooling(faces, apertureMeters, 20.0, 100.0, properties);
    const auto extraFeed = evaluateCrackFillCooling(faces, apertureMeters, 100.0, 100.0, properties);
    if (!hot || !partFrozen || !cooled || !extraFeed) return false;
    // The colder face freezes at 100 ln(3/2) s and the warmer face at 100 ln(2) s.
    // Capacity is 80 kg and a quarter feed connects a quarter of each face once frozen.
    return near(hot->liquidMassKilograms, 20.0) && hot->bondedAreasSquareMeters[0] == 0.0 &&
        hot->bondedAreasSquareMeters[1] == 0.0 && near(partFrozen->lastFreezeSeconds, 100.0 * std::log(2.0)) &&
        partFrozen->bondedAreasSquareMeters[0] == 0.0 && near(partFrozen->bondedAreasSquareMeters[1], 0.75) &&
        near(cooled->bondedAreasSquareMeters[0], 0.25) && near(cooled->bondedAreasSquareMeters[1], 0.75) &&
        cooled->liquidMassKilograms == 0.0 && near(cooled->solidMassKilograms, 20.0) &&
        near(extraFeed->bondedAreasSquareMeters[0], 1.0) && near(extraFeed->solidMassKilograms, 80.0) &&
        near(extraFeed->feedRemainingKilograms, 20.0);
}

[[nodiscard]] bool accountsForLatentHeatAndUnplacedFeed() {
    const auto result = evaluateCrackFillCooling(faces, apertureMeters, 100.0, 50.0, properties);
    if (!result) return false;
    // One 20 kg plug is still mushy, one 60 kg plug has cooled below the solidus.
    const double warmTemperature = 900.0 + 200.0 * std::exp(-0.5);
    const double coldTemperature = 800.0 + 200.0 * std::exp(-(50.0 - 100.0 * std::log(1.5)) / 50.0);
    const double expectedEnthalpy = 20.0 * 2000.0 * (warmTemperature - 1000.0) +
        60.0 * 1000.0 * (coldTemperature - 1000.0);
    constexpr double liquidEnthalpy = 200000.0;
    return near(result->solidMassKilograms + result->liquidMassKilograms + result->feedRemainingKilograms, 100.0) &&
        near(result->fillEnthalpyJoules, expectedEnthalpy, 1.0e-8) && result->heatToWallsJoules > 0.0 &&
        near(result->fillEnthalpyJoules + result->heatToWallsJoules + result->feedRemainingKilograms * liquidEnthalpy,
            100.0 * liquidEnthalpy, 1.0e-8);
}

} // namespace

int runCrackFillCoolingTests() {
    const bool area = areaRequiresSupplyAndFreezing();
    const bool accounting = accountsForLatentHeatAndUnplacedFeed();
    std::printf("[crack fill cooling] staged freezing and bonded area=%d, mass and latent heat=%d\n", area, accounting);
    return !(area && accounting);
}

} // namespace derivean::simulation::test
