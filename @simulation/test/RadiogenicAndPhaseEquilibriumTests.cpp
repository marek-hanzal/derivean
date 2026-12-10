#include "interior/radiogenic/fn/ComputeRadiogenicHeating.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::simulation::test {
namespace {

void requireCondition(int& failureCount, bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++failureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

void verifyRadiogenicHeating(int& failureCount) {
    constexpr double secondsPerJulianYear = 365.25 * 86400.0;
    const interior::PlanetInteriorConfiguration interiorConfiguration{};

    const double powerYear0 = interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(interiorConfiguration, 0.0);
    const double powerPresent = interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(
        interiorConfiguration, interiorConfiguration.radiogenicReferenceAgeSeconds);
    const double earthSurfaceArea = 4.0 * std::numbers::pi * 6371000.0 * 6371000.0;
    const double bulkSilicateEarthMass =
        earthSurfaceArea *
        interiorConfiguration.mantleReferenceDensityKilogramsPerCubicMeter *
        interiorConfiguration.mantleEffectiveThermalThicknessMeters;
    const double powerYear0Terawatts = (powerYear0 * bulkSilicateEarthMass) * 1.0e-12;
    const double powerPresentTerawatts = (powerPresent * bulkSilicateEarthMass) * 1.0e-12;
    const double energyFirstHundredMillionYears = interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
        interiorConfiguration, 0.0, 100.0e6 * secondsPerJulianYear);
    const double energySecondHundredMillionYears = interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
        interiorConfiguration, 100.0e6 * secondsPerJulianYear, 100.0e6 * secondsPerJulianYear);
    const double energyFullTwoHundredMillionYears = interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
        interiorConfiguration, 0.0, 200.0e6 * secondsPerJulianYear);
    const double radiogenicSemigroupError =
        std::abs((energyFirstHundredMillionYears + energySecondHundredMillionYears) - energyFullTwoHundredMillionYears) /
        energyFullTwoHundredMillionYears;
    requireCondition(failureCount,
        powerYear0Terawatts > 90.0 && powerYear0Terawatts < 130.0 &&
            powerPresentTerawatts > 18.0 && powerPresentTerawatts < 24.0 &&
            radiogenicSemigroupError < 1.0e-14,
        "4-isotope BSE radiogenic power (~105 TW -> ~20.9 TW) and closed-form integral are semigroup-exact (< 1e-14)");
}

void verifyPhaseEquilibriumInvariants(int& failureCount) {
    const material::MaterialIdentifier moltenPeridotite =
        material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite);

    // 1. Exact invertible enthalpy <-> (T, solidFraction, phase) map for Peridotite (1400..2000 K, L_f = 400 kJ/kg).
    const double enthalpyEquivalent2250 = material::computeSpecificEnthalpyEquivalentKelvin(2250.0, moltenPeridotite);
    const double enthalpyEquivalent1700 = material::computeSpecificEnthalpyEquivalentKelvin(1700.0, moltenPeridotite);
    const double enthalpyEquivalent1200 = material::computeSpecificEnthalpyEquivalentKelvin(1200.0, moltenPeridotite);
    const auto equilibrium2250 = material::equilibratePhaseFromEnthalpy(enthalpyEquivalent2250, moltenPeridotite);
    const auto equilibrium1700 = material::equilibratePhaseFromEnthalpy(enthalpyEquivalent1700, moltenPeridotite);
    const auto equilibrium1200 = material::equilibratePhaseFromEnthalpy(enthalpyEquivalent1200, moltenPeridotite);

    requireCondition(failureCount,
        std::abs(equilibrium2250.temperatureKelvin - 2250.0) < 1.0e-9 && equilibrium2250.solidFraction == 0.0 &&
            equilibrium2250.effectiveMaterialIdentifier == moltenPeridotite && !equilibrium2250.isRheologicallyLocked &&
            std::abs(equilibrium1700.temperatureKelvin - 1700.0) < 1.0e-9 &&
            std::abs(equilibrium1700.solidFraction - 0.5) < 1.0e-9 && !equilibrium1700.isRheologicallyLocked &&
            std::abs(equilibrium1200.temperatureKelvin - 1200.0) < 1.0e-9 && equilibrium1200.solidFraction == 1.0 &&
            equilibrium1200.effectiveMaterialIdentifier == material::MaterialIdentifier::Peridotite &&
            equilibrium1200.isRheologicallyLocked,
        "Slice 2 (#77): Peridotite enthalpy map transitions cleanly across molten -> mush -> solid Peridotite lithology");

    // 2. Water isothermal freezing plateau at 273.15 K with distinct solid Ice Ih c_p (2097 J/(kg*K),
    //    Feistel & Wagner 2006) vs liquid Water c_p (4182 J/(kg*K), Wagner & Pruss 2002) and shared L_f = 333,500 J/kg.
    const auto waterProperties = material::getMaterialProperties(material::MaterialIdentifier::Water);
    const auto iceProperties = material::getMaterialProperties(material::MaterialIdentifier::Ice);
    const double waterLiquidEnthalpy = material::computeSpecificEnthalpyEquivalentKelvin(280.0, material::MaterialIdentifier::Water);
    const double waterLiquidHigherEnthalpy =
        material::computeSpecificEnthalpyEquivalentKelvin(290.0, material::MaterialIdentifier::Water);
    const double waterSolidusEnthalpy = material::computeSolidusSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Water);
    const double waterLiquidusEnthalpy = material::computeLiquidusSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Water);
    const double waterSlushEnthalpy = 0.5 * (waterSolidusEnthalpy + waterLiquidusEnthalpy);
    const double iceEnthalpy260 = material::computeSpecificEnthalpyEquivalentKelvin(260.0, material::MaterialIdentifier::Ice);
    const double iceEnthalpy250 = material::computeSpecificEnthalpyEquivalentKelvin(250.0, material::MaterialIdentifier::Ice);
    const auto waterLiquidEquilibrium =
        material::equilibratePhaseFromEnthalpy(waterLiquidEnthalpy, material::MaterialIdentifier::Water);
    const auto waterSlushEquilibrium =
        material::equilibratePhaseFromEnthalpy(waterSlushEnthalpy, material::MaterialIdentifier::Water);
    const auto iceEquilibrium =
        material::equilibratePhaseFromEnthalpy(iceEnthalpy260, material::MaterialIdentifier::Ice);
    const double impliedWaterSpecificHeat =
        waterProperties.specificHeatCapacityJoulesPerKilogramKelvin * (waterLiquidHigherEnthalpy - waterLiquidEnthalpy) / 10.0;
    const double impliedIceSpecificHeat =
        waterProperties.specificHeatCapacityJoulesPerKilogramKelvin * (iceEnthalpy260 - iceEnthalpy250) / 10.0;
    const double impliedLatentHeat =
        waterProperties.specificHeatCapacityJoulesPerKilogramKelvin * (waterLiquidusEnthalpy - waterSolidusEnthalpy);
    requireCondition(failureCount,
        std::abs(waterLiquidEquilibrium.temperatureKelvin - 280.0) < 1.0e-9 &&
            waterLiquidEquilibrium.effectiveMaterialIdentifier == material::MaterialIdentifier::Water &&
            std::abs(waterSlushEquilibrium.temperatureKelvin - 273.15) < 1.0e-9 &&
            std::abs(waterSlushEquilibrium.solidFraction - 0.5) < 1.0e-9 &&
            std::abs(iceEquilibrium.temperatureKelvin - 260.0) < 1.0e-9 && iceEquilibrium.solidFraction == 1.0 &&
            iceEquilibrium.effectiveMaterialIdentifier == material::MaterialIdentifier::Ice &&
            iceEquilibrium.isRheologicallyLocked &&
            std::abs(impliedWaterSpecificHeat - waterProperties.specificHeatCapacityJoulesPerKilogramKelvin) < 1.0e-9 &&
            std::abs(impliedIceSpecificHeat - iceProperties.specificHeatCapacityJoulesPerKilogramKelvin) < 1.0e-9 &&
            std::abs(impliedLatentHeat - 333500.0) < 1.0e-6,
        "Slice 2 (#77, #118): H2O piecewise enthalpy preserves Ice Ih c_p=2097, liquid Water c_p=4182, and L_f=333,500 J/kg");
}

} // namespace

int runRadiogenicAndPhaseEquilibriumTests() {
    int failureCount = 0;
    verifyRadiogenicHeating(failureCount);
    verifyPhaseEquilibriumInvariants(failureCount);
    return failureCount;
}

} // namespace derivean::simulation::test
