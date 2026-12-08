#include "MixtureRadialCoolingTests.hpp"

#include "material/fn/BlackbodyRadiation.hpp"
#include "mixture-radial-cooling/constant/ReferenceSettledCooling.hpp"
#include "mixture-radial-cooling/fn/EvaluateMixtureRadialCooling.hpp"
#include "radial-cooling/fn/EvaluateRadialCooling.hpp"
#include "settling-enthalpy/constant/ReferenceCoupledSettling.hpp"
#include "settling-enthalpy/fn/EvaluateClosedSettlingSphere.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::simulation::test {

int runMixtureRadialCoolingTests() {
    using namespace mixtureRadialCooling;
    constexpr auto configuration = settlingEnthalpy::referenceCoupledSettling;
    constexpr double daySeconds = 86400.0;
    constexpr double conductivity = referenceMixtureConductivityWattsPerMeterKelvin;
    constexpr double emissivity = referenceMixtureEmissivity;
    int failures = 0;
    const auto expect = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Mixture radial cooling: %s\n", message);
        }
    };
    const auto relativeError = [](double actual, double expected) { return std::abs(actual / expected - 1.0); };
    const auto snapshot = settlingEnthalpy::evaluateClosedSettlingSphere(configuration, referenceSettlingSnapshotAgeSeconds);
    if (!snapshot) {
        expect(false, "the settled snapshot can be reconstructed");
        return failures;
    }
    const auto initial = evaluateMixtureRadialCooling(configuration, *snapshot, 0.0, conductivity, emissivity);
    const auto day = evaluateMixtureRadialCooling(configuration, *snapshot, daySeconds, conductivity, emissivity);
    const auto dark = evaluateMixtureRadialCooling(configuration, *snapshot, daySeconds, conductivity, 0.0);
    if (!initial || !day || !dark) {
        expect(false, "the cooling and insulated control converge");
        return failures;
    }
    const double dayFraction = day->radiatedEnergyJoules / snapshot->current.thermalEnthalpyJoules;
    expect(std::abs(initial->surfaceTemperatureKelvin - snapshot->shells.back().temperatureKelvin) < 1.0e-9 &&
        std::abs(initial->centerTemperatureKelvin - snapshot->shells.front().temperatureKelvin) < 1.0e-9 &&
        initial->radiatedEnergyJoules == 0.0 && initial->storedEnergyLossJoules == 0.0,
        "the remap starts at the snapshot temperatures with a fresh radiation ledger");
    expect(day->surfaceTemperatureKelvin < day->oneMeterTemperatureKelvin &&
        day->oneMeterTemperatureKelvin < initial->oneMeterTemperatureKelvin &&
        std::abs(day->tenMetersTemperatureKelvin - initial->tenMetersTemperatureKelvin) < 1.0e-3 &&
        std::abs(day->centerTemperatureKelvin - initial->centerTemperatureKelvin) < 1.0e-8 &&
        dayFraction > 0.0 && dayFraction < 1.0e-6,
        "a day of radiation cools the surface first and removes only a small fraction of body heat");
    expect(relativeError(day->dispersedMassKilograms, snapshot->current.dispersedMassKilograms) < 1.0e-13 &&
        relativeError(day->carrierMassKilograms, snapshot->current.carrierMassKilograms) < 1.0e-13 &&
        day->dispersedMassKilograms == initial->dispersedMassKilograms && day->carrierMassKilograms == initial->carrierMassKilograms,
        "subdivision and cooling both conserve constituent masses");
    const double radius = configuration.sphere.radiusMeters;
    const double area = 4.0 * std::numbers::pi * radius * radius;
    const double expectedPower = area * material::computeRadiativeHeatFluxWattsPerSquareMeter(emissivity, day->surfaceTemperatureKelvin, 0.0);
    expect(relativeError(day->storedEnergyLossJoules, day->radiatedEnergyJoules) < 1.0e-8 &&
        relativeError(day->radiatedPowerWatts, expectedPower) < 1.0e-13 && dark->radiatedEnergyJoules == 0.0 &&
        std::abs(dark->storedEnergyLossJoules) < 1.0e-8 * day->radiatedEnergyJoules,
        "conductive transfer cancels internally and radiation accounts independently for the lost enthalpy");

    for (double age : {daySeconds, 100.0 * daySeconds}) {
        const auto standard = evaluateMixtureRadialCooling(configuration, *snapshot, age, conductivity, emissivity);
        const auto refined = evaluateMixtureRadialCooling(configuration, *snapshot, age, conductivity, emissivity, 32U);
        expect(standard && refined && relativeError(standard->radiatedEnergyJoules, refined->radiatedEnergyJoules) < 0.004 &&
            relativeError(standard->surfaceTemperatureKelvin, refined->surfaceTemperatureKelvin) < 0.004 &&
            relativeError(standard->oneMeterTemperatureKelvin, refined->oneMeterTemperatureKelvin) < 0.004 &&
            relativeError(standard->tenMetersTemperatureKelvin, refined->tenMetersTemperatureKelvin) < 0.004,
            "refining the cooling mesh and steps preserves temperatures and cumulative radiation");
    }

    auto silicateConfiguration = configuration;
    silicateConfiguration.sphere.dispersedVolumeFraction = 0.0;
    const auto silicateSnapshot = settlingEnthalpy::evaluateClosedSettlingSphere(silicateConfiguration, 0.0);
    auto silicateSphere = thermalSphere::referenceThermalSphere;
    silicateSphere.initialTemperatureKelvin = configuration.initialOuterTemperatureKelvin;
    silicateSphere.convection.reset();
    const auto oldSilicate = radialCooling::evaluateRadialCooling(silicateSphere, daySeconds, 1.0);
    const auto newSilicate = silicateSnapshot ? evaluateMixtureRadialCooling(
        silicateConfiguration, *silicateSnapshot, daySeconds, conductivity, emissivity) : std::nullopt;
    expect(oldSilicate && newSilicate &&
        std::abs(oldSilicate->surface.temperatureKelvin - newSilicate->surfaceTemperatureKelvin) < 0.1 &&
        std::abs(oldSilicate->interior.sampledTemperatureKelvin - newSilicate->oneMeterTemperatureKelvin) < 0.1,
        "in the pure silicate limit the previous conductive solver gives the same surface profile");
    if (failures == 0) {
        std::printf("[PASS] Mixture cooling at one day: surface %.2f K, one meter %.2f K, ten meters %.2f K, radiated %.5e J\n",
            day->surfaceTemperatureKelvin, day->oneMeterTemperatureKelvin, day->tenMetersTemperatureKelvin, day->radiatedEnergyJoules);
    }
    return failures;
}

} // namespace derivean::simulation::test
