#include "CoolingSettlingSphereTests.hpp"

#include "cooling-settling-sphere/constant/ReferenceCoolingSettlingSphere.hpp"
#include "cooling-settling-sphere/fn/EvaluateCoolingSettlingSphere.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

int runCoolingSettlingSphereTests() {
    using namespace coolingSettlingSphere;
    constexpr auto configuration = referenceCoolingSettlingMixture;
    constexpr double conductivity = referenceCoupledConductivityWattsPerMeterKelvin;
    constexpr double emissivity = referenceCoupledEmissivity;
    int failures = 0;
    const auto expect = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Cooling and settling sphere: %s\n", message);
        }
    };
    const auto initial = evaluateCoolingSettlingSphere(configuration, 0.0, conductivity, emissivity);
    const auto second = evaluateCoolingSettlingSphere(configuration, 1.0, conductivity, emissivity);
    const auto tenSeconds = evaluateCoolingSettlingSphere(configuration, 10.0, conductivity, emissivity);
    const auto dark = evaluateCoolingSettlingSphere(configuration, 1.0, conductivity, 0.0);
    const auto refined = evaluateCoolingSettlingSphere(configuration, 1.0, conductivity, emissivity, 32U);
    if (!initial || !second || !tenSeconds || !dark || !refined) {
        expect(false, "both radiation conditions and both meshes reach their targets");
        return failures;
    }
    const auto sample = [](const CoupledSphereState& state, double depth) -> const CoupledSphereShellReading& {
        return *std::ranges::lower_bound(state.shells, depth, {}, &CoupledSphereShellReading::innerDepthMeters);
    };
    const double radius = configuration.sphere.radiusMeters;
    expect(initial->shells.front().outerDepthMeters == 0.0 && initial->shells.back().innerDepthMeters == radius &&
        initial->shells.back().inwardDispersedFluxKilogramsPerSquareMeterSecond == 0.0,
        "the shared mesh runs through the whole sphere with no flux through the center");
    const auto& cold = sample(*second, 0.001);
    const auto& coldFine = sample(*refined, 0.001);
    const auto& insulated = sample(*dark, 0.001);
    const auto& deep = sample(*second, 1000.0);
    expect(initial->surfaceTemperatureKelvin == configuration.initialOuterTemperatureKelvin &&
        sample(*initial, 0.001).dispersedMeltFraction > 0.999 &&
        cold.dispersedMeltFraction == 0.0 && cold.dispersedVolumeFraction > 0.0 &&
        cold.inwardDispersedFluxKilogramsPerSquareMeterSecond == 0.0 && insulated.dispersedMeltFraction > 0.999 &&
        deep.dispersedMeltFraction > 0.999 && deep.inwardDispersedFluxKilogramsPerSquareMeterSecond > 4.0,
        "surface iron freezes while a deep face remains liquid and transports iron");
    expect(coldFine.dispersedMeltFraction == 0.0 && coldFine.inwardDispersedFluxKilogramsPerSquareMeterSecond == 0.0 &&
        std::abs(second->surfaceTemperatureKelvin - refined->surfaceTemperatureKelvin) < 1.0 &&
        std::abs(second->emittedJoules / refined->emittedJoules - 1.0) < 0.005 &&
        std::abs(deep.inwardDispersedFluxKilogramsPerSquareMeterSecond /
            sample(*refined, 1000.0).inwardDispersedFluxKilogramsPerSquareMeterSecond - 1.0) < 0.001,
        "refinement preserves surface cooling, shallow arrest and deep flow");
    expect(std::abs(dark->surfaceTemperatureKelvin - initial->surfaceTemperatureKelvin) < 1.0e-3,
        "an insulated sphere near its initially uniform surface warms only on the scale of local settling work");
    expect(tenSeconds->emittedJoules > second->emittedJoules &&
        tenSeconds->surfaceTemperatureKelvin < second->surfaceTemperatureKelvin && dark->emittedJoules == 0.0,
        "radiative energy keeps accumulating in the regulated experiment");
    for (const auto* state : {&*second, &*tenSeconds, &*dark, &*refined}) {
        const double heatAndRadiation = state->enthalpyChangeJoules + state->emittedJoules;
        expect(std::abs(state->dispersedMassKilograms / initial->dispersedMassKilograms - 1.0) < 1.0e-13 &&
            std::abs(state->carrierMassKilograms / initial->carrierMassKilograms - 1.0) < 1.0e-13 &&
            std::abs(state->depositedHeatJoules / -state->bindingEnergyChangeJoules - 1.0) < 5.0e-5 &&
            std::abs(heatAndRadiation / state->depositedHeatJoules - 1.0) < 1.0e-9,
            "both constituent masses and independently measured binding and thermal budgets balance");
    }
    if (failures == 0) {
        std::printf("[PASS] Whole sphere at 1 s: %.2f K at surface, near-surface iron frozen, deep iron flux %.3f kg/(m² s)\n",
            second->surfaceTemperatureKelvin, deep.inwardDispersedFluxKilogramsPerSquareMeterSecond);
    }
    return failures;
}

} // namespace derivean::simulation::test
