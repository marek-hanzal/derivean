#include "SettlingInterfaceCoolingTests.hpp"

#include "material-enthalpy/fn/ComputeMaterialEnthalpy.hpp"
#include "phase-mobility/fn/ComputeMobileSettlingFlow.hpp"
#include "radial-segregation/fn/ComputeRadialSettlingFace.hpp"
#include "settling-enthalpy/fn/ComputeSettlingTransfer.hpp"
#include "settling-interface/constant/ReferenceSettlingInterfaceCooling.hpp"
#include "settling-interface/fn/EvaluateSettlingInterfaceCooling.hpp"

#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::simulation::test {

int runSettlingInterfaceCoolingTests() {
    using namespace settlingInterface;
    using namespace phaseMobility;
    const auto& configuration = referenceInterfaceMixture;
    const auto& material = configuration.sphere.material;
    constexpr double conductivity = referenceInterfaceConductivityWattsPerMeterKelvin;
    constexpr double emissivity = referenceInterfaceEmissivity;
    int failures = 0;
    const auto expect = [&](bool passed, const char* message) {
        if (!passed) {
            ++failures;
            std::fprintf(stderr, "Settling with cooling: %s\n", message);
        }
    };
    constexpr double fixtureRadius = 5000.0;
    constexpr double enclosedMass = 1.0e15;
    const MobileVolumes outerLiquid{0.25, 0.75};
    const MobileVolumes innerLiquid{0.5, 0.5};
    const auto full = radialSegregation::computeRadialSettlingFace(material, fixtureRadius, enclosedMass, 0.25, 0.5);
    const auto mobile = computeMobileSettlingFlow(material, fixtureRadius, enclosedMass, outerLiquid, innerLiquid);
    const auto partiallyMolten = computeMobileSettlingFlow(material, fixtureRadius, enclosedMass, {0.125, 0.375}, innerLiquid);
    const auto frozen = computeMobileSettlingFlow(material, fixtureRadius, enclosedMass, {}, innerLiquid);
    expect(mobile.inwardRateCubicMetersPerSecond == full.inwardRateCubicMetersPerSecond &&
        partiallyMolten.inwardRateCubicMetersPerSecond == 0.5 * full.inwardRateCubicMetersPerSecond &&
        frozen.inwardRateCubicMetersPerSecond == 0.0 &&
        computeMobileSettlingFlow(material, fixtureRadius, enclosedMass, {0.0, 0.75}, innerLiquid).inwardRateCubicMetersPerSecond == 0.0,
        "an all-liquid face uses the shared law, with transport area and mobile donors limiting partial melt");
    const MobileVolumes partiallyMoltenOuter{0.125, 0.25};
    const MobileVolumes partiallyMoltenInner{0.25, 0.125};
    expect(limitMobileTransferCubicMeters(20.0, partiallyMoltenOuter, partiallyMoltenInner, 4.0, 10.0) == 0.5 &&
        limitMobileTransferCubicMeters(-20.0, partiallyMoltenOuter, partiallyMoltenInner, 4.0, 10.0) == -1.0,
        "either direction can transfer at most the available liquid from the two actual donors");

    const double fusionTemperature = configuration.dispersedEnthalpy.fusion.liquidusKelvin;
    const settlingEnthalpy::SettlingThermalShell outer{0.25, 0.0, 0.0, {fusionTemperature, 0.20}};
    const settlingEnthalpy::SettlingThermalShell inner{0.25, 0.0, 0.0, {fusionTemperature, 0.80}};
    const auto specificLiquidEnthalpy = [&](const materialEnthalpy::MaterialEnthalpyProperties& properties) {
        return materialEnthalpy::computeMaterialSensibleEnthalpyJoulesPerKilogram(
            properties, fusionTemperature, configuration.referenceTemperatureKelvin) + properties.fusion.fusionEnthalpyJoulesPerKilogram;
    };
    const double expectedTransfer = material.dispersedDensityKilogramsPerCubicMeter * specificLiquidEnthalpy(configuration.dispersedEnthalpy)
        - material.carrierDensityKilogramsPerCubicMeter * specificLiquidEnthalpy(configuration.carrierEnthalpy);
    const double transfer = settlingEnthalpy::computeCounterflowEnthalpyJoules(configuration, 1.0, inner.equilibrium, outer.equilibrium);
    expect(std::abs(transfer / expectedTransfer - 1.0) < 1.0e-14, "transport carries liquid enthalpy through mixed-phase cells");

    const auto initial = evaluateSettlingInterfaceCooling(configuration, 0.0, conductivity, emissivity);
    const auto flowing = evaluateSettlingInterfaceCooling(configuration, 2.0, conductivity, emissivity);
    const auto blocked = evaluateSettlingInterfaceCooling(configuration, 3.0, conductivity, emissivity);
    const auto later = evaluateSettlingInterfaceCooling(configuration, 10.0, conductivity, emissivity);
    const auto insulated = evaluateSettlingInterfaceCooling(configuration, 3.0, conductivity, 0.0);
    const auto refined = evaluateSettlingInterfaceCooling(configuration, 3.0, conductivity, emissivity, 64U);
    if (!initial || !flowing || !blocked || !later || !insulated || !refined) {
        expect(false, "radiating and insulated controls both finish");
        return failures;
    }
    const double radius = configuration.sphere.radiusMeters;
    const double area = 4.0 * std::numbers::pi * radius * radius;
    const double trappedMass = blocked->outer.dispersedMassKilograms / area;
    expect(initial->outer.dispersedMeltFraction > 0.999 &&
        flowing->outer.dispersedMeltFraction > 0.0 && flowing->outer.dispersedMeltFraction < 1.0 &&
        flowing->currentInwardFlowKilogramsPerSquareMeterSecond > 0.0 &&
        flowing->currentInwardFlowKilogramsPerSquareMeterSecond < initial->currentInwardFlowKilogramsPerSquareMeterSecond &&
        blocked->outer.dispersedMeltFraction == 0.0 && blocked->inner.dispersedMeltFraction > 0.0 &&
        blocked->currentInwardFlowKilogramsPerSquareMeterSecond == 0.0 && trappedMass > 1.0 &&
        later->displacedMassKilogramsPerSquareMeter == blocked->displacedMassKilogramsPerSquareMeter &&
        later->emittedJoulesPerSquareMeter > blocked->emittedJoulesPerSquareMeter,
        "radiative freezing arrests flow while the donor still contains iron and cooling continues");
    expect(insulated->emittedJoulesPerSquareMeter == 0.0 && insulated->outer.dispersedMeltFraction > 0.999 &&
        insulated->currentInwardFlowKilogramsPerSquareMeterSecond > 0.0 &&
        insulated->displacedMassKilogramsPerSquareMeter > blocked->displacedMassKilogramsPerSquareMeter,
        "the insulated control at the same age still transports iron");
    for (const auto* state : {&*flowing, &*blocked, &*later, &*insulated, &*refined}) {
        const double independentlyMeasuredRelease = -state->bindingEnergyChangeJoulesPerSquareMeter;
        const double heatAndRadiation = state->materialEnthalpyChangeJoulesPerSquareMeter + state->emittedJoulesPerSquareMeter;
        expect(std::abs(state->totalDispersedMassKilogramsPerSquareMeter / initial->totalDispersedMassKilogramsPerSquareMeter - 1.0) < 1.0e-13 &&
            std::abs(state->totalCarrierMassKilogramsPerSquareMeter / initial->totalCarrierMassKilogramsPerSquareMeter - 1.0) < 1.0e-13 &&
            std::abs(state->localGravitationalHeatJoulesPerSquareMeter / independentlyMeasuredRelease - 1.0) < 1.0e-5 &&
            std::abs(heatAndRadiation / state->localGravitationalHeatJoulesPerSquareMeter - 1.0) < 1.0e-5,
            "both mass totals, the independent binding-energy change and the thermal budget close");
    }
    expect(refined->outer.dispersedMeltFraction == 0.0 &&
        std::abs(refined->outer.dispersedMassKilograms / area / trappedMass - 1.0) < 0.01,
        "doubling temporal resolution preserves the frozen donor and its remaining mass within one percent");
    if (failures == 0) {
        std::printf("[PASS] Interface freezes with %.3f kg/m² iron remaining while the insulated flow is %.3f kg/(m² s)\n",
            trappedMass, insulated->currentInwardFlowKilogramsPerSquareMeterSecond);
    }
    return failures;
}

} // namespace derivean::simulation::test
