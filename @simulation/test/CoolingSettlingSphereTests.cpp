#include "CoolingSettlingSphereTests.hpp"

#include "cooling-settling-sphere/constant/ReferenceCoolingSettlingSphere.hpp"
#include "cooling-settling-sphere/fn/EvaluateCoolingSettlingSphere.hpp"
#include "cooling-settling-sphere/fn/MeasureCoolingSettlingSphere.hpp"
#include "droplet-settling/fn/ComputeSettlingFlux.hpp"
#include "droplet-settling/fn/ComputeSettlingLaw.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::simulation::test {

namespace {

bool verifiesConnectedSolidLayer() {
    using namespace coolingSettlingSphere;
    constexpr double shellWidthMeters = 1.0;
    constexpr double radiusMeters = 3.0 * shellWidthMeters;
    constexpr double surfaceArea = 4.0 * std::numbers::pi * radiusMeters * radiusMeters;
    auto configuration = referenceCoolingSettlingMixture;
    configuration.sphere.radiusMeters = radiusMeters;
    const double solidusKelvin = configuration.carrierEnthalpy.fusion.solidusKelvin;
    const double coldKelvin = solidusKelvin - 100.0;
    const double hotKelvin = solidusKelvin + 100.0;
    std::array<mixtureRadialCooling::MixtureCoolingShell, 3> shells{};
    std::array<CoupledSphereFace, shells.size() + 1> faces{};
    faces.front().radiusMeters = radiusMeters;
    for (std::size_t index = 0; index < shells.size(); ++index) {
        auto& shell = shells[index];
        shell.midpointDepthMeters = (static_cast<double>(index) + 0.5) * shellWidthMeters;
        shell.inwardBoundaryDepthMeters = (static_cast<double>(index) + 1.0) * shellWidthMeters;
        const double outerRadius = faces[index].radiusMeters;
        const double innerRadius = radiusMeters - shell.inwardBoundaryDepthMeters;
        faces[index + 1].radiusMeters = innerRadius;
        shell.volumePerSquareMeter = (outerRadius * outerRadius * outerRadius - innerRadius * innerRadius * innerRadius) /
            (3.0 * radiusMeters * radiusMeters);
        shell.constituentsPerSquareMeter = {{
            {200.0, configuration.dispersedEnthalpy},
            {300.0, configuration.carrierEnthalpy},
        }};
        shell.equilibrium = {coldKelvin, 0.0};
    }

    const auto measuredDepth = [&](double surfaceTemperatureKelvin) {
        return readCoolingSettlingSphere(configuration, surfaceArea, surfaceTemperatureKelvin, 0.0, 0.0, 0.0,
            shells, faces).solidCarrierLayerDepthMeters;
    };
    const bool fullAndHot = measuredDepth(coldKelvin) == radiusMeters && measuredDepth(hotKelvin) == 0.0;
    shells[1].equilibrium.temperatureKelvin = hotKelvin;
    const bool continuousCrossing = measuredDepth(coldKelvin) == shellWidthMeters;
    shells[1].equilibrium.temperatureKelvin = coldKelvin;
    shells[1].constituentsPerSquareMeter[1].massKilograms = 0.0;
    const bool carrierGap = measuredDepth(coldKelvin) == shellWidthMeters;
    shells[1].constituentsPerSquareMeter[1].massKilograms = 300.0;
    shells.front().constituentsPerSquareMeter[1].massKilograms = 0.0;
    const bool bareSurface = measuredDepth(coldKelvin) == 0.0;
    shells.front().constituentsPerSquareMeter[1].massKilograms = 300.0;

    configuration.carrierEnthalpy.fusion.liquidusKelvin = solidusKelvin;
    shells[1].equilibrium = {std::nextafter(solidusKelvin, hotKelvin), 1.0};
    const bool fullyMolten = measuredDepth(coldKelvin) == shellWidthMeters;
    const bool invalidSurface = measuredDepth(std::numeric_limits<double>::quiet_NaN()) == 0.0;
    shells[1].equilibrium = {solidusKelvin, 0.0};
    const bool solidAtMeltingPoint = measuredDepth(coldKelvin) == radiusMeters;
    shells[1].equilibrium.isothermalMeltFraction = 0.1;
    const bool partlyMolten = measuredDepth(coldKelvin) == shellWidthMeters;
    shells[1].equilibrium.isothermalMeltFraction = 0.9;
    const bool mostlyMolten = measuredDepth(coldKelvin) == shellWidthMeters;
    shells.front().equilibrium = {solidusKelvin, 0.1};
    const bool meltingSurface = measuredDepth(coldKelvin) == 0.0;
    return fullAndHot && continuousCrossing && carrierGap && bareSurface &&
        solidAtMeltingPoint && partlyMolten && mostlyMolten && fullyMolten && invalidSurface && meltingSurface;
}

} // namespace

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
    expect(verifiesConnectedSolidLayer(),
        "connected thickness stops at a carrier gap or a shell with isothermal melt");
    const auto initial = evaluateCoolingSettlingSphere(configuration, 0.0, conductivity, emissivity);
    const auto second = evaluateCoolingSettlingSphere(configuration, 1.0, conductivity, emissivity);
    const auto tenSeconds = evaluateCoolingSettlingSphere(configuration, 10.0, conductivity, emissivity);
    constexpr double insulatedSeconds = 1.0;
    const auto dark = evaluateCoolingSettlingSphere(configuration, insulatedSeconds, conductivity, 0.0);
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
    const auto& material = configuration.sphere.material;
    const double dispersedDensity = material.dispersedDensityKilogramsPerCubicMeter;
    const double carrierDensity = material.carrierDensityKilogramsPerCubicMeter;
    const double gravityBound = (4.0 * std::numbers::pi / 3.0) *
        gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
        std::max(dispersedDensity, carrierDensity) * radius;
    const auto fastestSettling = dropletSettling::computeSettlingLaw(material, gravityBound);
    const double peakConcentration = 1.0 / (1.0 + fastestSettling.hindranceExponent);
    const double settlingFluxBound = std::abs(dropletSettling::computeInwardSettlingFluxMetersPerSecond(
        peakConcentration, peakConcentration, fastestSettling));
    const double minimumVolumetricSensibleCapacity = std::min(
        dispersedDensity * configuration.dispersedEnthalpy.liquidSpecificHeatJoulesPerKilogramKelvin,
        carrierDensity * std::min(configuration.carrierEnthalpy.solidSpecificHeatJoulesPerKilogramKelvin,
            configuration.carrierEnthalpy.liquidSpecificHeatJoulesPerKilogramKelvin));
    // The local work integrates gravity times transported excess mass over depth.
    // The outer face area times shell width is at most three times the shell volume.
    const double maximumGravitationalWarming = 3.0 * std::abs(dispersedDensity - carrierDensity) * gravityBound *
        settlingFluxBound * insulatedSeconds / minimumVolumetricSensibleCapacity;
    const double roundoffKelvin = 32.0 * std::numeric_limits<double>::epsilon() * initial->surfaceTemperatureKelvin;
    const auto temperatureWithinWorkBound = [&](double temperatureKelvin) {
        const double warming = temperatureKelvin - initial->surfaceTemperatureKelvin;
        return warming >= -roundoffKelvin && warming <= maximumGravitationalWarming + roundoffKelvin;
    };
    expect(temperatureWithinWorkBound(dark->surfaceTemperatureKelvin) &&
        std::ranges::all_of(dark->shells, [&](const CoupledSphereShellReading& shell) {
            return temperatureWithinWorkBound(shell.temperatureKelvin) &&
                shell.dispersedMeltFraction >= 1.0 - 32.0 * std::numeric_limits<double>::epsilon();
        }),
        "every layer of the insulated sphere keeps the iron molten and warms within the settling-work bound");
    expect(tenSeconds->emittedJoules > second->emittedJoules &&
        tenSeconds->surfaceTemperatureKelvin < second->surfaceTemperatureKelvin && dark->emittedJoules == 0.0,
        "radiative energy keeps accumulating in the regulated experiment");
    // The independent binding-energy change subtracts body energies much larger than the released work.
    for (const auto* state : {&*second, &*tenSeconds, &*dark, &*refined}) {
        const double heatAndRadiation = state->enthalpyChangeJoules + state->emittedJoules;
        expect(std::abs(state->dispersedMassKilograms / initial->dispersedMassKilograms - 1.0) < 1.0e-13 &&
            std::abs(state->carrierMassKilograms / initial->carrierMassKilograms - 1.0) < 1.0e-13 &&
            std::abs(state->depositedHeatJoules / -state->bindingEnergyChangeJoules - 1.0) < 5.0e-5 &&
            std::abs(heatAndRadiation / state->depositedHeatJoules - 1.0) < 1.0e-9,
            "both constituent masses and independently measured binding and thermal budgets balance");
    }
    const auto beforeLayer = evaluateCoolingSettlingSphere(configuration, 60.0, conductivity, emissivity);
    const auto firstLayer = evaluateCoolingSettlingSphere(configuration, 120.0, conductivity, emissivity);
    const auto refinedLayer = evaluateCoolingSettlingSphere(configuration, 120.0, conductivity, emissivity, 32U);
    const auto grownLayer = evaluateCoolingSettlingSphere(configuration, 600.0, conductivity, emissivity);
    expect(beforeLayer && firstLayer && refinedLayer && grownLayer && beforeLayer->solidCarrierLayerDepthMeters == 0.0 &&
        firstLayer->surfaceTemperatureKelvin < configuration.carrierEnthalpy.fusion.solidusKelvin &&
        firstLayer->solidCarrierLayerDepthMeters > 0.001 && firstLayer->solidCarrierLayerDepthMeters < 0.003 &&
        grownLayer->solidCarrierLayerDepthMeters > 0.01 && grownLayer->solidCarrierLayerDepthMeters < 0.02 &&
        std::abs(refinedLayer->solidCarrierLayerDepthMeters / firstLayer->solidCarrierLayerDepthMeters - 1.0) < 0.01,
        "a shallow solid carrier layer first appears after one minute and grows with stable mesh refinement");
    expect(grownLayer && std::abs(grownLayer->dispersedMassKilograms / initial->dispersedMassKilograms - 1.0) < 1.0e-12 &&
        std::abs(grownLayer->carrierMassKilograms / initial->carrierMassKilograms - 1.0) < 1.0e-12 &&
        std::abs((grownLayer->enthalpyChangeJoules + grownLayer->emittedJoules + grownLayer->bindingEnergyChangeJoules) /
            grownLayer->depositedHeatJoules) < 1.0e-5,
        "the ten-minute run maintains constituent mass and independently measured energy balance");
    const auto convecting = evaluateCoolingSettlingSphere(configuration, 600.0, conductivity, emissivity, 16U, {}, referenceCoupledConvection);
    if (convecting && grownLayer) {
        expect(convecting->convection.peakOutwardFluxWattsPerSquareMeter > 0.0 &&
            convecting->convection.peakFluxDepthMeters > convecting->solidCarrierLayerDepthMeters &&
            grownLayer->convection.peakOutwardFluxWattsPerSquareMeter == 0.0,
            "only the convecting mixture carries convective heat below the solid surface");
        expect(std::abs(convecting->dispersedMassKilograms / initial->dispersedMassKilograms - 1.0) < 1.0e-12 &&
            std::abs(convecting->carrierMassKilograms / initial->carrierMassKilograms - 1.0) < 1.0e-12 &&
            std::abs((convecting->enthalpyChangeJoules + convecting->emittedJoules + convecting->bindingEnergyChangeJoules) /
                std::max(convecting->emittedJoules, convecting->depositedHeatJoules)) < 1.0e-6,
            "adding a convective face flux conserves both species and the radiative and binding energy ledger");
    } else {
        expect(false, "both branches reach ten minutes");
    }
    std::stop_source cancelled;
    cancelled.request_stop();
    expect(!evaluateCoolingSettlingSphere(configuration, 3600.0, conductivity, emissivity, 16U, cancelled.get_token()),
        "a superseded time request can leave the numerical loop without publishing a partial state");
    if (failures == 0) {
        std::printf("[PASS] Whole sphere at 1 s: %.2f K at surface, near-surface iron frozen, deep iron flux %.3f kg/(m² s)\n",
            second->surfaceTemperatureKelvin, deep.inwardDispersedFluxKilogramsPerSquareMeterSecond);
    }
    return failures;
}

} // namespace derivean::simulation::test
