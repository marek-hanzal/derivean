// First planetary melt edge acceptance suite, 270 lines. The controls share the edge geometry and phase history.
#include "post-impact-melt-transfer/fn/BuildPostImpactMeltTransferGeometry.hpp"
#include "post-impact-melt-transfer/fn/SamplePostImpactMeltTransfer.hpp"
#include "post-impact-melt-connection/fn/MeasurePostImpactMeltConnection.hpp"
#include "post-impact-melt-connection/fn/ComputePostImpactPressureLiquidEnthalpy.hpp"
#include "post-impact-cooling/constant/PostImpactThermalProperties.hpp"
#include "post-impact-cooling/fn/BuildPostImpactCoolingSetup.hpp"
#include "post-impact-melt-pressure/fn/MeasurePostImpactMeltPressure.hpp"
#include "mixture-radial-cooling/fn/EquilibrateCoolingShell.hpp"
#include "post-impact-planet/fn/EvaluatePostImpactPlanetCooling.hpp"
#include "post-impact-planet/fn/PostImpactPlanetGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {
namespace {

bool matches(double actual, double expected, double scale = 1.0) {
    return std::abs(actual - expected) <= 1e-12 * std::max(std::abs(expected), scale);
}

bool verifyBalance(const postImpact::PostImpactMeltTransferGeometry& geometry) {
    using postImpact::samplePostImpactMeltTransfer;
    const auto rest = samplePostImpactMeltTransfer(geometry, 0.0, 130.0);
    const auto released = samplePostImpactMeltTransfer(geometry, 1.0, 0.0);
    if (!rest || !released) return false;
    if (rest->surfaceOffsetsMeters != std::array{0.0, 0.0} || rest->pressureDropPascals != 0.0 ||
        rest->faceVelocityMetersPerSecond != 0.0 || rest->pressureImpulseNewtonSeconds != 0.0) return false;
    const auto quarter = samplePostImpactMeltTransfer(geometry, 1.0, released->periodSeconds / 4.0);
    const auto half = samplePostImpactMeltTransfer(geometry, 1.0, released->periodSeconds / 2.0);
    if (!quarter || !half) return false;

    const double firstArea = geometry.regionAreasSquareMeters[0];
    const double secondArea = geometry.regionAreasSquareMeters[1];
    const double reducedArea = firstArea * secondArea / (firstArea + secondArea);
    const double density = geometry.densityKilogramsPerCubicMeter;
    const double faceArea = geometry.referenceDepthMeters * geometry.edgeLengthMeters;
    const double effectiveMass = density * faceArea * geometry.centerDistanceMeters;
    const double initialEnergy = 0.5 * density * geometry.gravityMetersPerSecondSquared * reducedArea;
    const double expectedPeakVelocity = std::sqrt(2.0 * initialEnergy / effectiveMass);
    bool valid = matches(released->pressureDropPascals, density * geometry.gravityMetersPerSecondSquared) &&
        matches(released->surfaceOffsetsMeters[0] - released->surfaceOffsetsMeters[1], 1.0) &&
        matches(quarter->surfaceOffsetsMeters[0], 0.0) && matches(quarter->surfaceOffsetsMeters[1], 0.0) &&
        matches(quarter->faceVelocityMetersPerSecond, expectedPeakVelocity) &&
        matches(quarter->transferredMassKilograms, density * reducedArea) &&
        matches(half->surfaceOffsetsMeters[0], -released->surfaceOffsetsMeters[0]) &&
        matches(half->surfaceOffsetsMeters[1], -released->surfaceOffsetsMeters[1]) &&
        matches(half->transferredMassKilograms, 2.0 * density * reducedArea);
    for (double phase : {0.01, 0.125, 0.25, 0.375, 0.625, 0.875, 1.0, 8.0625}) {
        const auto elapsed = phase * released->periodSeconds;
        const auto motion = samplePostImpactMeltTransfer(geometry, 1.0, elapsed);
        const auto reversed = samplePostImpactMeltTransfer(geometry, -1.0, elapsed);
        if (!motion || !reversed) return false;
        const double totalMass = rest->liquidMassesKilograms[0] + rest->liquidMassesKilograms[1];
        const double totalEnthalpy = totalMass * geometry.specificEnthalpyJoulesPerKilogram;
        valid &= matches(motion->liquidMassesKilograms[0] + motion->liquidMassesKilograms[1], totalMass) &&
            matches(motion->liquidEnthalpiesJoules[0] + motion->liquidEnthalpiesJoules[1], totalEnthalpy) &&
            matches(motion->gravitationalEnergyJoules + motion->kineticEnergyJoules, initialEnergy) &&
            matches(motion->pressureImpulseNewtonSeconds, motion->faceMomentumKilogramMetersPerSecond,
                effectiveMass * expectedPeakVelocity) &&
            matches(motion->faceVelocityMetersPerSecond, -reversed->faceVelocityMetersPerSecond) &&
            matches(motion->transferredMassKilograms, -reversed->transferredMassKilograms, density * reducedArea);
    }
    return valid;
}

bool verifyPhasePassage() {
    using namespace postImpact;
    using mixtureRadialCooling::CompactMixtureCoolingShell;
    using mixtureRadialCooling::MixtureCoolingShell;
    std::array<MixtureCoolingShell, 6> geometry{};
    std::array<CompactMixtureCoolingShell, 6> first{};
    std::array<CompactMixtureCoolingShell, 6> second{};
    constexpr double liquid = 2300.0;
    constexpr double mush = 1800.0;
    for (std::size_t layer = 0; layer < geometry.size(); ++layer) {
        geometry[layer].inwardBoundaryDepthMeters = 10.0 * static_cast<double>(layer + 1);
        first[layer].equilibrium.temperatureKelvin = liquid;
        second[layer].equilibrium.temperatureKelvin = liquid;
    }
    geometry.back().constituentsPerSquareMeter[1].massKilograms = 1.0;
    first[0].equilibrium.temperatureKelvin = second[0].equilibrium.temperatureKelvin = 1000.0;
    second[1].equilibrium.temperatureKelvin = mush;
    second[3].equilibrium.temperatureKelvin = mush;
    const sphere::VoronoiSphereEdge edge{.firstCellIndex = 6, .secondCellIndex = 7,
        .edgeLengthMeters = 100.0, .centerDistanceMeters = 500.0};
    const auto interrupted = measurePostImpactMeltConnection(geometry, {first, second}, {}, {2.0, 3.0}, 9, edge, 1000.0);
    if (!interrupted.passage || interrupted.firstFullyLiquidDepthsMeters[0] != 10.0 ||
        interrupted.firstFullyLiquidDepthsMeters[1] != 20.0) return false;
    const auto& wet = *interrupted.passage;
    if (wet.shallowDepthMeters != 20.0 || wet.deepDepthMeters != 30.0 ||
        !matches(wet.crossSectionSquareMeters, 975.0) || !matches(wet.centerDistanceAtMidDepthMeters, 487.5)) return false;
    for (auto& layer : second) layer.equilibrium.temperatureKelvin = mush;
    second.back().equilibrium.temperatureKelvin = liquid;
    const auto blocked = measurePostImpactMeltConnection(geometry, {first, second}, {}, {2.0, 3.0}, 9, edge, 1000.0);
    return !blocked.passage && !blocked.firstFullyLiquidDepthsMeters[1];
}

bool verifyHydrostaticOverburden() {
    using namespace postImpact;
    const auto setup = buildPostImpactCoolingSetup(coolingSamplesPerDoubling, PostImpactPhaseLaw::PressureDependent);
    if (!setup || setup->shells.size() < 3) return false;
    const auto reference = std::span{setup->shells}.first(3);
    constexpr double edgeLengthMeters = 100.0;
    const double passageTop = reference[0].inwardBoundaryDepthMeters;
    const double passageBottom = reference[2].inwardBoundaryDepthMeters;
    const PostImpactMeltPassage passage{passageTop, passageBottom,
        edgeLengthMeters * (1.0 - 0.5 * (passageTop + passageBottom) / surfaceRadiusMeters) * (passageBottom - passageTop),
        500.0};
    const auto equal = measurePostImpactMeltPressure({reference, reference}, passage, edgeLengthMeters);
    if (!equal || equal->layers.size() != 2 || equal->pressureForceTowardSecondNewtons != 0.0) return false;

    std::array first{reference[0], reference[1], reference[2]};
    auto second = first;
    const double movedMassPerSquareMeter = 0.25 * reference[0].constituentsPerSquareMeter.front().massKilograms;
    first[0].constituentsPerSquareMeter.front().massKilograms += movedMassPerSquareMeter;
    second[0].constituentsPerSquareMeter.front().massKilograms -= movedMassPerSquareMeter;
    const auto loaded = measurePostImpactMeltPressure({first, second}, passage, edgeLengthMeters);
    const auto reversed = measurePostImpactMeltPressure({second, first}, passage, edgeLengthMeters);
    if (!loaded || !reversed || loaded->layers.size() != 2 || reversed->layers.size() != 2) return false;
    // At this sub-millimetre depth, the planar limit is the weight moved times two.
    const double expectedDifference = 2.0 * movedMassPerSquareMeter * surfaceGravityMetersPerSecondSquared;
    const double pressureTolerance = 1e-12 + 2.0 * expectedDifference * passageTop / surfaceRadiusMeters;
    const auto matchesLoad = [&](double pressure) { return std::abs(pressure - expectedDifference) <= pressureTolerance; };
    if (!matchesLoad(loaded->areaWeightedPressureDifferencePascals) ||
        !matchesLoad(loaded->pressureForceTowardSecondNewtons / passage.crossSectionSquareMeters) ||
        loaded->pressureForceTowardSecondNewtons != -reversed->pressureForceTowardSecondNewtons) return false;
    for (std::size_t layer = 0; layer < loaded->layers.size(); ++layer) {
        const auto& wet = loaded->layers[layer];
        if (!matchesLoad(wet.firstMinusSecondPascals) ||
            wet.overburdenPressuresPascals[0] != reversed->layers[layer].overburdenPressuresPascals[1] ||
            wet.overburdenPressuresPascals[1] != reversed->layers[layer].overburdenPressuresPascals[0] ||
            !matchesLoad(wet.overburdenPressuresPascals[0] - wet.overburdenPressuresPascals[1]) ||
            equal->layers[layer].firstMinusSecondPascals != 0.0 || equal->layers[layer].overburdenPressuresPascals[0] <= 0.0) return false;
    }
    return loaded->layers.back().overburdenPressuresPascals[0] > loaded->layers.front().overburdenPressuresPascals[0];
}

bool verifySeededPassage() {
    constexpr double julianYearSeconds = 365.25 * 86400.0;
    auto session = postImpact::buildPostImpactPlanetSession(true, postImpact::referenceImpactThermalSeed,
        postImpact::PostImpactPhaseLaw::ShallowReference);
    if (!session) return false;
    const auto initial = postImpact::samplePostImpactPlanetCooling(*session, 0.0);
    const auto onset = postImpact::samplePostImpactPlanetCooling(*session, 915.0 * julianYearSeconds);
    const auto covered = postImpact::samplePostImpactPlanetCooling(*session, 1000.0 * julianYearSeconds);
    if (!initial || !onset || !covered || !initial->meltConnection || !onset->meltConnection || !covered->meltConnection) return false;
    const auto& origin = *initial->meltConnection;
    const auto& early = *onset->meltConnection;
    const auto& connection = *covered->meltConnection;
    if (!origin.passage || !connection.passage) return false;
    const auto& wet = *connection.passage;
    return origin.regions == std::array<std::uint32_t, 2>{2, 4} &&
        origin.solidSurfaceDepthsMeters == std::array{0.0, 0.0} && origin.passage->shallowDepthMeters == 0.0 &&
        origin.comparisonAvailable && origin.comparisonPassage && origin.comparisonPassage->shallowDepthMeters == 0.0 &&
        early.solidSurfaceDepthsMeters[0] == 0.0 && early.solidSurfaceDepthsMeters[1] > 0.0 &&
        early.comparisonAvailable && early.comparisonPassage &&
        early.comparisonPassage->deepDepthMeters > 4000.0 && early.comparisonPassage->deepDepthMeters < 5000.0 &&
        connection.comparisonAvailable && !connection.comparisonPassage &&
        std::ranges::all_of(connection.solidSurfaceDepthsMeters, [](double depth) { return depth > 0.0 && depth < 0.005; }) &&
        wet.shallowDepthMeters > 140'000.0 && wet.shallowDepthMeters < 150'000.0 &&
        wet.deepDepthMeters == 2'891'000.0 &&
        (wet.deepDepthMeters - wet.shallowDepthMeters) / wet.centerDistanceAtMidDepthMeters > 1.0;
}

bool verifyPressureLiquidus() {
    using postImpact::computePostImpactPressureLiquidEnthalpyJoulesPerKilogram;
    const auto atSurface = computePostImpactPressureLiquidEnthalpyJoulesPerKilogram(0.0);
    const auto upperMantle = computePostImpactPressureLiquidEnthalpyJoulesPerKilogram(10e9);
    const auto lowerMantle = computePostImpactPressureLiquidEnthalpyJoulesPerKilogram(100e9);
    // Eq. (11) gives about 2353 K at 10 GPa and the F branch of Eq. (13) gives about 4969 K at 100 GPa.
    return atSurface && upperMantle && lowerMantle && matches(*atSurface, 2'382'100.0) &&
        *upperMantle > 2.74e6 && *upperMantle < 2.77e6 && *lowerMantle > 5.34e6 && *lowerMantle < 5.38e6 &&
        !computePostImpactPressureLiquidEnthalpyJoulesPerKilogram(141e9) &&
        !computePostImpactPressureLiquidEnthalpyJoulesPerKilogram(-1.0);
}

bool verifyResolvablePressureDifference() {
    using namespace postImpact;
    using mixtureRadialCooling::MixtureCoolingShell;
    constexpr double layerDepthMeters = 0.007;
    constexpr double edgeLengthMeters = 100.0;
    std::array<MixtureCoolingShell, 1> first{};
    first[0].inwardBoundaryDepthMeters = layerDepthMeters;
    first[0].volumePerSquareMeter = layerDepthMeters;
    first[0].constituentsPerSquareMeter.front().massKilograms = 31.5;
    auto second = first;
    second[0].constituentsPerSquareMeter.front().massKilograms = std::nextafter(31.5, 32.0);
    // Both densities round to 4500 kg/m³. The difference of the masses still resolves the smaller load.
    const PostImpactMeltPassage passage{0.0, layerDepthMeters, edgeLengthMeters * layerDepthMeters, 500.0};
    const auto reading = measurePostImpactMeltPressure({first, second}, passage, edgeLengthMeters);
    return reading && reading->layers.size() == 1 && reading->layers.front().firstMinusSecondPascals < 0.0;
}

bool verifyEvolvingPhase() {
    using namespace postImpact;
    constexpr double julianYearSeconds = 365.25 * 86400.0;
    auto session = buildPostImpactPlanetSession();
    if (!session) return false;
    const auto seeded = samplePostImpactPlanetCooling(*session, 0.0);
    const auto active = samplePostImpactPlanetCooling(*session, 650.0 * julianYearSeconds);
    const auto frozen = samplePostImpactPlanetCooling(*session, 700.0 * julianYearSeconds);
    if (!seeded || !active || !frozen || !active->meltConnection || !frozen->meltConnection) return false;
    const auto& connection = *active->meltConnection;
    if (!connection.pressureDependentPhaseLaw || !connection.passage || frozen->meltConnection->passage) return false;
    const auto& wet = *connection.passage;
    const double residual = active->storedEnergyLossJoules + active->absorbedEnergyJoules - active->radiatedEnergyJoules;
    return std::ranges::all_of(connection.solidSurfaceDepthsMeters, [](double depth) { return depth > 0.001 && depth < 0.01; }) &&
        wet.shallowDepthMeters > std::max(connection.solidSurfaceDepthsMeters[0], connection.solidSurfaceDepthsMeters[1]) &&
        wet.deepDepthMeters > 100'000 && wet.deepDepthMeters < 130'000 &&
        std::abs(residual) < 1e-10 * active->radiatedEnergyJoules;
}

bool verifySameEnthalpyAtDifferentPressures() {
    using namespace postImpact;
    const auto setup = buildPostImpactCoolingSetup(coolingSamplesPerDoubling, PostImpactPhaseLaw::PressureDependent);
    if (!setup) return false;
    const auto& shallow = setup->shells.front();
    const auto deep = std::ranges::lower_bound(setup->shells, 2'000'000.0, {},
        &mixtureRadialCooling::MixtureCoolingShell::midpointDepthMeters);
    if (deep == setup->shells.end() || !deep->localEnthalpyTable || !shallow.localEnthalpyTable) return false;
    constexpr double testSpecificEnthalpy = 3'400'000.0;
    const auto read = [&](const auto& shell) {
        return mixtureRadialCooling::equilibrateCoolingShell(setup->enthalpyTable, shell,
            testSpecificEnthalpy * shell.constituentsPerSquareMeter.front().massKilograms, 0);
    };
    const auto warm = read(shallow);
    const auto compressed = read(*deep);
    return warm && compressed && matches(warm->temperatureKelvin, 3000.0) &&
        warm->temperatureKelvin > shallow.constituentsPerSquareMeter.front().enthalpy.fusion.liquidusKelvin &&
        compressed->temperatureKelvin < deep->constituentsPerSquareMeter.front().enthalpy.fusion.liquidusKelvin;
}

} // namespace

int runPostImpactMeltTransferTests() {
    using namespace postImpact;
    const auto planet = buildPostImpactMeltTransferGeometry();
    if (!planet) return 1;
    const auto& grid = postImpactPlanetGrid();
    const auto& edge = grid.edges.at(planet->edgeIndex);
    const bool realFace = planet->regions == std::array{edge.firstCellIndex, edge.secondCellIndex} &&
        planet->regionAreasSquareMeters == std::array{grid.cellAreasSquareMeters[edge.firstCellIndex],
            grid.cellAreasSquareMeters[edge.secondCellIndex]} &&
        planet->edgeLengthMeters == edge.edgeLengthMeters && planet->centerDistanceMeters == edge.centerDistanceMeters;
    auto unequal = *planet;
    unequal.regionAreasSquareMeters = {90.0, 240.0};
    unequal.referenceDepthMeters = 12.0;
    unequal.edgeLengthMeters = 5.0;
    unequal.centerDistanceMeters = 30.0;
    const bool balance = verifyBalance(unequal) && verifyBalance(*planet);
    const bool amplitudeGuard = !samplePostImpactMeltTransfer(unequal, 20.0, 0.0);
    const bool phasePassage = verifyPhasePassage();
    const bool hydrostaticOverburden = verifyHydrostaticOverburden() && verifyResolvablePressureDifference();
    const bool seededPassage = verifySeededPassage();
    const bool pressureLiquidus = verifyPressureLiquidus();
    const bool evolvingPhase = verifySameEnthalpyAtDifferentPressures() && verifyEvolvingPhase();
    std::printf("[planet melt transfer] actual face=%d balance and reversal=%d amplitude guard=%d\n",
        realFace, balance, amplitudeGuard);
    std::printf("[planet melt connection] phase interruption and core exclusion=%d seeded profiles=%d pressure liquidus=%d evolving phase=%d\n",
        phasePassage, seededPassage, pressureLiquidus, evolvingPhase);
    std::printf("[planet melt pressure] equal columns, known overburden, reversal and face force=%d\n", hydrostaticOverburden);
    return realFace && balance && amplitudeGuard && phasePassage && hydrostaticOverburden && seededPassage &&
        pressureLiquidus && evolvingPhase ? 0 : 1;
}

} // namespace derivean::simulation::test
