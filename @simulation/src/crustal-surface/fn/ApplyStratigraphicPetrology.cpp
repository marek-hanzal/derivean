#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double crustalAnatexisTimescaleSeconds = 12.0e6 * chronology::secondsPerJulianYear;
constexpr double rayleighTaylorDelaminationGeometricFactor = 12.0;

} // namespace

StratigraphicPetrologySummary applyStratigraphicMetamorphismAndAnatexis(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, CrustalSurfaceState& stateInOut,
    core::WorkQueue* workQueue) {
    StratigraphicPetrologySummary summary{};
    if (!(durationSeconds > 0.0)) {
        return summary;
    }
    const double anatexisStepFactor = -std::expm1(-std::min(durationSeconds / crustalAnatexisTimescaleSeconds, 60.0));
    const std::uint32_t cellCount = stateInOut.cellCount;
    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquaredSquareMeters = planetRadiusMeters * planetRadiusMeters;

    constexpr std::uint32_t chunkSize = 2048U;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + chunkSize - 1U) / chunkSize);
    std::vector<StratigraphicPetrologySummary> chunkSummaries(chunkCount);

    const auto processChunk = [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + chunkSize, cellCount));
        world::CompensatedSum localDelaminatedVolume{};
        world::CompensatedSum localDelaminatedMass{};
        world::CompensatedSum localAblatedVolume{};
        world::CompensatedSum localAblatedMass{};

        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const double cellArea = cellIndex < surfaceGrid.cellSolidAnglesSteradians.size()
                                        ? (radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex])
                                        : 0.0;
            const double gravity = std::max(inputs.surfaceGravityMetersPerSecondSquared[cellIndex], 0.0);
            const double lithosphereThickness = std::max(inputs.lithosphereThicknessMeters[cellIndex], 1000.0);
            const double asthenosphereViscosity =
                cellIndex < inputs.asthenosphereViscosityPascalSeconds.size()
                    ? std::max(inputs.asthenosphereViscosityPascalSeconds[cellIndex], 1.0e15)
                    : 1.0e19;
            const double mantleDensity = std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[cellIndex], 1.0);
            const double skinTemperature =
                std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[cellIndex]), 100.0);
            const double mantleTemperature = std::max(inputs.upperMantleTemperatureKelvin[cellIndex], skinTemperature);

            double overburdenDepth = 0.0;
            double overburdenPressure = 0.0;
            for (std::uint32_t reverseStep = 0U; reverseStep < 3U; ++reverseStep) {
                const std::uint32_t layerIndex = surfaceCapLayerIndex - reverseStep;
                const double thickness =
                    std::max(static_cast<double>(stateInOut.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
                const double layerDensity =
                    computeLayerDensityKilogramsPerCubicMeter(stateInOut, lookup, layerIndex, cellIndex);
                const double midpointDepth = overburdenDepth + 0.5 * thickness;
                const double midpointPressure = overburdenPressure + 0.5 * layerDensity * gravity * thickness;
                const double depthFraction = std::clamp(midpointDepth / lithosphereThickness, 0.0, 1.0);
                const double midpointTemperature =
                    skinTemperature + depthFraction * (mantleTemperature - skinTemperature);

                overburdenDepth += thickness;
                overburdenPressure += layerDensity * gravity * thickness;

                if (!(thickness > 1.0) || layerIndex == surfaceCapLayerIndex) {
                    continue;
                }
                const std::uint8_t primaryKey = stateInOut.layerPrimarySpeciesKeys[layerIndex][cellIndex];
                if (primaryKey >= maximumIndexedSpeciesKey || lookup.equations[primaryKey] == nullptr) {
                    continue;
                }
                const auto& equation = *lookup.equations[primaryKey];
                const double secondaryFraction =
                    static_cast<double>(stateInOut.layerSecondaryFractionBytes[layerIndex][cellIndex]) / 255.0;
                const double primaryThickness = thickness * (1.0 - secondaryFraction);

                // 1. Solid-state Clapeyron metamorphism (e.g. basalt <-> dense eclogite at convergent roots).
                if (equation.metamorphicProductComponent != 0U &&
                    equation.metamorphicProductComponent < maximumIndexedSpeciesKey &&
                    equation.metamorphicTimescaleSeconds > 0.0 &&
                    midpointTemperature >= equation.metamorphicMinimumReactionTemperatureKelvin) {
                    const auto* productEquation = lookup.equations[equation.metamorphicProductComponent];
                    if (productEquation != nullptr &&
                        productEquation->conservedChemicalFamily == equation.conservedChemicalFamily) {
                        const double transitionPressure =
                            equation.metamorphicTransitionPressurePascals +
                            equation.metamorphicClapeyronSlopePascalsPerKelvin *
                                (midpointTemperature - equation.metamorphicTransitionTemperatureKelvin);
                        const bool reactionFavored = equation.metamorphicConvertsAbovePressure
                                                         ? (midpointPressure > transitionPressure)
                                                         : (midpointPressure < transitionPressure);
                        if (reactionFavored) {
                            const double convertedFraction =
                                -std::expm1(-std::min(durationSeconds / equation.metamorphicTimescaleSeconds, 60.0));
                            const double parentRemovedThickness = convertedFraction * primaryThickness;
                            if (parentRemovedThickness > 0.0) {
                                const double productDensity =
                                    std::max(productEquation->referenceDensityKilogramsPerCubicMeter, 1.0);
                                const double productThickness =
                                    parentRemovedThickness *
                                    (equation.referenceDensityKilogramsPerCubicMeter / productDensity);
                                const double retainedThickness = std::max(0.0, thickness - parentRemovedThickness);
                                mixLayerComposition(
                                    stateInOut, layerIndex, cellIndex, retainedThickness, productThickness,
                                    static_cast<std::uint8_t>(equation.metamorphicProductComponent), 0U, 0.0);
                            }
                        }
                    }
                }

                // 2. Lower-crustal partial remelting / anatexis (time-step consistent kinetics -> buoyant Upper Crust).
                if (layerIndex == lowerCrustLayerIndex && equation.partialMeltProductComponent != 0U &&
                    equation.partialMeltProductComponent < maximumIndexedSpeciesKey &&
                    equation.partialMeltDifferentiationFraction > 0.0 &&
                    midpointPressure >= equation.minimumDifferentiationPressurePascals &&
                    midpointPressure <= equation.maximumDifferentiationPressurePascals) {
                    const auto* productEquation = lookup.equations[equation.partialMeltProductComponent];
                    const double solidus = thermodynamics::solidusTemperatureKelvin(equation, midpointPressure);
                    const double liquidus = thermodynamics::liquidusTemperatureKelvin(equation, midpointPressure);
                    if (productEquation != nullptr && midpointTemperature > solidus && liquidus > solidus) {
                        const double meltFraction =
                            std::clamp((midpointTemperature - solidus) / (liquidus - solidus), 0.0, 1.0);
                        const double extractFraction = std::clamp(
                            meltFraction * equation.partialMeltDifferentiationFraction * anatexisStepFactor, 0.0, 0.35);
                        const double currentThickness =
                            std::max(static_cast<double>(stateInOut.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
                        const double extractedThickness = extractFraction * currentThickness;
                        if (extractedThickness > 0.0) {
                            const double productDensity =
                                std::max(productEquation->referenceDensityKilogramsPerCubicMeter, 1.0);
                            const double buoyantThickness =
                                extractedThickness * (equation.referenceDensityKilogramsPerCubicMeter / productDensity);
                            stateInOut.layerThicknessMeters[layerIndex][cellIndex] =
                                static_cast<float>(std::max(0.0, currentThickness - extractedThickness));
                            const double existingUpper = std::max(
                                static_cast<double>(stateInOut.layerThicknessMeters[upperCrustLayerIndex][cellIndex]),
                                0.0);
                            mixLayerComposition(
                                stateInOut, upperCrustLayerIndex, cellIndex, existingUpper, buoyantThickness,
                                static_cast<std::uint8_t>(equation.partialMeltProductComponent), 0U, 0.0);
                        }
                    }
                }

                // 3. Houseman & Molnar (1997) Rayleigh-Taylor delamination of negatively buoyant dense lower-crustal
                // roots (e.g. eclogitized basalt denser than ambient mantle), plus thermal asthenospheric ablation of
                // any crustal root pushed below the thermal lithosphere base into asthenosphere hotter than its
                // solidus. All removed root volume/mass is explicitly recorded as returned to the 3D mantle reservoir.
                if (layerIndex == lowerCrustLayerIndex || layerIndex == upperCrustLayerIndex) {
                    const double updatedThickness =
                        std::max(static_cast<double>(stateInOut.layerThicknessMeters[layerIndex][cellIndex]), 0.0);
                    const double updatedDensity =
                        computeLayerDensityKilogramsPerCubicMeter(stateInOut, lookup, layerIndex, cellIndex);
                    double nextLayerThickness = updatedThickness;
                    if (layerIndex == lowerCrustLayerIndex && nextLayerThickness > 0.0 &&
                        updatedDensity > mantleDensity) {
                        const double negativeBuoyancy = updatedDensity - mantleDensity;
                        const double dripRatePerSecond =
                            (negativeBuoyancy * gravity * nextLayerThickness) /
                            (rayleighTaylorDelaminationGeometricFactor * asthenosphereViscosity);
                        const double retainedFactor = std::exp(-std::min(dripRatePerSecond * durationSeconds, 60.0));
                        const double afterDelamination = nextLayerThickness * retainedFactor;
                        const double delaminatedThickness = std::max(0.0, nextLayerThickness - afterDelamination);
                        if (delaminatedThickness > 0.0 && cellArea > 0.0) {
                            const double delaminatedVolume = delaminatedThickness * cellArea;
                            world::accumulate(localDelaminatedVolume, delaminatedVolume);
                            world::accumulate(localDelaminatedMass, delaminatedVolume * updatedDensity);
                        }
                        nextLayerThickness = afterDelamination;
                    }
                    const double depthAtLayerBase = overburdenDepth;
                    const double lithosphereBasePressure = mantleDensity * gravity * lithosphereThickness;
                    const double baseSolidus =
                        thermodynamics::solidusTemperatureKelvin(equation, lithosphereBasePressure);
                    if (depthAtLayerBase > lithosphereThickness && mantleTemperature > baseSolidus) {
                        const double submergedRoot =
                            std::min(nextLayerThickness, depthAtLayerBase - lithosphereThickness);
                        const double thermalAblationTimescale = 1.0e6 * chronology::secondsPerJulianYear;
                        const double ablated =
                            submergedRoot * (-std::expm1(-std::min(durationSeconds / thermalAblationTimescale, 60.0)));
                        const double afterAblation = std::max(0.0, nextLayerThickness - ablated);
                        const double actualAblatedThickness = std::max(0.0, nextLayerThickness - afterAblation);
                        if (actualAblatedThickness > 0.0 && cellArea > 0.0) {
                            const double ablatedVolume = actualAblatedThickness * cellArea;
                            world::accumulate(localAblatedVolume, ablatedVolume);
                            world::accumulate(localAblatedMass, ablatedVolume * updatedDensity);
                        }
                        nextLayerThickness = afterAblation;
                    }
                    stateInOut.layerThicknessMeters[layerIndex][cellIndex] = static_cast<float>(nextLayerThickness);
                }
            }
        }
        chunkSummaries[chunkIndex] = StratigraphicPetrologySummary{
            .delaminatedCrustVolumeCubicMeters = world::combined(localDelaminatedVolume),
            .delaminatedCrustMassKilograms = world::combined(localDelaminatedMass),
            .thermallyAblatedCrustVolumeCubicMeters = world::combined(localAblatedVolume),
            .thermallyAblatedCrustMassKilograms = world::combined(localAblatedMass),
        };
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, processChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            processChunk(chunkIndex);
        }
    }

    world::CompensatedSum totalDelaminatedVolume{};
    world::CompensatedSum totalDelaminatedMass{};
    world::CompensatedSum totalAblatedVolume{};
    world::CompensatedSum totalAblatedMass{};
    for (const auto& chunkSummary : chunkSummaries) {
        world::accumulate(totalDelaminatedVolume, chunkSummary.delaminatedCrustVolumeCubicMeters);
        world::accumulate(totalDelaminatedMass, chunkSummary.delaminatedCrustMassKilograms);
        world::accumulate(totalAblatedVolume, chunkSummary.thermallyAblatedCrustVolumeCubicMeters);
        world::accumulate(totalAblatedMass, chunkSummary.thermallyAblatedCrustMassKilograms);
    }
    summary.delaminatedCrustVolumeCubicMeters = world::combined(totalDelaminatedVolume);
    summary.delaminatedCrustMassKilograms = world::combined(totalDelaminatedMass);
    summary.thermallyAblatedCrustVolumeCubicMeters = world::combined(totalAblatedVolume);
    summary.thermallyAblatedCrustMassKilograms = world::combined(totalAblatedMass);
    return summary;
}

} // namespace derivean::simulation::crustalSurface
