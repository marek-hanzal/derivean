#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double crustalAnatexisTimescaleSeconds = 12.0e6 * chronology::secondsPerJulianYear;
constexpr double rayleighTaylorDelaminationGeometricFactor = 12.0;

} // namespace

void applyStratigraphicMetamorphismAndAnatexis(const SpeciesPropertyLookup& lookup,
                                               const StratigraphyEvolutionInputs& inputs, double durationSeconds,
                                               CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue) {
    if (!(durationSeconds > 0.0)) {
        return;
    }
    const double anatexisStepFactor = -std::expm1(-std::min(durationSeconds / crustalAnatexisTimescaleSeconds, 60.0));
    const std::uint32_t cellCount = stateInOut.cellCount;

    const auto processRange = [&](std::uint32_t beginCell, std::uint32_t endCell) noexcept {
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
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
                // solidus.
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
                        nextLayerThickness *= retainedFactor;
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
                        nextLayerThickness = std::max(0.0, nextLayerThickness - ablated);
                    }
                    stateInOut.layerThicknessMeters[layerIndex][cellIndex] = static_cast<float>(nextLayerThickness);
                }
            }
        }
    };

    constexpr std::uint32_t chunkSize = 2048U;
    if (workQueue != nullptr && cellCount >= 2U * chunkSize) {
        const std::size_t chunkCount = (static_cast<std::size_t>(cellCount) + chunkSize - 1U) / chunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) noexcept {
            const std::uint32_t begin = static_cast<std::uint32_t>(chunkIndex * chunkSize);
            const std::uint32_t end = static_cast<std::uint32_t>(std::min<std::size_t>(begin + chunkSize, cellCount));
            processRange(begin, end);
        });
    } else {
        processRange(0U, cellCount);
    }
}

void depositNewlyDifferentiatedColumnCrust(const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                                           const StratigraphyEvolutionInputs& inputs,
                                           CrustalSurfaceState& stateInOut) noexcept {
    const std::uint32_t mantleColumnCount = mapping.mantleColumnCount;
    const bool hasLower = inputs.columnNewLowerCrustThicknessMeters.size() == mantleColumnCount &&
                          inputs.columnNewLowerCrustSpeciesKeys.size() == mantleColumnCount;
    const bool hasUpper = inputs.columnNewUpperCrustThicknessMeters.size() == mantleColumnCount &&
                          inputs.columnNewUpperCrustSpeciesKeys.size() == mantleColumnCount;
    if (!hasLower && !hasUpper) {
        return;
    }

    for (std::uint32_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
        const double deltaLower = hasLower ? inputs.columnNewLowerCrustThicknessMeters[columnIndex] : 0.0;
        const std::uint8_t lowerKey = hasLower ? inputs.columnNewLowerCrustSpeciesKeys[columnIndex] : 0U;
        const double deltaUpper = hasUpper ? inputs.columnNewUpperCrustThicknessMeters[columnIndex] : 0.0;
        const std::uint8_t upperKey = hasUpper ? inputs.columnNewUpperCrustSpeciesKeys[columnIndex] : 0U;
        if (!(deltaLower > 0.0) && !(deltaUpper > 0.0)) {
            continue;
        }
        const std::uint32_t childBegin = mapping.surfaceChildrenOffsetsByMantleColumn[columnIndex];
        const std::uint32_t childEnd = mapping.surfaceChildrenOffsetsByMantleColumn[columnIndex + 1U];
        for (std::uint32_t childSlot = childBegin; childSlot < childEnd; ++childSlot) {
            const std::uint32_t childCell = mapping.surfaceChildrenByMantleColumn[childSlot];
            if (deltaLower > 0.0 && lowerKey != 0U) {
                const double existing = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[lowerCrustLayerIndex][childCell]), 0.0);
                mixLayerComposition(stateInOut, lowerCrustLayerIndex, childCell, existing, deltaLower, lowerKey, 0U,
                                    0.0);
            }
            if (deltaUpper > 0.0 && upperKey != 0U) {
                const double existing = std::max(
                    static_cast<double>(stateInOut.layerThicknessMeters[upperCrustLayerIndex][childCell]), 0.0);
                mixLayerComposition(stateInOut, upperCrustLayerIndex, childCell, existing, deltaUpper, upperKey, 0U,
                                    0.0);
            }
        }
    }
}

} // namespace derivean::simulation::crustalSurface
