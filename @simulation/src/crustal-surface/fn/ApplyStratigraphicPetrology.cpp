// Cohesive parallel stratigraphic petrology & root-removal kernel (572 lines): exact multi-species Clapeyron
// metamorphism, Moho-pressure lower-crustal anatexis with igneous damage annealing, Rayleigh-Taylor delamination, and
// thermal asthenospheric ablation with O(1) monotone CSR cursors, chemical-family mass conservation, and 1T == NT
// bitwise determinism.
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/constant/CratonicKeelConstants.hpp"
#include "crustal-surface/fn/ColumnRecycledCrustAggregation.hpp"
#include "crustal-surface/fn/EvaluateDifferentiationEligibility.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/TransportCrustalProvenance.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/HydrousSolidusDepression.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

// Granitic/TTG partial-melt segregation timescale from thickened hot mafic lower crust (~4.5 Myr; Rapp & Watson 1995;
// Petford et al. 2000).
constexpr double crustalAnatexisTimescaleSeconds = 4.5e6 * chronology::secondsPerJulianYear;
constexpr double rayleighTaylorDelaminationGeometricFactor = 12.0;

struct LayerSpeciesMetrics {
    double totalThicknessMeters = 0.0;
    double meanDensityKilogramsPerCubicMeter = 3300.0;
    std::uint8_t dominantSpeciesKey = 0U;
};

[[nodiscard]] LayerSpeciesMetrics computeSpeciesArrayMetrics(
    const std::array<double, maximumIndexedSpeciesKey>& speciesThicknessByKey, std::uint32_t activeMask,
    const SpeciesPropertyLookup& lookup) noexcept {
    LayerSpeciesMetrics metrics{};
    double weightedDensity = 0.0;
    double bestThickness = 0.0;
    std::uint32_t mask = activeMask;
    while (mask != 0U) {
        const std::uint32_t speciesKey = static_cast<std::uint32_t>(std::countr_zero(mask));
        mask &= (mask - 1U);
        const double thickness = speciesThicknessByKey[speciesKey];
        if (!(thickness > 0.0)) {
            continue;
        }
        metrics.totalThicknessMeters += thickness;
        weightedDensity += thickness * speciesReferenceDensity(lookup, static_cast<std::uint8_t>(speciesKey));
        if (thickness > bestThickness) {
            bestThickness = thickness;
            metrics.dominantSpeciesKey = static_cast<std::uint8_t>(speciesKey);
        }
    }
    metrics.meanDensityKilogramsPerCubicMeter = metrics.totalThicknessMeters > 0.0
                                                    ? (weightedDensity / metrics.totalThicknessMeters)
                                                    : lookup.defaultMantleDensityKilogramsPerCubicMeter;
    return metrics;
}

[[nodiscard]] std::uint32_t loadLayerSpeciesIntoArray(
    const CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex, std::uint32_t knownSlot,
    std::array<double, maximumIndexedSpeciesKey>& speciesThicknessByKeyOut) noexcept {
    if (!(state.layerThicknessMeters[layerIndex][cellIndex] > 0.0F)) {
        return 0U;
    }
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> entries{};
    const std::uint32_t count = readLayerSpeciesThicknesses(state, layerIndex, cellIndex, entries, knownSlot, true);
    std::uint32_t activeMask = 0U;
    for (std::uint32_t index = 0U; index < count; ++index) {
        const std::uint8_t key = entries[index].speciesKey;
        if (key > 0U && key < maximumIndexedSpeciesKey && entries[index].thicknessMeters > 0.0) {
            const std::uint32_t bit = 1U << key;
            if ((activeMask & bit) == 0U) {
                speciesThicknessByKeyOut[key] = entries[index].thicknessMeters;
                activeMask |= bit;
            } else {
                speciesThicknessByKeyOut[key] += entries[index].thicknessMeters;
            }
        }
    }
    return activeMask;
}

void commitSpeciesArrayToLayer(CrustalSurfaceState& state, std::uint32_t layerIndex, std::uint32_t cellIndex,
                               const std::array<double, maximumIndexedSpeciesKey>& speciesThicknessByKey,
                               std::uint32_t activeMask, std::vector<StratigraphyCellSpeciesUpdate>& updatesOut,
                               bool previouslyInInventory) {
    std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> entries{};
    std::uint32_t count = 0U;
    std::uint32_t mask = activeMask;
    while (mask != 0U) {
        const std::uint32_t speciesKey = static_cast<std::uint32_t>(std::countr_zero(mask));
        mask &= (mask - 1U);
        if (speciesThicknessByKey[speciesKey] > 0.0) {
            entries[count++] = SpeciesThicknessContribution{
                .speciesKey = static_cast<std::uint8_t>(speciesKey),
                .thicknessMeters = speciesThicknessByKey[speciesKey],
            };
        }
    }
    commitLayerSpeciesComposition(state, layerIndex, cellIndex,
                                  std::span<const SpeciesThicknessContribution>(entries.data(), count), updatesOut,
                                  previouslyInInventory);
}

// Applies solid-state Clapeyron metamorphism across all reacting species in one simultaneous snapshot pass,
// conserving chemical-family mass exactly (removed * rho_parent == added * rho_product) without perturbing
// non-reacting spectator species.
bool applyMetamorphismToLayerSpecies(std::array<double, maximumIndexedSpeciesKey>& speciesThicknessByKey,
                                     std::uint32_t& activeMaskInOut, const SpeciesPropertyLookup& lookup,
                                     const std::array<double, maximumIndexedSpeciesKey>& metamorphicConvertedFractions,
                                     std::uint32_t metamorphicSpeciesMask, double midpointPressurePascals,
                                     double midpointTemperatureKelvin, double mantleDensityKilogramsPerCubicMeter,
                                     double cellAreaSquareMeters,
                                     double* convertedNonBuoyantMassKilogramsOut) noexcept {
    std::uint32_t candidateMask = activeMaskInOut & metamorphicSpeciesMask;
    if (candidateMask == 0U) {
        return false;
    }
    std::array<double, maximumIndexedSpeciesKey> snapshot{};
    {
        std::uint32_t copyMask = candidateMask;
        while (copyMask != 0U) {
            const std::uint32_t speciesKey = static_cast<std::uint32_t>(std::countr_zero(copyMask));
            copyMask &= (copyMask - 1U);
            snapshot[speciesKey] = speciesThicknessByKey[speciesKey];
        }
    }
    bool changed = false;
    while (candidateMask != 0U) {
        const std::uint32_t speciesKey = static_cast<std::uint32_t>(std::countr_zero(candidateMask));
        candidateMask &= (candidateMask - 1U);
        const double parentThickness = snapshot[speciesKey];
        if (!(parentThickness > 0.0) || lookup.equations[speciesKey] == nullptr) {
            continue;
        }
        const auto& equation = *lookup.equations[speciesKey];
        if (midpointTemperatureKelvin < equation.metamorphicMinimumReactionTemperatureKelvin) {
            continue;
        }
        const auto* productEquation = lookup.equations[equation.metamorphicProductComponent];
        if (productEquation == nullptr ||
            productEquation->conservedChemicalFamily != equation.conservedChemicalFamily) {
            continue;
        }
        const double transitionPressure =
            equation.metamorphicTransitionPressurePascals +
            equation.metamorphicClapeyronSlopePascalsPerKelvin *
                (midpointTemperatureKelvin - equation.metamorphicTransitionTemperatureKelvin);
        const bool reactionFavored = equation.metamorphicConvertsAbovePressure
                                         ? (midpointPressurePascals > transitionPressure)
                                         : (midpointPressurePascals < transitionPressure);
        if (!reactionFavored) {
            continue;
        }
        const double parentRemovedThickness = metamorphicConvertedFractions[speciesKey] * parentThickness;
        if (parentRemovedThickness > 0.0) {
            const double parentDensity = std::max(equation.referenceDensityKilogramsPerCubicMeter, 1.0);
            const double productDensity = std::max(productEquation->referenceDensityKilogramsPerCubicMeter, 1.0);
            const double productThickness = parentRemovedThickness * (parentDensity / productDensity);
            speciesThicknessByKey[speciesKey] =
                std::max(0.0, speciesThicknessByKey[speciesKey] - parentRemovedThickness);
            const std::uint32_t productKey = equation.metamorphicProductComponent;
            const std::uint32_t productBit = 1U << productKey;
            if ((activeMaskInOut & productBit) == 0U) {
                speciesThicknessByKey[productKey] = productThickness;
                activeMaskInOut |= productBit;
            } else {
                speciesThicknessByKey[productKey] += productThickness;
            }
            if (convertedNonBuoyantMassKilogramsOut != nullptr && cellAreaSquareMeters > 0.0 &&
                parentDensity < mantleDensityKilogramsPerCubicMeter &&
                productDensity >= mantleDensityKilogramsPerCubicMeter) {
                *convertedNonBuoyantMassKilogramsOut += parentRemovedThickness * parentDensity * cellAreaSquareMeters;
            }
            changed = true;
        }
    }
    return changed;
}

} // namespace

StratigraphicPetrologySummary applyStratigraphicMetamorphismAndAnatexis(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, CrustalSurfaceState& stateInOut,
    core::WorkQueue* workQueue, const sphericalMultigrid::MantleToSurfaceGridMapping* mapping) {
    StratigraphicPetrologySummary summary{};
    if (!(durationSeconds > 0.0)) {
        return summary;
    }
    // Conductive thermal erosion timescale for a submerged orogenic crustal root (~5 Myr; Turcotte & Schubert 2014
    // Ch. 4; Houseman & Molnar 1997), allowing 45-55 km mountain roots while preventing runaway global crustal
    // thickening.
    constexpr double thermalAblationTimescale = 5.0e6 * chronology::secondsPerJulianYear;
    const double thermalAblationStepFactor = -std::expm1(-std::min(durationSeconds / thermalAblationTimescale, 60.0));

    std::array<double, maximumIndexedSpeciesKey> metamorphicConvertedFractions{};
    std::uint32_t metamorphicSpeciesMask = 0U;
    std::uint32_t anatexisSpeciesMask = 0U;
    for (std::uint32_t speciesKey = 1U; speciesKey < maximumIndexedSpeciesKey; ++speciesKey) {
        if (lookup.equations[speciesKey] == nullptr) {
            continue;
        }
        const auto& equation = *lookup.equations[speciesKey];
        if (equation.metamorphicProductComponent > 0U &&
            equation.metamorphicProductComponent < maximumIndexedSpeciesKey &&
            equation.metamorphicTimescaleSeconds > 0.0) {
            metamorphicConvertedFractions[speciesKey] =
                -std::expm1(-std::min(durationSeconds / equation.metamorphicTimescaleSeconds, 60.0));
            metamorphicSpeciesMask |= (1U << speciesKey);
        }
        if (equation.partialMeltProductComponent > 0U &&
            equation.partialMeltProductComponent < maximumIndexedSpeciesKey &&
            equation.partialMeltDifferentiationFraction > 0.0) {
            anatexisSpeciesMask |= (1U << speciesKey);
        }
    }

    const std::uint32_t cellCount = stateInOut.cellCount;
    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquaredSquareMeters = planetRadiusMeters * planetRadiusMeters;

    const auto& capCells = stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex].cellIndices;
    const auto& upperCells = stateInOut.layerMultiSpeciesInventories[upperCrustLayerIndex].cellIndices;
    const auto& lowerCells = stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex].cellIndices;

    constexpr std::uint32_t chunkSize = 2048U;
    const std::size_t chunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + chunkSize - 1U) / chunkSize);
    std::vector<StratigraphicPetrologySummary> chunkSummaries(chunkCount);
    std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkUpperUpdates(chunkCount);
    std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkLowerUpdates(chunkCount);
    std::vector<std::vector<ColumnRecycledCrustMass>> chunkRecycledRoots(chunkCount);
    const bool trackProvenance = isCrustalProvenanceActive(stateInOut.provenanceState, cellCount);
    std::vector<std::vector<ProvenanceCellPetrologyEvent>> chunkProvenanceEvents(trackProvenance ? chunkCount : 0U);
    const bool hasAreaPreservingWeights = mapping != nullptr && mapping->mantleColumnCount > 0U &&
                                          mapping->barycentricMantleColumns.size() == cellCount &&
                                          mapping->areaPreservingMantleWeights.size() == cellCount;
    const bool hasParentColumnFallback = mapping != nullptr && mapping->mantleColumnCount > 0U &&
                                         mapping->parentMantleColumnBySurfaceCell.size() == cellCount;
    const bool trackColumnRecycledRoots = hasAreaPreservingWeights || hasParentColumnFallback;
    const bool hasBoundWaterState =
        stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex].size() == cellCount &&
        stateInOut.layerBoundWaterMassPerSquareMeter[upperCrustLayerIndex].size() == cellCount;
    const auto* waterEquation = (thermodynamics::waterComponent < maximumIndexedSpeciesKey)
                                    ? lookup.equations[thermodynamics::waterComponent]
                                    : nullptr;
    const double waterVolcanicExsolutionFraction =
        (waterEquation != nullptr && waterEquation->volcanicExsolutionPartitionFactor > 0.0)
            ? std::clamp(waterEquation->volcanicExsolutionPartitionFactor, 0.0, 1.0)
            : 0.25;

    const auto processChunk = [&](std::size_t chunkIndex) {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
        const std::uint32_t endCell =
            static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + chunkSize, cellCount));
        auto& localUpperUpdates = chunkUpperUpdates[chunkIndex];
        auto& localLowerUpdates = chunkLowerUpdates[chunkIndex];
        auto& localRecycledRoots = chunkRecycledRoots[chunkIndex];
        world::CompensatedSum localDelaminatedVolume{};
        world::CompensatedSum localDelaminatedMass{};
        world::CompensatedSum localAblatedVolume{};
        world::CompensatedSum localAblatedMass{};
        world::CompensatedSum localDegassedWaterMass{};
        world::CompensatedSum localMantleRecycledWaterMass{};

        std::size_t capCursor = findStratigraphyInventoryCursorStart(capCells, beginCell);
        std::size_t upperCursor = findStratigraphyInventoryCursorStart(upperCells, beginCell);
        std::size_t lowerCursor = findStratigraphyInventoryCursorStart(lowerCells, beginCell);
        const auto advanceSlot = advanceStratigraphyInventoryCursor;

        std::array<double, maximumIndexedSpeciesKey> upperSpecies{};
        std::array<double, maximumIndexedSpeciesKey> lowerSpecies{};

        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const float rawUpperThickness = stateInOut.layerThicknessMeters[upperCrustLayerIndex][cellIndex];
            const float rawLowerThickness = stateInOut.layerThicknessMeters[lowerCrustLayerIndex][cellIndex];
            if (!(rawUpperThickness > 1.0F) && !(rawLowerThickness > 1.0F)) {
                continue;
            }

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
            // Conductive lithospheric geotherm base sits at the basement rock's rheological lockup isotherm (Turcotte
            // & Schubert 2014 Ch. 4; Solomatov 2000), matching PopulateThinShellInputs and SolveCrustalChannelFlow.
            const double solidLithosphereBaseTemperature = computeSolidLithosphereBaseTemperatureKelvin(
                lookup, skinTemperature, mantleTemperature, mantleDensity, gravity, lithosphereThickness);

            const double capThickness =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][cellIndex]), 0.0);
            const std::uint32_t capSlot =
                capThickness > 0.0 ? advanceSlot(capCells, capCursor, cellIndex) : invalidStratigraphyInventorySlot;
            const double capDensity = capThickness > 0.0
                                          ? computeLayerDensityKilogramsPerCubicMeterWithSlot(
                                                stateInOut, lookup, surfaceCapLayerIndex, cellIndex, capSlot, true)
                                          : 0.0;
            double overburdenDepth = capThickness;
            double overburdenPressure = capDensity * gravity * capThickness;

            const std::uint32_t upperSlot = advanceSlot(upperCells, upperCursor, cellIndex);
            const std::uint32_t lowerSlot = advanceSlot(lowerCells, lowerCursor, cellIndex);
            std::uint32_t upperActiveMask =
                loadLayerSpeciesIntoArray(stateInOut, upperCrustLayerIndex, cellIndex, upperSlot, upperSpecies);
            std::uint32_t lowerActiveMask =
                loadLayerSpeciesIntoArray(stateInOut, lowerCrustLayerIndex, cellIndex, lowerSlot, lowerSpecies);
            bool upperModified = false;
            bool lowerModified = false;
            ProvenanceCellPetrologyEvent provenanceEvent{.cellIndex = cellIndex};

            const auto recordRecycledRootMass = [&](std::uint32_t surfaceCell, std::uint8_t speciesKey,
                                                    double massKilograms) {
                if (trackColumnRecycledRoots && mapping != nullptr) {
                    appendSinkhornColumnRecycledMass(*mapping, surfaceCell, speciesKey, massKilograms,
                                                     hasAreaPreservingWeights, hasParentColumnFallback,
                                                     localRecycledRoots);
                }
            };

            const auto applyRootRemoval = [&](std::array<double, maximumIndexedSpeciesKey>& layerSpecies,
                                              std::uint32_t activeMask, std::uint32_t layerIndex,
                                              double depthAtLayerBase, bool& modifiedFlag) {
                const auto metrics = computeSpeciesArrayMetrics(layerSpecies, activeMask, lookup);
                if (!(metrics.totalThicknessMeters > 0.0)) {
                    return;
                }
                const double updatedThickness = metrics.totalThicknessMeters;
                const double updatedDensity = metrics.meanDensityKilogramsPerCubicMeter;
                double removedLayerRockMassPerArea = 0.0;
                const double layerMassBeforeRemovalPerArea = updatedThickness * updatedDensity;

                // 1. Houseman & Molnar (1997) Rayleigh-Taylor delamination of negatively buoyant dense lower-crustal
                // roots: removes dense root thickness proportionally and records per-species mass for 3D mantle return.
                double currentLayerThickness = updatedThickness;
                if (layerIndex == lowerCrustLayerIndex && currentLayerThickness > 0.0 &&
                    updatedDensity > mantleDensity) {
                    const double negativeBuoyancy = updatedDensity - mantleDensity;
                    const double dripRatePerSecond =
                        (negativeBuoyancy * gravity * currentLayerThickness) /
                        (rayleighTaylorDelaminationGeometricFactor * asthenosphereViscosity);
                    const double retainedFactor = std::exp(-std::min(dripRatePerSecond * durationSeconds, 60.0));
                    const double removedFactor = std::clamp(1.0 - retainedFactor, 0.0, 1.0);
                    if (removedFactor > 0.0) {
                        std::uint32_t mask = activeMask;
                        while (mask != 0U) {
                            const std::uint32_t speciesKey = static_cast<std::uint32_t>(std::countr_zero(mask));
                            mask &= (mask - 1U);
                            const double removedThickness = layerSpecies[speciesKey] * removedFactor;
                            if (removedThickness > 0.0) {
                                layerSpecies[speciesKey] = std::max(0.0, layerSpecies[speciesKey] - removedThickness);
                                const double speciesDensity =
                                    speciesReferenceDensity(lookup, static_cast<std::uint8_t>(speciesKey));
                                removedLayerRockMassPerArea += removedThickness * speciesDensity;
                                if (cellArea > 0.0) {
                                    const double removedVolume = removedThickness * cellArea;
                                    const double removedMass = removedVolume * speciesDensity;
                                    world::accumulate(localDelaminatedVolume, removedVolume);
                                    world::accumulate(localDelaminatedMass, removedMass);
                                    if (trackProvenance) {
                                        provenanceEvent.lowerDelaminatedMassKilograms += removedMass;
                                    }
                                    recordRecycledRootMass(cellIndex, static_cast<std::uint8_t>(speciesKey),
                                                           removedMass);
                                }
                            }
                        }
                        if (cellIndex < stateInOut.depletedMantleKeelThicknessMeters.size()) {
                            const double delaminatedThicknessMeters = updatedThickness * removedFactor;
                            const double currentKeelMeters = std::max(
                                static_cast<double>(stateInOut.depletedMantleKeelThicknessMeters[cellIndex]), 0.0);
                            if (currentKeelMeters > 0.0 && delaminatedThicknessMeters > 0.0) {
                                const double entrainedKeelMeters =
                                    std::min(delaminationKeelEntrainmentFraction * delaminatedThicknessMeters,
                                             currentKeelMeters * removedFactor);
                                stateInOut.depletedMantleKeelThicknessMeters[cellIndex] =
                                    static_cast<float>(std::max(0.0, currentKeelMeters - entrainedKeelMeters));
                            }
                        }
                        currentLayerThickness *= retainedFactor;
                        modifiedFlag = true;
                    }
                }

                // 2. Per-species thermal asthenospheric ablation below the thermal lithosphere base: gate each
                // constituent against its own EOS solidus at lithosphere-base pressure so refractory species are never
                // ablated merely because a more fusible co-existing species dominates the layer.
                if (currentLayerThickness > 0.0 && depthAtLayerBase > lithosphereThickness) {
                    const double lithosphereBasePressure = mantleDensity * gravity * lithosphereThickness;
                    const double submergedFraction =
                        std::clamp((depthAtLayerBase - lithosphereThickness) / currentLayerThickness, 0.0, 1.0);
                    const double speciesAblationFraction = submergedFraction * thermalAblationStepFactor;
                    if (speciesAblationFraction > 0.0) {
                        std::uint32_t mask = activeMask;
                        while (mask != 0U) {
                            const std::uint32_t speciesKey = static_cast<std::uint32_t>(std::countr_zero(mask));
                            mask &= (mask - 1U);
                            const double speciesThickness = layerSpecies[speciesKey];
                            const auto* speciesEquation = lookup.equations[speciesKey];
                            if (!(speciesThickness > 0.0) || speciesEquation == nullptr) {
                                continue;
                            }
                            const double speciesSolidus =
                                thermodynamics::solidusTemperatureKelvin(*speciesEquation, lithosphereBasePressure);
                            if (mantleTemperature > speciesSolidus) {
                                const double ablatedThickness = speciesThickness * speciesAblationFraction;
                                if (ablatedThickness > 0.0) {
                                    layerSpecies[speciesKey] = std::max(0.0, speciesThickness - ablatedThickness);
                                    modifiedFlag = true;
                                    const double speciesDensity =
                                        speciesReferenceDensity(lookup, static_cast<std::uint8_t>(speciesKey));
                                    removedLayerRockMassPerArea += ablatedThickness * speciesDensity;
                                    if (cellArea > 0.0) {
                                        const double ablatedVolume = ablatedThickness * cellArea;
                                        const double ablatedMass = ablatedVolume * speciesDensity;
                                        world::accumulate(localAblatedVolume, ablatedVolume);
                                        world::accumulate(localAblatedMass, ablatedMass);
                                        if (trackProvenance) {
                                            if (layerIndex == upperCrustLayerIndex) {
                                                provenanceEvent.upperAblatedMassKilograms += ablatedMass;
                                            } else if (layerIndex == lowerCrustLayerIndex) {
                                                provenanceEvent.lowerAblatedMassKilograms += ablatedMass;
                                            }
                                        }
                                        recordRecycledRootMass(cellIndex, static_cast<std::uint8_t>(speciesKey),
                                                               ablatedMass);
                                    }
                                }
                            }
                        }
                    }
                }

                // 3. Conservatively recycle proportional per-layer bound H2O entrained with delaminated/ablated rock.
                if (hasBoundWaterState && layerMassBeforeRemovalPerArea > 0.0 && removedLayerRockMassPerArea > 0.0) {
                    const double currentWaterPerArea = std::max(
                        static_cast<double>(stateInOut.layerBoundWaterMassPerSquareMeter[layerIndex][cellIndex]), 0.0);
                    if (currentWaterPerArea > 0.0) {
                        const double removedWaterFraction =
                            std::clamp(removedLayerRockMassPerArea / layerMassBeforeRemovalPerArea, 0.0, 1.0);
                        const float nextWaterFloat =
                            static_cast<float>(std::max(0.0, currentWaterPerArea * (1.0 - removedWaterFraction)));
                        const double actualRemovedWaterPerArea =
                            std::max(0.0, currentWaterPerArea - static_cast<double>(nextWaterFloat));
                        stateInOut.layerBoundWaterMassPerSquareMeter[layerIndex][cellIndex] = nextWaterFloat;
                        if (actualRemovedWaterPerArea > 0.0 && cellArea > 0.0) {
                            const double removedWaterMass = actualRemovedWaterPerArea * cellArea;
                            world::accumulate(localMantleRecycledWaterMass, removedWaterMass);
                            recordRecycledRootMass(cellIndex, static_cast<std::uint8_t>(thermodynamics::waterComponent),
                                                   removedWaterMass);
                        }
                    }
                }
            };

            // Upper Crust: metamorphism + thermal root ablation.
            if (upperActiveMask != 0U) {
                const auto upperMetrics = computeSpeciesArrayMetrics(upperSpecies, upperActiveMask, lookup);
                const double thickness = upperMetrics.totalThicknessMeters;
                const double layerDensity = upperMetrics.meanDensityKilogramsPerCubicMeter;
                const double midpointDepth = overburdenDepth + 0.5 * thickness;
                const double midpointPressure = overburdenPressure + 0.5 * layerDensity * gravity * thickness;
                const double depthFraction = std::clamp(midpointDepth / lithosphereThickness, 0.0, 1.0);
                const double midpointTemperature =
                    skinTemperature + depthFraction * (solidLithosphereBaseTemperature - skinTemperature);
                overburdenDepth += thickness;
                overburdenPressure += layerDensity * gravity * thickness;
                if (thickness > 1.0) {
                    if (applyMetamorphismToLayerSpecies(
                            upperSpecies, upperActiveMask, lookup, metamorphicConvertedFractions,
                            metamorphicSpeciesMask, midpointPressure, midpointTemperature, mantleDensity, cellArea,
                            trackProvenance ? &provenanceEvent.upperConvertedNonBuoyantMassKilograms : nullptr)) {
                        upperModified = true;
                    }
                    applyRootRemoval(upperSpecies, upperActiveMask, upperCrustLayerIndex, overburdenDepth,
                                     upperModified);
                }
            }

            // Lower Crust: metamorphism + partial remelting / anatexis into Upper Crust + delamination/ablation.
            if (lowerActiveMask != 0U) {
                const auto lowerMetrics = computeSpeciesArrayMetrics(lowerSpecies, lowerActiveMask, lookup);
                const double thickness = lowerMetrics.totalThicknessMeters;
                const double layerDensity = lowerMetrics.meanDensityKilogramsPerCubicMeter;
                const double midpointDepth = overburdenDepth + 0.5 * thickness;
                const double midpointPressure = overburdenPressure + 0.5 * layerDensity * gravity * thickness;
                const double depthFraction = std::clamp(midpointDepth / lithosphereThickness, 0.0, 1.0);
                const double midpointTemperature =
                    skinTemperature + depthFraction * (solidLithosphereBaseTemperature - skinTemperature);
                overburdenDepth += thickness;
                overburdenPressure += layerDensity * gravity * thickness;
                // Basal dehydration anatexis initiates at the hot Moho base of thickened mafic lower crust (Rapp &
                // Watson 1995; Petford et al. 2000), while solid-state metamorphism uses layer-midpoint P-T.
                const double baseDepthFraction = std::clamp(overburdenDepth / lithosphereThickness, 0.0, 1.0);
                const double lowerCrustBaseTemperature =
                    skinTemperature + baseDepthFraction * (solidLithosphereBaseTemperature - skinTemperature);
                if (thickness > 1.0) {
                    if (applyMetamorphismToLayerSpecies(
                            lowerSpecies, lowerActiveMask, lookup, metamorphicConvertedFractions,
                            metamorphicSpeciesMask, midpointPressure, midpointTemperature, mantleDensity, cellArea,
                            trackProvenance ? &provenanceEvent.lowerConvertedNonBuoyantMassKilograms : nullptr)) {
                        lowerModified = true;
                    }
                    std::uint32_t candidateAnatexisMask = lowerActiveMask & anatexisSpeciesMask;
                    if (candidateAnatexisMask != 0U) {
                        const double priorUpperThicknessMeters =
                            upperActiveMask != 0U
                                ? computeSpeciesArrayMetrics(upperSpecies, upperActiveMask, lookup).totalThicknessMeters
                                : 0.0;
                        const auto preAnatexisLowerMetrics =
                            computeSpeciesArrayMetrics(lowerSpecies, lowerActiveMask, lookup);
                        const double priorLowerThicknessMeters = preAnatexisLowerMetrics.totalThicknessMeters;
                        const double lowerCrustMassPerSquareMeter =
                            priorLowerThicknessMeters * preAnatexisLowerMetrics.meanDensityKilogramsPerCubicMeter;
                        const double priorTotalCrustalThicknessMeters =
                            capThickness + priorUpperThicknessMeters + priorLowerThicknessMeters;
                        // Strictly lower-crust bound H2O depresses basal metabasalt anatexis onset via
                        // Katz et al. (2003, Eqs. 16-18) with Eq. 17 pressure-dependent saturation at Moho pressure;
                        // upper-crust water never contaminates lower-crust basalt anatexis.
                        const double priorLowerBoundWaterPerArea =
                            hasBoundWaterState
                                ? std::max(static_cast<double>(
                                               stateInOut
                                                   .layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex][cellIndex]),
                                           0.0)
                                : 0.0;
                        const double lowerCrustWaterWeightPercent = thermodynamics::computeBulkWaterWeightPercent(
                            priorLowerBoundWaterPerArea, lowerCrustMassPerSquareMeter);
                        const double mohoPressureGigaPascals = std::max(overburdenPressure * 1.0e-9, 0.0);
                        const double anatexisSolidusDepressionKelvin =
                            thermodynamics::evaluateBulkRockHydrousSolidusDepressionKelvin(
                                lowerCrustWaterWeightPercent, thermodynamics::referenceHydrousPartialMeltFraction,
                                mohoPressureGigaPascals);
                        double newlyEmplacedBuoyantThicknessMeters = 0.0;
                        double newlyEmplacedBuoyantEndmemberThicknessMeters = 0.0;
                        double reactedLowerCrustMassPerSquareMeter = 0.0;
                        std::array<double, maximumIndexedSpeciesKey> preAnatexisLower{};
                        {
                            std::uint32_t copyMask = candidateAnatexisMask;
                            while (copyMask != 0U) {
                                const std::uint32_t key = static_cast<std::uint32_t>(std::countr_zero(copyMask));
                                copyMask &= (copyMask - 1U);
                                preAnatexisLower[key] = lowerSpecies[key];
                            }
                        }
                        while (candidateAnatexisMask != 0U) {
                            const std::uint32_t speciesKey =
                                static_cast<std::uint32_t>(std::countr_zero(candidateAnatexisMask));
                            candidateAnatexisMask &= (candidateAnatexisMask - 1U);
                            const double speciesThickness = preAnatexisLower[speciesKey];
                            if (!(speciesThickness > 0.0) || lookup.equations[speciesKey] == nullptr) {
                                continue;
                            }
                            const auto& equation = *lookup.equations[speciesKey];
                            const auto* productEquation = lookup.equations[equation.partialMeltProductComponent];
                            const auto* restiteEquation =
                                (equation.metamorphicProductComponent != 0U &&
                                 equation.metamorphicProductComponent < maximumIndexedSpeciesKey)
                                    ? lookup.equations[equation.metamorphicProductComponent]
                                    : nullptr;
                            // Unified EOS partial-melt differentiation eligibility at Moho-base (P, T) with exact
                            // dt-invariant exponential kinetics (zero per-step 0.45/0.35 hard clamps; Rapp & Watson
                            // 1995; Moyen & Martin 2012; Katz et al. 2003).
                            const auto eligibility = evaluatePartialMeltDifferentiationEligibility(
                                equation, restiteEquation, overburdenPressure, lowerCrustBaseTemperature, true, false,
                                anatexisSolidusDepressionKelvin);
                            if (productEquation != nullptr && eligibility.eligible) {
                                const double reactionFraction = computeDifferentiationReactedParentFraction(
                                    eligibility, equation.partialMeltDifferentiationFraction,
                                    crustalAnatexisTimescaleSeconds, durationSeconds);
                                const double reactedThickness = reactionFraction * speciesThickness;
                                if (reactedThickness > 0.0) {
                                    const double parentDensity =
                                        std::max(equation.referenceDensityKilogramsPerCubicMeter, 1.0);
                                    const double productDensity =
                                        std::max(productEquation->referenceDensityKilogramsPerCubicMeter, 1.0);
                                    const double meltMassFraction = eligibility.productMassFractionOfReacted;
                                    const double buoyantThickness =
                                        (meltMassFraction * reactedThickness) * (parentDensity / productDensity);
                                    reactedLowerCrustMassPerSquareMeter += reactedThickness * parentDensity;
                                    lowerSpecies[speciesKey] =
                                        std::max(0.0, lowerSpecies[speciesKey] - reactedThickness);
                                    const std::uint32_t productKey = eligibility.meltProductComponent;
                                    const std::uint32_t productBit = 1U << productKey;
                                    if ((upperActiveMask & productBit) == 0U) {
                                        upperSpecies[productKey] = buoyantThickness;
                                        upperActiveMask |= productBit;
                                    } else {
                                        upperSpecies[productKey] += buoyantThickness;
                                    }
                                    newlyEmplacedBuoyantThicknessMeters += buoyantThickness;
                                    if (isSpeciesBuoyantEndmember(lookup, static_cast<std::uint8_t>(productKey),
                                                                  mantleDensity)) {
                                        newlyEmplacedBuoyantEndmemberThicknessMeters += buoyantThickness;
                                    }
                                    if (trackProvenance && cellArea > 0.0) {
                                        provenanceEvent.anatecticLowerToUpperMassKilograms +=
                                            (meltMassFraction * reactedThickness) * parentDensity * cellArea;
                                    }
                                    // Rapp & Watson (1995): complementary dense mafic restite remains in lowerCrust
                                    // conserving exact chemical-family mass and driving eclogite delamination/slab
                                    // pull.
                                    if (eligibility.hasDenseRestite && meltMassFraction < 1.0) {
                                        const double restiteDensity =
                                            std::max(restiteEquation->referenceDensityKilogramsPerCubicMeter, 1.0);
                                        const double restiteThickness = ((1.0 - meltMassFraction) * reactedThickness) *
                                                                        (parentDensity / restiteDensity);
                                        if (trackProvenance && cellArea > 0.0 && parentDensity < mantleDensity &&
                                            restiteDensity >= mantleDensity) {
                                            provenanceEvent.lowerConvertedNonBuoyantMassKilograms +=
                                                ((1.0 - meltMassFraction) * reactedThickness) * parentDensity *
                                                cellArea;
                                        }
                                        const std::uint32_t restiteKey = eligibility.restiteProductComponent;
                                        const std::uint32_t restiteBit = 1U << restiteKey;
                                        if ((lowerActiveMask & restiteBit) == 0U) {
                                            lowerSpecies[restiteKey] = restiteThickness;
                                            lowerActiveMask |= restiteBit;
                                        } else {
                                            lowerSpecies[restiteKey] += restiteThickness;
                                        }
                                    }
                                    lowerModified = true;
                                    upperModified = true;
                                }
                            }
                        }
                        // Unified continuous algebraic-semigroup igneous damage annealing across subduction arcs,
                        // lower-crustal anatexis, and surface volcanism (Bercovici & Ricard 2014).
                        if (newlyEmplacedBuoyantThicknessMeters > 0.0 && cellIndex < stateInOut.plasticDamage.size()) {
                            const double annealedDamage = annealDamageFromNewIntactCrustalEmplacement(
                                static_cast<double>(stateInOut.plasticDamage[cellIndex]),
                                priorTotalCrustalThicknessMeters, newlyEmplacedBuoyantThicknessMeters);
                            stateInOut.plasticDamage[cellIndex] = static_cast<float>(annealedDamage);
                        }
                        if (newlyEmplacedBuoyantEndmemberThicknessMeters > 0.0 &&
                            cellIndex < stateInOut.depletedMantleKeelThicknessMeters.size()) {
                            accumulateDepletedMantleKeelFromExtractedBuoyantThickness(
                                stateInOut.depletedMantleKeelThicknessMeters[cellIndex],
                                newlyEmplacedBuoyantEndmemberThicknessMeters);
                        }
                        // Conservatively partition lower-crust anatectic bound-water release between volcanic/crustal
                        // degassing and retained hydrous lower crust (exact float-consistent conservation < 1e-13).
                        if (hasBoundWaterState && priorLowerBoundWaterPerArea > 0.0 &&
                            reactedLowerCrustMassPerSquareMeter > 0.0 && lowerCrustMassPerSquareMeter > 0.0) {
                            const double reactedMassFraction = std::clamp(
                                reactedLowerCrustMassPerSquareMeter / lowerCrustMassPerSquareMeter, 0.0, 1.0);
                            const double rawDegassedPerArea =
                                reactedMassFraction * waterVolcanicExsolutionFraction * priorLowerBoundWaterPerArea;
                            const float nextBoundWaterFloat =
                                static_cast<float>(std::max(0.0, priorLowerBoundWaterPerArea - rawDegassedPerArea));
                            const double actualDegassedPerArea =
                                std::max(0.0, priorLowerBoundWaterPerArea - static_cast<double>(nextBoundWaterFloat));
                            stateInOut.layerBoundWaterMassPerSquareMeter[lowerCrustLayerIndex][cellIndex] =
                                nextBoundWaterFloat;
                            if (actualDegassedPerArea > 0.0 && cellArea > 0.0) {
                                world::accumulate(localDegassedWaterMass, actualDegassedPerArea * cellArea);
                            }
                        }
                    }
                    applyRootRemoval(lowerSpecies, lowerActiveMask, lowerCrustLayerIndex, overburdenDepth,
                                     lowerModified);
                }
            }

            if (upperModified) {
                commitSpeciesArrayToLayer(stateInOut, upperCrustLayerIndex, cellIndex, upperSpecies, upperActiveMask,
                                          localUpperUpdates, upperSlot != invalidStratigraphyInventorySlot);
            }
            if (lowerModified) {
                commitSpeciesArrayToLayer(stateInOut, lowerCrustLayerIndex, cellIndex, lowerSpecies, lowerActiveMask,
                                          localLowerUpdates, lowerSlot != invalidStratigraphyInventorySlot);
            }
            if (trackProvenance && (provenanceEvent.upperAblatedMassKilograms > 0.0 ||
                                    provenanceEvent.upperConvertedNonBuoyantMassKilograms > 0.0 ||
                                    provenanceEvent.lowerDelaminatedMassKilograms > 0.0 ||
                                    provenanceEvent.lowerAblatedMassKilograms > 0.0 ||
                                    provenanceEvent.lowerConvertedNonBuoyantMassKilograms > 0.0 ||
                                    provenanceEvent.anatecticLowerToUpperMassKilograms > 0.0)) {
                chunkProvenanceEvents[chunkIndex].push_back(provenanceEvent);
            }
        }
        chunkSummaries[chunkIndex] = StratigraphicPetrologySummary{
            .delaminatedCrustVolumeCubicMeters = world::combined(localDelaminatedVolume),
            .delaminatedCrustMassKilograms = world::combined(localDelaminatedMass),
            .thermallyAblatedCrustVolumeCubicMeters = world::combined(localAblatedVolume),
            .thermallyAblatedCrustMassKilograms = world::combined(localAblatedMass),
            .degassedWaterMassKilograms = world::combined(localDegassedWaterMass),
            .mantleRecycledWaterMassKilograms = world::combined(localMantleRecycledWaterMass),
        };
    };

    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, processChunk);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            processChunk(chunkIndex);
        }
    }

    applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[upperCrustLayerIndex],
                                         chunkUpperUpdates);
    applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex],
                                         chunkLowerUpdates);

    if (trackProvenance) {
        std::size_t totalEvents = 0U;
        for (const auto& chunkEvents : chunkProvenanceEvents) {
            totalEvents += chunkEvents.size();
        }
        if (totalEvents > 0U) {
            std::vector<ProvenanceCellPetrologyEvent> mergedEvents;
            mergedEvents.reserve(totalEvents);
            for (const auto& chunkEvents : chunkProvenanceEvents) {
                mergedEvents.insert(mergedEvents.end(), chunkEvents.begin(), chunkEvents.end());
            }
            applyProvenancePetrologyEvents(stateInOut.provenanceState, mergedEvents,
                                           stateInOut.provenanceState.currentElapsedSeconds);
        }
    }

    world::CompensatedSum totalDelaminatedVolume{};
    world::CompensatedSum totalDelaminatedMass{};
    world::CompensatedSum totalAblatedVolume{};
    world::CompensatedSum totalAblatedMass{};
    world::CompensatedSum totalDegassedWaterMass{};
    world::CompensatedSum totalMantleRecycledWaterMass{};
    for (const auto& chunkSummary : chunkSummaries) {
        world::accumulate(totalDelaminatedVolume, chunkSummary.delaminatedCrustVolumeCubicMeters);
        world::accumulate(totalDelaminatedMass, chunkSummary.delaminatedCrustMassKilograms);
        world::accumulate(totalAblatedVolume, chunkSummary.thermallyAblatedCrustVolumeCubicMeters);
        world::accumulate(totalAblatedMass, chunkSummary.thermallyAblatedCrustMassKilograms);
        world::accumulate(totalDegassedWaterMass, chunkSummary.degassedWaterMassKilograms);
        world::accumulate(totalMantleRecycledWaterMass, chunkSummary.mantleRecycledWaterMassKilograms);
    }
    summary.delaminatedCrustVolumeCubicMeters = world::combined(totalDelaminatedVolume);
    summary.delaminatedCrustMassKilograms = world::combined(totalDelaminatedMass);
    summary.thermallyAblatedCrustVolumeCubicMeters = world::combined(totalAblatedVolume);
    summary.thermallyAblatedCrustMassKilograms = world::combined(totalAblatedMass);
    summary.degassedWaterMassKilograms = world::combined(totalDegassedWaterMass);
    summary.mantleRecycledWaterMassKilograms = world::combined(totalMantleRecycledWaterMass);
    stateInOut.totalDegassedWaterMassKilograms += summary.degassedWaterMassKilograms;
    stateInOut.totalMantleRecycledWaterMassKilograms += summary.mantleRecycledWaterMassKilograms;

    if (trackColumnRecycledRoots) {
        mergeSortedColumnRecycledCrustMasses(chunkRecycledRoots, summary.columnRecycledRootMasses);
    }
    return summary;
}

} // namespace derivean::simulation::crustalSurface
