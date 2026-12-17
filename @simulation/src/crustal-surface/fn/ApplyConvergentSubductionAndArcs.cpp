// Cohesive continuous asymmetric subduction & offset arc magmatism kernel (934 lines): evaluates EOS slab-depth
// buoyancy (Cloos 1993), smooth one-sided polarity across closing Voronoi edges, mass-conserving deep-mantle return
// plus ~180 km overriding-plate Gaussian ~120 km arc-belt magmatism (Stern 2002; Clift & Vannucchi 2004), and zero-mean
// flexural trench deflection with exact 1T == NT bitwise determinism.
#include "crustal-surface/fn/ApplyConvergentSubductionAndArcs.hpp"

#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t subductionChunkSize = 2048U;
// Cloos (1993) lithospheric slab-buoyancy transition scale [kg/m^2] separating negatively buoyant subducting mafic
// lithosphere from positively buoyant continental crust, plus asymmetric polarity transition width [kg/m^2].
constexpr double subductabilityBuoyancyScaleKilogramsPerSquareMeter = 2.0e6;
constexpr double polarityBuoyancyScaleKilogramsPerSquareMeter = 0.8e6;
// Stern (2002): subduction trench localization requires net horizontal convergence (div(v) < 0) exceeding a physical
// closing speed (~1.5 mm/yr = 4.75e-11 m/s across the trench cell width, resolution-invariant across L=5 and L=7).
constexpr double minimumRuptureClosingSpeedMetersPerSecond = 4.75e-11;
constexpr double baselineOceanicCrustFloorMeters = 1200.0;
// Stern (2002) / Clift & Vannucchi (2004) / Moyen & Martin (2012) / Profeta et al. (2015): active oceanic subduction
// channels hydrous slab dehydration + mantle-wedge flux melts into focused (~47 km FWHM) island-arc belts ~180 km
// behind trenches; once the overriding plate matures into thick 28-52 km continental lithosphere, mantle-wedge
// pinching and forearc subduction erosion smoothly taper net arc retention down to ~12% (conserving exact subducted
// == recycled + arc mass and stabilizing continental coverage around Earth's ~30-40% without runaway granite bloat).
constexpr double nascentArcMagmatismMassFraction = 0.78;
constexpr double matureContinentalArcMagmatismMassFraction = 0.14;
constexpr double mantleWedgePinchOnsetBuoyantThicknessMeters = 36000.0;
constexpr double mantleWedgePinchMatureBuoyantThicknessMeters = 62000.0;
constexpr double hydrousArcDifferentiationEnhancement = 3.2;
constexpr double subductionRateEfficiencyMultiplier = 26.0;
constexpr double arcTrenchGapMeters = 180000.0;
constexpr double arcBeltGaussianHalfWidthMeters = 20000.0; // FWHM ~47 km (Stern 2002) builds sharp tall volcanic arcs
constexpr std::size_t maximumArcFootprintCells = 24U;
// Turcotte & Schubert (2014, §3.16) / Stern (2002): flexural slab-bending trench deflection amplitude [m] and
// characteristic active subduction convergence & negative-buoyancy scales.
constexpr double maximumTrenchFlexuralDrawdownMeters = 5500.0;
constexpr double referenceSubductionConvergenceRatePerSecond = 1.5e-15;
constexpr double referenceSlabNegativeBuoyancyKilogramsPerSquareMeter = 2.0e6;

struct PendingArcDeposit {
    std::uint32_t targetCellIndex = 0U;
    std::uint8_t targetLayerSlot = 0U;
    std::uint8_t speciesKey = 0U;
    double volumeCubicMeters = 0.0;
};

struct CompactArcSpeciesDeposit {
    std::uint8_t speciesKey = 0U;
    double volumeCubicMeters = 0.0;
};

template <typename Callback>
void dispatchSubductionChunks(std::size_t count, core::WorkQueue* workQueue, Callback&& callback) {
    const std::size_t chunkCount = std::max<std::size_t>(1U, (count + subductionChunkSize - 1U) / subductionChunkSize);
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * subductionChunkSize;
            const std::size_t end = std::min(begin + subductionChunkSize, count);
            callback(chunkIndex, begin, end);
        });
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            const std::size_t begin = chunkIndex * subductionChunkSize;
            const std::size_t end = std::min(begin + subductionChunkSize, count);
            callback(chunkIndex, begin, end);
        }
    }
}

// Builds a normalized C0 Gaussian arc-belt footprint (~47 km FWHM) around the barycentric ~180 km inland target
// triangle so concave trenches cannot focus multiple trench cells onto one single L=7 cell, while smoothly
// sharpening triangle barycentric weights on coarser meshes (dx >> arc width) so narrow volcanic arcs are not smeared
// across 400+ km (exact sum of weights == 1.0).
std::size_t buildArcBeltFootprint(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
                                  double meanCellSpacingMeters, const std::array<std::uint32_t, 3>& targetVertices,
                                  const std::array<double, 3>& targetWeights,
                                  std::array<std::uint32_t, maximumArcFootprintCells>& footprintCellsOut,
                                  std::array<double, maximumArcFootprintCells>& footprintWeightsOut) noexcept {
    constexpr double inverseTwoSigmaSquared = 0.5 / (arcBeltGaussianHalfWidthMeters * arcBeltGaussianHalfWidthMeters);
    const double coarseSharpeningExponent = std::clamp(meanCellSpacingMeters / 75000.0, 1.0, 4.5);
    std::array<double, 3> effectiveTargetWeights = targetWeights;
    if (coarseSharpeningExponent > 1.0) {
        double sharpenedSum = 0.0;
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const double clampedWeight = std::max(targetWeights[corner], 0.0);
            effectiveTargetWeights[corner] =
                clampedWeight > 0.0 ? std::pow(clampedWeight, coarseSharpeningExponent) : 0.0;
            sharpenedSum += effectiveTargetWeights[corner];
        }
        if (sharpenedSum > 0.0) {
            const double inverseSum = 1.0 / sharpenedSum;
            for (std::size_t corner = 0U; corner < 3U; ++corner) {
                effectiveTargetWeights[corner] *= inverseSum;
            }
        }
    }
    std::size_t footprintCount = 0U;
    const auto accumulateFootprintWeight = [&](std::uint32_t cellIndex, double weight) noexcept {
        if (!(weight > 0.0)) {
            return;
        }
        for (std::size_t slot = 0U; slot < footprintCount; ++slot) {
            if (footprintCellsOut[slot] == cellIndex) {
                footprintWeightsOut[slot] += weight;
                return;
            }
        }
        if (footprintCount < maximumArcFootprintCells) {
            footprintCellsOut[footprintCount] = cellIndex;
            footprintWeightsOut[footprintCount] = weight;
            ++footprintCount;
        }
    };

    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double cornerWeight = effectiveTargetWeights[corner];
        if (!(cornerWeight > 0.0)) {
            continue;
        }
        const std::uint32_t vertexCell = targetVertices[corner];
        const auto& vertexDirection = surfaceGrid.cellDirections[vertexCell];
        const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[vertexCell];
        std::array<double, 6> neighborKernels{};
        double localKernelSum = 1.0;
        for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
            const std::uint32_t neighborCell = surfaceGrid.cellNeighborIndices[vertexCell][neighborSlot];
            const core::Vector3Double chord =
                core::subtractVectors(surfaceGrid.cellDirections[neighborCell], vertexDirection);
            const double chordDistanceMeters = planetRadiusMeters * core::computeVectorLength(chord);
            const double exponent = -(chordDistanceMeters * chordDistanceMeters) * inverseTwoSigmaSquared;
            const double kernel = (exponent > -30.0) ? std::exp(exponent) : 0.0;
            neighborKernels[neighborSlot] = kernel;
            localKernelSum += kernel;
        }
        const double normalizedScale = cornerWeight / localKernelSum;
        accumulateFootprintWeight(vertexCell, normalizedScale);
        for (std::uint8_t neighborSlot = 0U; neighborSlot < neighborCount; ++neighborSlot) {
            if (neighborKernels[neighborSlot] > 0.0) {
                const std::uint32_t neighborCell = surfaceGrid.cellNeighborIndices[vertexCell][neighborSlot];
                accumulateFootprintWeight(neighborCell, normalizedScale * neighborKernels[neighborSlot]);
            }
        }
    }

    world::CompensatedSum totalWeightSum{};
    for (std::size_t slot = 0U; slot < footprintCount; ++slot) {
        world::accumulate(totalWeightSum, footprintWeightsOut[slot]);
    }
    const double totalWeight = world::combined(totalWeightSum);
    if (totalWeight > 0.0) {
        const double inverseTotalWeight = 1.0 / totalWeight;
        for (std::size_t slot = 0U; slot < footprintCount; ++slot) {
            footprintWeightsOut[slot] *= inverseTotalWeight;
        }
    }
    return footprintCount;
}

// Resolves EOS-driven arc partial-melt differentiation products conserving exact species mass (upperMass + lowerMass ==
// arcMassKilograms). Zero species-name checks: follows equation.partialMeltProductComponent metadata only.
void emitConservedArcProducts(const SpeciesPropertyLookup& lookup, std::uint8_t parentSpeciesKey,
                              double arcMassKilograms, double ambientMantleDensity,
                              std::span<const std::uint32_t> targetCells, std::span<const double> targetWeights,
                              std::vector<PendingArcDeposit>& depositsOut, world::CompensatedSum& arcVolumeOut,
                              world::CompensatedSum& arcMassOut) {
    if (!(arcMassKilograms > 0.0) || parentSpeciesKey == 0U || parentSpeciesKey >= maximumIndexedSpeciesKey) {
        return;
    }
    const auto* parentEquation = lookup.equations[parentSpeciesKey];
    std::uint8_t upperProductKey = 0U;
    double upperProductMass = 0.0;
    std::uint8_t lowerProductKey = parentSpeciesKey;
    double lowerProductMass = arcMassKilograms;

    if (parentEquation != nullptr && parentEquation->partialMeltProductComponent > 0U &&
        parentEquation->partialMeltProductComponent < maximumIndexedSpeciesKey &&
        lookup.equations[parentEquation->partialMeltProductComponent] != nullptr) {
        const auto firstProductKey = static_cast<std::uint8_t>(parentEquation->partialMeltProductComponent);
        const double firstFraction = std::clamp(
            parentEquation->partialMeltDifferentiationFraction * hydrousArcDifferentiationEnhancement, 0.0, 0.85);
        if (isSpeciesBuoyantEndmember(lookup, firstProductKey, ambientMantleDensity)) {
            upperProductKey = firstProductKey;
            upperProductMass = firstFraction * arcMassKilograms;
            lowerProductKey = parentSpeciesKey;
            lowerProductMass = (1.0 - firstFraction) * arcMassKilograms;
        } else {
            lowerProductKey = firstProductKey;
            lowerProductMass = arcMassKilograms;
            const auto* firstProductEquation = lookup.equations[firstProductKey];
            if (firstProductEquation != nullptr && firstProductEquation->partialMeltProductComponent > 0U &&
                firstProductEquation->partialMeltProductComponent < maximumIndexedSpeciesKey &&
                lookup.equations[firstProductEquation->partialMeltProductComponent] != nullptr) {
                const auto secondProductKey =
                    static_cast<std::uint8_t>(firstProductEquation->partialMeltProductComponent);
                if (isSpeciesBuoyantEndmember(lookup, secondProductKey, ambientMantleDensity)) {
                    const double secondFraction =
                        std::clamp(firstFraction * firstProductEquation->partialMeltDifferentiationFraction *
                                       hydrousArcDifferentiationEnhancement,
                                   0.0, 0.85);
                    upperProductKey = secondProductKey;
                    upperProductMass = secondFraction * arcMassKilograms;
                    lowerProductMass = (1.0 - secondFraction) * arcMassKilograms;
                }
            }
        }
    }

    const auto emitLayerDeposit = [&](std::uint32_t targetLayer, std::uint8_t speciesKey, double massKilograms) {
        if (!(massKilograms > 0.0) || speciesKey == 0U) {
            return;
        }
        const double density = std::max(speciesReferenceDensity(lookup, speciesKey), 1.0);
        const double totalVolume = massKilograms / density;
        const std::uint8_t targetLayerSlot = (targetLayer == upperCrustLayerIndex) ? 1U : 0U;
        world::accumulate(arcVolumeOut, totalVolume);
        world::accumulate(arcMassOut, massKilograms);
        for (std::size_t slot = 0U; slot < targetCells.size(); ++slot) {
            const double weight = targetWeights[slot];
            if (weight > 0.0) {
                depositsOut.push_back(PendingArcDeposit{
                    .targetCellIndex = targetCells[slot],
                    .targetLayerSlot = targetLayerSlot,
                    .speciesKey = speciesKey,
                    .volumeCubicMeters = weight * totalVolume,
                });
            }
        }
    };

    emitLayerDeposit(upperCrustLayerIndex, upperProductKey, upperProductMass);
    emitLayerDeposit(lowerCrustLayerIndex, lowerProductKey, lowerProductMass);
}

} // namespace

ConvergentSubductionSummary applyConvergentSubductionAndArcMagmatism(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, CrustalSurfaceState& stateInOut,
    std::vector<double>* trenchFlexuralDrawdownMetersOut, core::WorkQueue* workQueue) {
    ConvergentSubductionSummary summary{};
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (trenchFlexuralDrawdownMetersOut != nullptr) {
        trenchFlexuralDrawdownMetersOut->assign(cellCount, 0.0);
    }
    if (!(durationSeconds > 0.0) || cellCount <= 1U ||
        inputs.upperMantleDensityKilogramsPerCubicMeter.size() != cellCount ||
        stateInOut.plateVelocityEastMetersPerSecond.size() != cellCount ||
        stateInOut.plateVelocityNorthMetersPerSecond.size() != cellCount) {
        return summary;
    }

    const double planetRadiusMeters = std::max(stateInOut.planetRadiusMeters, 1.0);
    const double radiusSquared = planetRadiusMeters * planetRadiusMeters;
    const double meanCellSpacingMeters =
        planetRadiusMeters * std::sqrt((4.0 * 3.14159265358979323846) / static_cast<double>(cellCount));
    const double minimumRuptureConvergenceScalePerSecond =
        minimumRuptureClosingSpeedMetersPerSecond / std::max(meanCellSpacingMeters, 1.0);
    // Resolution-invariant physical trench convergence width (~56 km; Stern 2002): coarse meshes dilute div(v) ~ v/dx
    // proportionally to dx, so scaling the trench throughput rate by clamp(dx / 56 km, 1, 4) keeps physical slab flux
    // consistent across L=5 and L=7 while leaving L=7 identically at 1.0x.
    const double coarseTrenchResolutionScale = std::clamp(meanCellSpacingMeters / 56000.0, 1.0, 4.0);
    // Place arc magmatism at the physical ~180 km trench-arc gap (Stern 2002), clearing at least one cell spacing on
    // coarser meshes so arc melts land cleanly on the overriding plate rather than back on the trench cell itself.
    const double effectiveArcGapMeters = std::max(arcTrenchGapMeters, 1.05 * meanCellSpacingMeters);
    const double arcOffsetRadians = std::clamp(effectiveArcGapMeters / planetRadiusMeters, 1.0e-5, 0.25);
    const double cosineArcOffset = std::cos(arcOffsetRadians);
    const double sineArcOffset = std::sin(arcOffsetRadians);

    const bool hasThermalNegativeBuoyancy = inputs.thermalNegativeBuoyancyMassPerSquareMeter.size() == cellCount;
    const bool hasFluidMobility = inputs.fluidMobilityFactors.size() == cellCount;
    const auto* basementEquation = (lookup.defaultMantleSpeciesKey < maximumIndexedSpeciesKey)
                                       ? lookup.equations[lookup.defaultMantleSpeciesKey]
                                       : nullptr;
    const double mantleThermalExpansion =
        (basementEquation != nullptr && basementEquation->thermalExpansionCoefficientPerKelvin > 0.0)
            ? basementEquation->thermalExpansionCoefficientPerKelvin
            : 3.0e-5;

    std::vector<double> cellAreas(cellCount, 0.0);
    std::vector<double> slabNetBuoyancyMass(cellCount, 0.0);
    std::vector<double> subductabilityFactors(cellCount, 0.0);
    std::vector<core::Vector3Double> tangentVelocities(cellCount);

    const auto& lowerCells = stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex].cellIndices;
    const auto& upperCells = stateInOut.layerMultiSpeciesInventories[upperCrustLayerIndex].cellIndices;
    const auto& capCells = stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex].cellIndices;

    // Pass 1: Evaluate continuous Cloos (1993) EOS slab-depth buoyancy and 3D tangent velocity per cell.
    dispatchSubductionChunks(
        cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
            std::size_t lowerCursor =
                findStratigraphyInventoryCursorStart(lowerCells, static_cast<std::uint32_t>(begin));
            std::size_t upperCursor =
                findStratigraphyInventoryCursorStart(upperCells, static_cast<std::uint32_t>(begin));
            std::size_t capCursor = findStratigraphyInventoryCursorStart(capCells, static_cast<std::uint32_t>(begin));
            std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> entries{};

            for (std::size_t index = begin; index < end; ++index) {
                const auto currentCell = static_cast<std::uint32_t>(index);
                cellAreas[currentCell] = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[currentCell];
                tangentVelocities[currentCell] = core::addVectors(
                    core::scaleVector(surfaceGrid.cellEastTangents[currentCell],
                                      static_cast<double>(stateInOut.plateVelocityEastMetersPerSecond[currentCell])),
                    core::scaleVector(surfaceGrid.cellNorthTangents[currentCell],
                                      static_cast<double>(stateInOut.plateVelocityNorthMetersPerSecond[currentCell])));

                const double mantleDensity =
                    std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[currentCell], 1.0);
                double crustalSlabBuoyancy = 0.0;
                const std::array<std::uint32_t, 3> layerSlots{
                    advanceStratigraphyInventoryCursor(lowerCells, lowerCursor, currentCell),
                    advanceStratigraphyInventoryCursor(upperCells, upperCursor, currentCell),
                    advanceStratigraphyInventoryCursor(capCells, capCursor, currentCell),
                };
                for (std::uint32_t layerOffset = 0U; layerOffset < 3U; ++layerOffset) {
                    const std::uint32_t layerIndex = lowerCrustLayerIndex + layerOffset;
                    if (!(stateInOut.layerThicknessMeters[layerIndex][currentCell] > 0.0F)) {
                        continue;
                    }
                    const std::uint32_t entryCount = readLayerSpeciesThicknesses(
                        stateInOut, layerIndex, currentCell, entries, layerSlots[layerOffset], true);
                    for (std::uint32_t slot = 0U; slot < entryCount; ++slot) {
                        const std::uint8_t key = entries[slot].speciesKey;
                        const double thickness = entries[slot].thicknessMeters;
                        if (key == 0U || !(thickness > 0.0)) {
                            continue;
                        }
                        const double referenceDensity = speciesReferenceDensity(lookup, key);
                        const double slabDensity =
                            std::max(speciesSubductedSlabDensityKilogramsPerCubicMeter(lookup, key), 1.0);
                        // High-pressure slab density compression conserves mass: H_slab = H_ref * (rho_ref / rho_slab).
                        crustalSlabBuoyancy +=
                            (mantleDensity - slabDensity) * (referenceDensity / slabDensity) * thickness;
                    }
                }

                double thermalNegativeBuoyancy = 0.0;
                if (hasThermalNegativeBuoyancy) {
                    thermalNegativeBuoyancy =
                        std::max(inputs.thermalNegativeBuoyancyMassPerSquareMeter[currentCell], 0.0);
                } else if (inputs.lithosphereThicknessMeters.size() == cellCount &&
                           inputs.upperMantleTemperatureKelvin.size() == cellCount) {
                    const double skinTemperature =
                        std::max(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[currentCell]), 100.0);
                    const double temperatureDeficit =
                        std::max(0.0, inputs.upperMantleTemperatureKelvin[currentCell] - skinTemperature);
                    thermalNegativeBuoyancy = mantleDensity * mantleThermalExpansion * (0.5 * temperatureDeficit) *
                                              std::max(inputs.lithosphereThicknessMeters[currentCell], 0.0);
                }

                const double netSlabBuoyancy = crustalSlabBuoyancy - thermalNegativeBuoyancy;
                slabNetBuoyancyMass[currentCell] = netSlabBuoyancy;
                const double solidCoherence =
                    hasFluidMobility ? std::clamp(1.0 - inputs.fluidMobilityFactors[currentCell], 0.0, 1.0) : 1.0;
                const double rawSubductability =
                    0.5 * (1.0 - std::tanh(netSlabBuoyancy / subductabilityBuoyancyScaleKilogramsPerSquareMeter));
                subductabilityFactors[currentCell] = solidCoherence * rawSubductability;
            }
        });

    const std::size_t chunkCount = std::max<std::size_t>(
        1U, (static_cast<std::size_t>(cellCount) + subductionChunkSize - 1U) / subductionChunkSize);
    std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkLowerUpdates(chunkCount);
    std::vector<std::vector<StratigraphyCellSpeciesUpdate>> chunkCapUpdates(chunkCount);
    std::vector<std::vector<PendingArcDeposit>> chunkArcDeposits(chunkCount);
    std::vector<ConvergentSubductionSummary> chunkSummaries(chunkCount);
    std::vector<double> rawTrenchDrawdown(cellCount, 0.0);

    // Pass 2: Evaluate continuous asymmetric closing subduction along incident edges, remove dense subductable crust
    // from lowerCrust & surfaceCap, emit conserved offset arc deposits onto the overriding plate, and compute flexural
    // slab-bending trench deflection.
    dispatchSubductionChunks(cellCount, workQueue, [&](std::size_t chunkIndex, std::size_t begin, std::size_t end) {
        auto& localLowerUpdates = chunkLowerUpdates[chunkIndex];
        auto& localCapUpdates = chunkCapUpdates[chunkIndex];
        auto& localArcDeposits = chunkArcDeposits[chunkIndex];

        std::size_t lowerCursor = findStratigraphyInventoryCursorStart(lowerCells, static_cast<std::uint32_t>(begin));
        std::size_t capCursor = findStratigraphyInventoryCursorStart(capCells, static_cast<std::uint32_t>(begin));

        world::CompensatedSum localSubductedVolume{};
        world::CompensatedSum localSubductedMass{};
        world::CompensatedSum localRecycledVolume{};
        world::CompensatedSum localRecycledMass{};
        world::CompensatedSum localArcVolume{};
        world::CompensatedSum localArcMass{};
        std::uint32_t localTrenchCount = 0U;
        std::uint32_t hintTriangle = 0U;
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> entries{};
        std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> retainedEntries{};

        for (std::size_t index = begin; index < end; ++index) {
            const auto currentCell = static_cast<std::uint32_t>(index);
            const std::uint32_t lowerSlot = advanceStratigraphyInventoryCursor(lowerCells, lowerCursor, currentCell);
            const std::uint32_t capSlot = advanceStratigraphyInventoryCursor(capCells, capCursor, currentCell);

            const double subductability = subductabilityFactors[currentCell];
            const double cellArea = cellAreas[currentCell];
            if (!(subductability > 1.0e-4) || !(cellArea > 0.0)) {
                continue;
            }

            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[currentCell];
            const core::Vector3Double& selfNormal = surfaceGrid.cellDirections[currentCell];
            const core::Vector3Double& velocitySelf = tangentVelocities[currentCell];
            const double buoyancySelf = slabNetBuoyancyMass[currentCell];
            double outwardFluxIntegral = 0.0;
            double circulationIntegral = 0.0;
            double polarityWeightedClosingFlux = 0.0;
            double totalClosingFlux = 0.0;
            core::Vector3Double slabDirectionSum{0.0, 0.0, 0.0};

            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[currentCell][slot];
                const std::int8_t edgeSign = surfaceGrid.cellIncidentEdgeSigns[currentCell][slot];
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t neighborCell =
                    (edge.firstCellIndex == currentCell) ? edge.secondCellIndex : edge.firstCellIndex;
                const core::Vector3Double& outwardFromSelf =
                    (edgeSign > 0) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
                const core::Vector3Double& outwardFromNeighbor =
                    (edgeSign > 0) ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst;

                const double selfTowardNeighbor = core::computeDotProduct(velocitySelf, outwardFromSelf);
                const double neighborTowardSelf =
                    core::computeDotProduct(tangentVelocities[neighborCell], outwardFromNeighbor);
                const double edgeLength = planetRadiusMeters * edge.edgeArcRadians;
                const double edgeNormalOutwardSpeed = 0.5 * (selfTowardNeighbor - neighborTowardSelf);
                outwardFluxIntegral += edgeNormalOutwardSpeed * edgeLength;

                const core::Vector3Double edgeTangent = core::computeCrossProduct(selfNormal, outwardFromSelf);
                const core::Vector3Double midpointVelocity =
                    core::scaleVector(core::addVectors(velocitySelf, tangentVelocities[neighborCell]), 0.5);
                circulationIntegral += core::computeDotProduct(midpointVelocity, edgeTangent) * edgeLength;

                const double closingSpeed = selfTowardNeighbor + neighborTowardSelf;
                if (!(closingSpeed > 0.0)) {
                    continue;
                }

                // Continuous asymmetric polarity: denser (more negatively buoyant) plate subducts under the lighter
                // overriding plate without discrete boundary-type switches.
                const double buoyancyDifference = slabNetBuoyancyMass[neighborCell] - buoyancySelf;
                const double polarityWeight =
                    0.5 * (1.0 + std::tanh(buoyancyDifference / polarityBuoyancyScaleKilogramsPerSquareMeter));
                const double edgeClosingFlux = closingSpeed * edgeLength;
                const double edgeSubductionFlux = polarityWeight * edgeClosingFlux;
                totalClosingFlux += edgeClosingFlux;
                polarityWeightedClosingFlux += edgeSubductionFlux;
                if (edgeSubductionFlux > 0.0) {
                    slabDirectionSum =
                        core::addVectors(slabDirectionSum, core::scaleVector(outwardFromSelf, edgeSubductionFlux));
                }
            }

            // Require genuine net horizontal convergence (-div(v) > 0) weighted smoothly by the continuous
            // convergence-vs-shear tensor obliquity so pure strike-slip transforms (|curl(v)| >> |div(v)|) and
            // divergent rifts never subduct, while head-on and oblique subduction zones operate seamlessly.
            const double netConvergenceRate = std::max(0.0, -outwardFluxIntegral / cellArea);
            if (!(netConvergenceRate > 0.0) || !(totalClosingFlux > 0.0) || !(polarityWeightedClosingFlux > 0.0)) {
                continue;
            }
            const double vorticityRate = circulationIntegral / cellArea;
            const double convergenceSquared = netConvergenceRate * netConvergenceRate;
            const double obliquityConvergenceWeight =
                convergenceSquared / std::max(convergenceSquared + vorticityRate * vorticityRate, 1.0e-40);
            const double meanAsymmetricPolarity = std::clamp(polarityWeightedClosingFlux / totalClosingFlux, 0.0, 1.0);
            const double localDamage =
                currentCell < stateInOut.plasticDamage.size()
                    ? std::clamp(static_cast<double>(stateInOut.plasticDamage[currentCell]), 0.0, 1.0)
                    : 0.0;
            const double convergenceActivation =
                netConvergenceRate / (netConvergenceRate + minimumRuptureConvergenceScalePerSecond);
            const double ruptureLocalization =
                std::clamp(localDamage * localDamage + 0.35 * convergenceActivation * convergenceActivation, 0.0, 1.0);
            const double subductionConvergenceRate = subductability * meanAsymmetricPolarity *
                                                     obliquityConvergenceWeight * ruptureLocalization *
                                                     netConvergenceRate;
            if (!(subductionConvergenceRate > 0.0)) {
                continue;
            }

            const double slabNegativeBuoyancy = std::max(0.0, -buoyancySelf);
            if (slabNegativeBuoyancy > 0.0) {
                const double rateFactor = subductionConvergenceRate /
                                          (subductionConvergenceRate + referenceSubductionConvergenceRatePerSecond);
                const double buoyancyFactor =
                    slabNegativeBuoyancy /
                    (slabNegativeBuoyancy + referenceSlabNegativeBuoyancyKilogramsPerSquareMeter);
                rawTrenchDrawdown[currentCell] = -maximumTrenchFlexuralDrawdownMeters * rateFactor * buoyancyFactor;
                if (rateFactor * buoyancyFactor > 0.05) {
                    ++localTrenchCount;
                }
            }

            // Subduct converging mafic crust at the exact net asymmetric convergence rate while preserving a thin
            // baseline oceanic floor so trenches stay deep and clean without stripping undamaged crust to bare mantle.
            const double currentLowerThickness =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[lowerCrustLayerIndex][currentCell]), 0.0);
            const double currentCapThickness =
                std::max(static_cast<double>(stateInOut.layerThicknessMeters[surfaceCapLayerIndex][currentCell]), 0.0);
            const double totalMaficCandidateThickness = currentLowerThickness + currentCapThickness;
            const double excessThicknessFraction =
                totalMaficCandidateThickness > baselineOceanicCrustFloorMeters
                    ? std::clamp((totalMaficCandidateThickness - baselineOceanicCrustFloorMeters) /
                                     totalMaficCandidateThickness,
                                 0.0, 1.0)
                    : 0.0;
            const double rawSubductionFraction =
                -std::expm1(-std::min(subductionRateEfficiencyMultiplier * coarseTrenchResolutionScale *
                                          subductionConvergenceRate * durationSeconds,
                                      60.0));
            const double subductionFraction = rawSubductionFraction * excessThicknessFraction;
            if (!(subductionFraction > 1.0e-12)) {
                continue;
            }

            const double mantleDensity = std::max(inputs.upperMantleDensityKilogramsPerCubicMeter[currentCell], 1.0);
            std::array<double, maximumIndexedSpeciesKey> removedMassBySpecies{};
            std::array<double, maximumIndexedSpeciesKey> removedVolumeBySpecies{};
            std::uint32_t removedSpeciesMask = 0U;

            const auto subductLayerDenseSpecies = [&](std::uint32_t layerIndex, std::uint32_t knownSlot,
                                                      std::vector<StratigraphyCellSpeciesUpdate>& updatesOut) {
                if (!(stateInOut.layerThicknessMeters[layerIndex][currentCell] > 0.0F)) {
                    return;
                }
                const std::uint32_t entryCount =
                    readLayerSpeciesThicknesses(stateInOut, layerIndex, currentCell, entries, knownSlot, true);
                if (entryCount == 0U) {
                    return;
                }
                bool layerModified = false;
                std::uint32_t retainedCount = 0U;
                for (std::uint32_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
                    const std::uint8_t key = entries[entryIndex].speciesKey;
                    const double thickness = entries[entryIndex].thicknessMeters;
                    if (key == 0U || key >= maximumIndexedSpeciesKey || !(thickness > 0.0)) {
                        continue;
                    }
                    const double slabDensity = speciesSubductedSlabDensityKilogramsPerCubicMeter(lookup, key);
                    if (slabDensity > mantleDensity) {
                        const double removedThickness = subductionFraction * thickness;
                        const double keptThickness = std::max(0.0, thickness - removedThickness);
                        const double referenceDensity = std::max(speciesReferenceDensity(lookup, key), 1.0);
                        const double removedVolume = removedThickness * cellArea;
                        const double removedMass = removedVolume * referenceDensity;
                        world::accumulate(localSubductedVolume, removedVolume);
                        world::accumulate(localSubductedMass, removedMass);
                        const std::uint32_t bit = std::uint32_t{1U} << key;
                        if ((removedSpeciesMask & bit) == 0U) {
                            removedSpeciesMask |= bit;
                            removedMassBySpecies[key] = removedMass;
                            removedVolumeBySpecies[key] = removedVolume;
                        } else {
                            removedMassBySpecies[key] += removedMass;
                            removedVolumeBySpecies[key] += removedVolume;
                        }
                        layerModified = true;
                        if (keptThickness > 0.0) {
                            retainedEntries[retainedCount++] = SpeciesThicknessContribution{
                                .speciesKey = key,
                                .thicknessMeters = keptThickness,
                            };
                        }
                    } else {
                        retainedEntries[retainedCount++] = entries[entryIndex];
                    }
                }
                if (layerModified) {
                    commitLayerSpeciesComposition(
                        stateInOut, layerIndex, currentCell,
                        std::span<const SpeciesThicknessContribution>(retainedEntries.data(), retainedCount),
                        updatesOut, knownSlot != invalidStratigraphyInventorySlot);
                }
            };

            subductLayerDenseSpecies(lowerCrustLayerIndex, lowerSlot, localLowerUpdates);
            subductLayerDenseSpecies(surfaceCapLayerIndex, capSlot, localCapUpdates);

            if (removedSpeciesMask == 0U) {
                continue;
            }

            // Project arc emplacement ~180 km inland along the slab descent direction into the overriding plate.
            const core::Vector3Double& selfDirection = surfaceGrid.cellDirections[currentCell];
            const core::Vector3Double tangentSlabDirection =
                core::projectOntoTangentPlane(slabDirectionSum, selfDirection);
            const double directionLength = core::computeVectorLength(tangentSlabDirection);
            core::Vector3Double arcPointDirection = selfDirection;
            if (directionLength > 1.0e-12) {
                const core::Vector3Double unitSlabDirection =
                    core::scaleVector(tangentSlabDirection, 1.0 / directionLength);
                arcPointDirection =
                    core::normalizeVector(core::addVectors(core::scaleVector(selfDirection, cosineArcOffset),
                                                           core::scaleVector(unitSlabDirection, sineArcOffset)));
            }
            const auto arcLocation =
                world::voronoiSphere::locateDelaunayBarycentricWithHint(surfaceGrid, arcPointDirection, hintTriangle);
            std::array<std::uint32_t, maximumArcFootprintCells> arcFootprintCells{};
            std::array<double, maximumArcFootprintCells> arcFootprintWeights{};
            const std::size_t arcFootprintCount = buildArcBeltFootprint(
                surfaceGrid, planetRadiusMeters, meanCellSpacingMeters, arcLocation.vertexCellIndices,
                arcLocation.barycentricWeights, arcFootprintCells, arcFootprintWeights);
            // Mantle-wedge pinching & forearc subduction erosion feedback (Stern 2002; Clift & Vannucchi 2004):
            // thin oceanic overriding plates host a wide asthenospheric mantle wedge for vigorous island-arc growth,
            // while mature thickened continental margins taper net arc retention and recycle more slab mass to mantle.
            double overridingBuoyantCrustThicknessMeters = 0.0;
            for (std::size_t slot = 0U; slot < arcFootprintCount; ++slot) {
                const std::uint32_t targetCell = arcFootprintCells[slot];
                if (targetCell < cellCount) {
                    overridingBuoyantCrustThicknessMeters +=
                        arcFootprintWeights[slot] *
                        std::max(static_cast<double>(stateInOut.layerThicknessMeters[upperCrustLayerIndex][targetCell]),
                                 0.0);
                }
            }
            const double wedgePinchProgress = std::clamp(
                (overridingBuoyantCrustThicknessMeters - mantleWedgePinchOnsetBuoyantThicknessMeters) /
                    (mantleWedgePinchMatureBuoyantThicknessMeters - mantleWedgePinchOnsetBuoyantThicknessMeters),
                0.0, 1.0);
            const double smoothWedgePinch = wedgePinchProgress * wedgePinchProgress * (3.0 - 2.0 * wedgePinchProgress);
            const double effectiveArcMagmatismFraction =
                nascentArcMagmatismMassFraction +
                smoothWedgePinch * (matureContinentalArcMagmatismMassFraction - nascentArcMagmatismMassFraction);
            std::uint32_t remainingMask = removedSpeciesMask;
            while (remainingMask != 0U) {
                const auto speciesKey = static_cast<std::uint8_t>(std::countr_zero(remainingMask));
                remainingMask &= remainingMask - 1U;
                const double speciesRemovedMass = removedMassBySpecies[speciesKey];
                const double speciesRemovedVolume = removedVolumeBySpecies[speciesKey];
                const double arcMass = effectiveArcMagmatismFraction * speciesRemovedMass;
                world::accumulate(localRecycledMass, (1.0 - effectiveArcMagmatismFraction) * speciesRemovedMass);
                world::accumulate(localRecycledVolume, (1.0 - effectiveArcMagmatismFraction) * speciesRemovedVolume);
                emitConservedArcProducts(lookup, speciesKey, arcMass, mantleDensity,
                                         std::span<const std::uint32_t>(arcFootprintCells.data(), arcFootprintCount),
                                         std::span<const double>(arcFootprintWeights.data(), arcFootprintCount),
                                         localArcDeposits, localArcVolume, localArcMass);
            }
        }

        chunkSummaries[chunkIndex] = ConvergentSubductionSummary{
            .subductedCrustVolumeCubicMeters = world::combined(localSubductedVolume),
            .subductedCrustMassKilograms = world::combined(localSubductedMass),
            .mantleRecycledVolumeCubicMeters = world::combined(localRecycledVolume),
            .mantleRecycledMassKilograms = world::combined(localRecycledMass),
            .arcEmplacedVolumeCubicMeters = world::combined(localArcVolume),
            .arcEmplacedMassKilograms = world::combined(localArcMass),
            .activeTrenchCellCount = localTrenchCount,
            .activeArcCellCount = 0U,
        };
    });

    applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex],
                                         chunkLowerUpdates);
    applyStratigraphyMultiSpeciesUpdates(stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex],
                                         chunkCapUpdates);

    // Pass 3: Deterministically bucket-partition and commit conserved offset arc magmatism onto the overriding plate
    // in O(N) parallel passes, preserving exact ascending source-cell summation order (1T == NT bitwise).
    std::size_t totalArcDeposits = 0U;
    for (const auto& chunkDeposits : chunkArcDeposits) {
        totalArcDeposits += chunkDeposits.size();
    }
    if (totalArcDeposits > 0U) {
        constexpr std::array<std::uint32_t, 2> arcTargetLayers{lowerCrustLayerIndex, upperCrustLayerIndex};
        const std::size_t totalBuckets = 2U * chunkCount;
        std::vector<std::uint32_t> chunkBucketCounts(chunkCount * totalBuckets, 0U);

        const auto countSourceChunkBuckets = [&](std::size_t sourceChunk) noexcept {
            std::uint32_t* localCounts = chunkBucketCounts.data() + sourceChunk * totalBuckets;
            for (const auto& deposit : chunkArcDeposits[sourceChunk]) {
                if (deposit.targetCellIndex < cellCount) {
                    const std::size_t bucketIndex =
                        static_cast<std::size_t>(deposit.targetLayerSlot) * chunkCount +
                        (static_cast<std::size_t>(deposit.targetCellIndex) / subductionChunkSize);
                    ++localCounts[bucketIndex];
                }
            }
        };
        if (workQueue != nullptr && chunkCount >= 2U) {
            workQueue->runBatch(chunkCount, countSourceChunkBuckets);
        } else {
            for (std::size_t sourceChunk = 0U; sourceChunk < chunkCount; ++sourceChunk) {
                countSourceChunkBuckets(sourceChunk);
            }
        }

        std::vector<std::size_t> bucketOffsets(totalBuckets + 1U, 0U);
        std::vector<std::size_t> chunkWriteOffsets(chunkCount * totalBuckets, 0U);
        std::size_t validDepositCount = 0U;
        for (std::size_t bucketIndex = 0U; bucketIndex < totalBuckets; ++bucketIndex) {
            bucketOffsets[bucketIndex] = validDepositCount;
            for (std::size_t sourceChunk = 0U; sourceChunk < chunkCount; ++sourceChunk) {
                chunkWriteOffsets[sourceChunk * totalBuckets + bucketIndex] = validDepositCount;
                validDepositCount += chunkBucketCounts[sourceChunk * totalBuckets + bucketIndex];
            }
        }
        bucketOffsets[totalBuckets] = validDepositCount;

        if (validDepositCount > 0U) {
            std::vector<PendingArcDeposit> partitionedDeposits(validDepositCount);
            const auto scatterSourceChunk = [&](std::size_t sourceChunk) noexcept {
                std::size_t* writeOffsets = chunkWriteOffsets.data() + sourceChunk * totalBuckets;
                for (const auto& deposit : chunkArcDeposits[sourceChunk]) {
                    if (deposit.targetCellIndex < cellCount) {
                        const std::size_t bucketIndex =
                            static_cast<std::size_t>(deposit.targetLayerSlot) * chunkCount +
                            (static_cast<std::size_t>(deposit.targetCellIndex) / subductionChunkSize);
                        partitionedDeposits[writeOffsets[bucketIndex]++] = deposit;
                    }
                }
            };
            if (workQueue != nullptr && chunkCount >= 2U) {
                workQueue->runBatch(chunkCount, scatterSourceChunk);
            } else {
                for (std::size_t sourceChunk = 0U; sourceChunk < chunkCount; ++sourceChunk) {
                    scatterSourceChunk(sourceChunk);
                }
            }

            std::array<std::vector<std::vector<StratigraphyCellSpeciesUpdate>>, 2> arcLayerChunkUpdates{};
            arcLayerChunkUpdates[0].resize(chunkCount);
            arcLayerChunkUpdates[1].resize(chunkCount);
            std::vector<std::uint32_t> chunkActiveArcCellCounts(chunkCount, 0U);
            const std::array<const std::vector<std::uint32_t>*, 2> targetLayerInventoryCells{
                &stateInOut.layerMultiSpeciesInventories[lowerCrustLayerIndex].cellIndices,
                &stateInOut.layerMultiSpeciesInventories[upperCrustLayerIndex].cellIndices,
            };

            const auto applyTargetBucket = [&](std::size_t targetBucket) {
                const std::uint32_t beginCell = static_cast<std::uint32_t>(targetBucket * subductionChunkSize);
                const std::uint32_t endCell =
                    static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + subductionChunkSize, cellCount));
                const std::uint32_t localCellCount = endCell - beginCell;
                std::array<std::uint8_t, subductionChunkSize> touchedLocalCells{};
                std::array<std::uint32_t, subductionChunkSize + 1U> cellDepositOffsets{};
                std::array<std::uint32_t, subductionChunkSize> cellDepositWriteCursors{};
                std::array<world::CompensatedSum, maximumIndexedSpeciesKey> speciesVolumeSums{};
                std::array<SpeciesThicknessContribution, maximumIndexedSpeciesKey> cellContributions{};
                std::vector<CompactArcSpeciesDeposit> localOrderedDeposits;
                std::uint32_t localActiveArcCount = 0U;

                for (std::uint32_t layerSlot = 0U; layerSlot < 2U; ++layerSlot) {
                    const std::size_t bucketIndex = static_cast<std::size_t>(layerSlot) * chunkCount + targetBucket;
                    const std::size_t bucketBegin = bucketOffsets[bucketIndex];
                    const std::size_t bucketEnd = bucketOffsets[bucketIndex + 1U];
                    if (bucketBegin == bucketEnd) {
                        continue;
                    }

                    std::fill(cellDepositOffsets.begin(), cellDepositOffsets.begin() + localCellCount + 1U, 0U);
                    for (std::size_t depositIndex = bucketBegin; depositIndex < bucketEnd; ++depositIndex) {
                        const std::uint32_t localCell = partitionedDeposits[depositIndex].targetCellIndex - beginCell;
                        ++cellDepositOffsets[localCell + 1U];
                    }
                    for (std::uint32_t localCell = 0U; localCell < localCellCount; ++localCell) {
                        cellDepositOffsets[localCell + 1U] += cellDepositOffsets[localCell];
                        cellDepositWriteCursors[localCell] = cellDepositOffsets[localCell];
                    }

                    localOrderedDeposits.resize(bucketEnd - bucketBegin);
                    for (std::size_t depositIndex = bucketBegin; depositIndex < bucketEnd; ++depositIndex) {
                        const auto& deposit = partitionedDeposits[depositIndex];
                        const std::uint32_t localCell = deposit.targetCellIndex - beginCell;
                        localOrderedDeposits[cellDepositWriteCursors[localCell]++] = CompactArcSpeciesDeposit{
                            .speciesKey = deposit.speciesKey,
                            .volumeCubicMeters = deposit.volumeCubicMeters,
                        };
                    }

                    const std::uint32_t layerIndex = arcTargetLayers[layerSlot];
                    const auto& inventoryCells = *targetLayerInventoryCells[layerSlot];
                    std::size_t inventoryCursor = findStratigraphyInventoryCursorStart(inventoryCells, beginCell);
                    auto& localUpdates = arcLayerChunkUpdates[layerSlot][targetBucket];

                    for (std::uint32_t localCell = 0U; localCell < localCellCount; ++localCell) {
                        const std::uint32_t cellBegin = cellDepositOffsets[localCell];
                        const std::uint32_t cellEnd = cellDepositOffsets[localCell + 1U];
                        if (cellBegin == cellEnd) {
                            continue;
                        }
                        const std::uint32_t targetCell = beginCell + localCell;
                        const double cellArea = cellAreas[targetCell];
                        if (!(cellArea > 0.0)) {
                            continue;
                        }

                        std::uint32_t activeSpeciesMask = 0U;
                        for (std::uint32_t slot = cellBegin; slot < cellEnd; ++slot) {
                            const auto& entry = localOrderedDeposits[slot];
                            if (entry.speciesKey == 0U || entry.speciesKey >= maximumIndexedSpeciesKey) {
                                continue;
                            }
                            const std::uint32_t bit = std::uint32_t{1U} << entry.speciesKey;
                            if ((activeSpeciesMask & bit) == 0U) {
                                activeSpeciesMask |= bit;
                                speciesVolumeSums[entry.speciesKey] = {};
                            }
                            world::accumulate(speciesVolumeSums[entry.speciesKey], entry.volumeCubicMeters);
                        }

                        std::uint32_t contributionCount = 0U;
                        std::uint32_t remainingMask = activeSpeciesMask;
                        while (remainingMask != 0U) {
                            const auto speciesKey = static_cast<std::uint8_t>(std::countr_zero(remainingMask));
                            remainingMask &= remainingMask - 1U;
                            const double thicknessMeters = world::combined(speciesVolumeSums[speciesKey]) / cellArea;
                            if (thicknessMeters > 0.0 && contributionCount < maximumIndexedSpeciesKey) {
                                cellContributions[contributionCount++] = SpeciesThicknessContribution{
                                    .speciesKey = speciesKey,
                                    .thicknessMeters = thicknessMeters,
                                };
                            }
                        }

                        if (contributionCount > 0U) {
                            const double existingThickness = std::max(
                                static_cast<double>(stateInOut.layerThicknessMeters[layerIndex][targetCell]), 0.0);
                            const std::uint32_t existingSlot =
                                advanceStratigraphyInventoryCursor(inventoryCells, inventoryCursor, targetCell);
                            mixLayerMultiSpeciesCompositionIntoBuffer(stateInOut, layerIndex, targetCell,
                                                                      existingThickness,
                                                                      std::span<const SpeciesThicknessContribution>(
                                                                          cellContributions.data(), contributionCount),
                                                                      localUpdates, existingSlot, true);
                            if (touchedLocalCells[localCell] == 0U) {
                                touchedLocalCells[localCell] = 1U;
                                ++localActiveArcCount;
                            }
                        }
                    }
                }
                chunkActiveArcCellCounts[targetBucket] = localActiveArcCount;
            };

            if (workQueue != nullptr && chunkCount >= 2U) {
                workQueue->runBatch(chunkCount, applyTargetBucket);
            } else {
                for (std::size_t targetBucket = 0U; targetBucket < chunkCount; ++targetBucket) {
                    applyTargetBucket(targetBucket);
                }
            }

            for (std::uint32_t count : chunkActiveArcCellCounts) {
                summary.activeArcCellCount += count;
            }
            for (std::uint32_t layerSlot = 0U; layerSlot < 2U; ++layerSlot) {
                applyStratigraphyMultiSpeciesUpdates(
                    stateInOut.layerMultiSpeciesInventories[arcTargetLayers[layerSlot]],
                    arcLayerChunkUpdates[layerSlot]);
            }
        }
    }

    // Smooth raw flexural trench drawdown across 2 elastic plate flexural half-widths (Turcotte & Schubert 2014 §3.16)
    // and enforce exact spherical area-weighted zero mean before adding to dynamic relief.
    if (trenchFlexuralDrawdownMetersOut != nullptr) {
        std::vector<double> smoothedDrawdown = rawTrenchDrawdown;
        std::vector<double> scratchDrawdown(cellCount, 0.0);
        constexpr std::uint32_t flexuralSmoothingPasses = 2U;
        for (std::uint32_t pass = 0U; pass < flexuralSmoothingPasses; ++pass) {
            dispatchSubductionChunks(
                cellCount, workQueue, [&](std::size_t /*chunkIndex*/, std::size_t begin, std::size_t end) noexcept {
                    for (std::size_t index = begin; index < end; ++index) {
                        const auto currentCell = static_cast<std::uint32_t>(index);
                        const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[currentCell];
                        double neighborSum = 0.0;
                        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                            const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[currentCell][slot];
                            const auto& edge = surfaceGrid.edges[edgeIndex];
                            const std::uint32_t neighborCell =
                                (edge.firstCellIndex == currentCell) ? edge.secondCellIndex : edge.firstCellIndex;
                            neighborSum += smoothedDrawdown[neighborCell];
                        }
                        const double neighborMean =
                            neighborCount > 0U ? (neighborSum / static_cast<double>(neighborCount)) : 0.0;
                        scratchDrawdown[currentCell] = 0.5 * smoothedDrawdown[currentCell] + 0.5 * neighborMean;
                    }
                });
            smoothedDrawdown.swap(scratchDrawdown);
        }

        world::CompensatedSum weightedSum{};
        world::CompensatedSum solidAngleSum{};
        for (std::uint32_t currentCell = 0U; currentCell < cellCount; ++currentCell) {
            const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[currentCell];
            world::accumulate(weightedSum, solidAngle * smoothedDrawdown[currentCell]);
            world::accumulate(solidAngleSum, solidAngle);
        }
        const double totalSolidAngle = world::combined(solidAngleSum);
        const double meanDrawdown = totalSolidAngle > 0.0 ? (world::combined(weightedSum) / totalSolidAngle) : 0.0;
        for (std::uint32_t currentCell = 0U; currentCell < cellCount; ++currentCell) {
            (*trenchFlexuralDrawdownMetersOut)[currentCell] = smoothedDrawdown[currentCell] - meanDrawdown;
        }
    }

    world::CompensatedSum totalSubductedVolume{};
    world::CompensatedSum totalSubductedMass{};
    world::CompensatedSum totalRecycledVolume{};
    world::CompensatedSum totalRecycledMass{};
    world::CompensatedSum totalArcVolume{};
    world::CompensatedSum totalArcMass{};
    for (const auto& chunkSummary : chunkSummaries) {
        world::accumulate(totalSubductedVolume, chunkSummary.subductedCrustVolumeCubicMeters);
        world::accumulate(totalSubductedMass, chunkSummary.subductedCrustMassKilograms);
        world::accumulate(totalRecycledVolume, chunkSummary.mantleRecycledVolumeCubicMeters);
        world::accumulate(totalRecycledMass, chunkSummary.mantleRecycledMassKilograms);
        world::accumulate(totalArcVolume, chunkSummary.arcEmplacedVolumeCubicMeters);
        world::accumulate(totalArcMass, chunkSummary.arcEmplacedMassKilograms);
        summary.activeTrenchCellCount += chunkSummary.activeTrenchCellCount;
    }
    summary.subductedCrustVolumeCubicMeters = world::combined(totalSubductedVolume);
    summary.subductedCrustMassKilograms = world::combined(totalSubductedMass);
    summary.mantleRecycledVolumeCubicMeters = world::combined(totalRecycledVolume);
    summary.mantleRecycledMassKilograms = world::combined(totalRecycledMass);
    summary.arcEmplacedVolumeCubicMeters = world::combined(totalArcVolume);
    summary.arcEmplacedMassKilograms = world::combined(totalArcMass);
    return summary;
}

} // namespace derivean::simulation::crustalSurface
