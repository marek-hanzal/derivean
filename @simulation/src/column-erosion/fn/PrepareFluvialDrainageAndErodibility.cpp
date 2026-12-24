#include "column-erosion/fn/PrepareFluvialDrainageAndErodibility.hpp"

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/fn/EvaluateColumnHydrologicDrainage.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnErosion::detail {

bool prepareFluvialDrainageAndErodibility(const planetColumns::PlanetColumns& columns,
                                          const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                          const columnHydrosphere::HydrosphereErosionClimateContext& climateContext,
                                          std::size_t cellChunkSize, ColumnErosionWorkspace& workspace,
                                          core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const bool hasImpactFluence = columns.impactCraters.cellImpactFluencePerSquareKilometer.size() == cellCount;
    const double gravityScale = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.0) /
                                referenceSurfaceGravityMetersPerSecondSquared;
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double waterLoadFactor = waterDensity / planetColumns::referenceMantleDensityKilogramsPerCubicMeter;

    // 1. Evaluate unloaded bedrock elevation, effective hydraulic surface, Budyko net runoff surplus, and erodibility.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localHasRunoff = 0U;
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const double waterMass = columns.waterMassKilograms[cellIndex];
                const bool isSubmerged = waterMass > 0.0;
                const double waterDepth = isSubmerged ? (waterMass / (cellArea * waterDensity)) : 0.0;
                workspace.unloadedBedrockElevationMeters[cellIndex] =
                    columns.elevationMeters[cellIndex] + waterLoadFactor * waterDepth;
                workspace.effectiveSurfaceElevationMeters[cellIndex] = columns.elevationMeters[cellIndex] + waterDepth;
                workspace.incomingSedimentBasaltKilograms[cellIndex] = 0.0;
                workspace.incomingSedimentFelsicKilograms[cellIndex] = 0.0;
                workspace.incomingSedimentEnergyJoules[cellIndex] = 0.0;
                workspace.deltaBasaltKilograms[cellIndex] = 0.0;
                workspace.deltaFelsicKilograms[cellIndex] = 0.0;
                workspace.deltaCrustEnergyJoules[cellIndex] = 0.0;
                workspace.catchmentAreaSquareMeters[cellIndex] = cellArea;
                workspace.sortedCellIndices[cellIndex] = cellIndex;

                double netRunoff = 0.0;
                double effectiveErodibility = 0.0;
                if (!isSubmerged && climateContext.subBoilingMask[cellIndex] != 0U) {
                    const double competence = columnImpacts::computeColumnSolidCrustCompetence(columns, cellIndex);
                    const double unfrozenFactor = math::evaluateSmoothStep(fluvialFrozenRunoffLowerTemperatureKelvin,
                                                                           fluvialFrozenRunoffUpperTemperatureKelvin,
                                                                           columns.surfaceTemperatureKelvin[cellIndex]);
                    if (competence > 0.0 && unfrozenFactor > 0.0) {
                        const double grossPrecipitation =
                            std::max(0.0, climateContext.grossPrecipitationMetersPerSecond[cellIndex]);
                        const double potentialEvaporation =
                            std::max(0.0, climateContext.potentialEvaporationMetersPerSecond[cellIndex]);
                        if (grossPrecipitation > 0.0) {
                            const double aridityIndex = std::clamp(
                                potentialEvaporation /
                                    std::max(grossPrecipitation,
                                             columnHydrosphere::budykoAridityDenominatorFloorMetersPerSecond),
                                0.0, columnHydrosphere::maximumBudykoAridityIndex);
                            const double evaporativeIndex =
                                columnHydrosphere::evaluateBudykoEvaporativeIndex(aridityIndex);
                            netRunoff = grossPrecipitation * (1.0 - evaporativeIndex) * unfrozenFactor;
                        }
                        const auto geometry = evaluateColumnSilicateErosionGeometry(columns, cellIndex, cellArea);
                        if (geometry.erodibleSilicateMassKilograms > 0.0 && geometry.silicateExposureFraction > 0.0) {
                            const double damage = std::clamp(columns.brittleDamage[cellIndex], 0.0, 1.0);
                            const double regolith = hasImpactFluence
                                                        ? crustalImpacts::computeVertexGardenedRegolithStrength(
                                                              columns.impactCraters, cellIndex)
                                                        : 0.0;
                            const double lithologyFactor =
                                fluvialMaficErodibilityBaseFactor +
                                fluvialFelsicErodibilityContrastGain * geometry.felsicSilicateFraction;
                            const double structuralFactor = 1.0 + fluvialBrittleDamageErodibilityGain * damage +
                                                            fluvialRegolithErodibilityGain * regolith;
                            const double keelRatio = std::clamp(columns.cratonicKeelThicknessMeters[cellIndex] /
                                                                    fluvialCratonicKeelResistanceScaleMeters,
                                                                0.0, 1.0);
                            const double keelResistanceDenominator =
                                1.0 + fluvialCratonicKeelResistanceGain * keelRatio;
                            effectiveErodibility = (fluvialReferenceErodibilityMetersPerSecond * gravityScale *
                                                    competence * unfrozenFactor * geometry.silicateExposureFraction *
                                                    structuralFactor * lithologyFactor) /
                                                   keelResistanceDenominator;
                        }
                    }
                }
                workspace.netRunoffSurplusMetersPerSecond[cellIndex] = netRunoff;
                workspace.runoffDischargeCubicMetersPerSecond[cellIndex] = cellArea * netRunoff;
                workspace.fluvialEffectiveErodibilityMetersPerSecond[cellIndex] = effectiveErodibility;
                if (netRunoff > 0.0) {
                    localHasRunoff = 1U;
                }
            }
            workspace.chunkActiveFlags[chunkIndex] = localHasRunoff;
        });

    bool anyActiveRunoff = false;
    for (const std::uint8_t flag : workspace.chunkActiveFlags) {
        if (flag != 0U) {
            anyActiveRunoff = true;
            break;
        }
    }
    if (!anyActiveRunoff) {
        return false;
    }

    // 2. Resolve strict steepest-descent DAG edges over effective hydraulic surface elevation.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                const double selfElevation = workspace.effectiveSurfaceElevationMeters[cellIndex];
                std::uint32_t bestReceiver = cellIndex;
                double bestSlope = 0.0;
                double bestReceiverElevation = selfElevation;
                double bestDistance = 1.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                const std::size_t baseSlot = static_cast<std::size_t>(cellIndex) * 6U;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = compactGeometry.cellIncidentNeighbors[baseSlot + slot];
                    const double neighborElevation = workspace.effectiveSurfaceElevationMeters[neighborIndex];
                    if (!((selfElevation - neighborElevation) > minimumFluvialRoutingElevationDropMeters)) {
                        continue;
                    }
                    const double distance = compactGeometry.cellIncidentCenterDistancesMeters[baseSlot + slot];
                    const double slope = (selfElevation - neighborElevation) / distance;
                    if (slope > bestSlope || (slope == bestSlope && (neighborElevation < bestReceiverElevation ||
                                                                     (neighborElevation == bestReceiverElevation &&
                                                                      neighborIndex < bestReceiver)))) {
                        bestSlope = slope;
                        bestReceiver = neighborIndex;
                        bestReceiverElevation = neighborElevation;
                        bestDistance = distance;
                    }
                }
                workspace.downslopeReceiverCellIndices[cellIndex] = bestReceiver;
                workspace.downslopeCenterDistancesMeters[cellIndex] = bestDistance;
            }
        });

    std::sort(workspace.sortedCellIndices.begin(), workspace.sortedCellIndices.end(),
              [&](std::uint32_t leftCell, std::uint32_t rightCell) noexcept {
                  const double leftElevation = workspace.effectiveSurfaceElevationMeters[leftCell];
                  const double rightElevation = workspace.effectiveSurfaceElevationMeters[rightCell];
                  return (leftElevation > rightElevation) || (leftElevation == rightElevation && leftCell > rightCell);
              });
    return true;
}

} // namespace derivean::simulation::columnErosion::detail
