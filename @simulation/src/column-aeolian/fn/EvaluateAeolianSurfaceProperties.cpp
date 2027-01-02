// Cohesive aeolian surface property evaluator and active subaerial + 1-ring halo set builder (263 lines).
#include "column-aeolian/fn/ColumnAeolianTransportSteps.hpp"

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/fn/EvaluateAeolianMoistureAndBedformLaws.hpp"
#include "column-aeolian/fn/EvaluateAeolianSubaerialExposure.hpp"
#include "column-biosphere/fn/EvaluateColumnVegetationTraits.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/fn/EvaluateImpactGardenedRegolith.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicActiveSetCompaction.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::simulation::columnAeolian::detail {

void resizeColumnAeolianWorkspace(ColumnAeolianWorkspace& workspace, std::uint32_t cellCount, std::size_t edgeCount,
                                  std::size_t cellChunkCount, std::size_t edgeChunkCount) {
    if (workspace.cellErodibilityFactor.size() != cellCount) {
        workspace.cellErodibilityFactor.resize(cellCount);
        workspace.cellSolidCompetence.resize(cellCount);
        workspace.cellSubaerialExposure.resize(cellCount);
        workspace.cellDonorLimiter.resize(cellCount);
        workspace.cellDonorSurfaceSpecificEnthalpyJoulesPerKilogram.resize(cellCount);
        workspace.cellDonorSoilStripRatio.resize(cellCount);
        workspace.cellDonorCoverStripRatio.resize(cellCount);
        workspace.cellDonorFelsicFraction.resize(cellCount);
    }
    if (workspace.edgeRawSignedMassKilograms.size() != edgeCount) {
        workspace.edgeRawSignedMassKilograms.resize(edgeCount);
        workspace.edgeTransfers.resize(edgeCount);
    }
    if (workspace.chunkMaximumFluxRatePerSecond.size() != cellChunkCount) {
        workspace.chunkMaximumFluxRatePerSecond.resize(cellChunkCount);
        workspace.chunkSubaerialSolidAngleSteradians.resize(cellChunkCount);
        workspace.chunkTotalSolidAngleSteradians.resize(cellChunkCount);
    }
    if (workspace.chunkTransportedMassKilograms.size() < edgeChunkCount) {
        workspace.chunkTransportedMassKilograms.resize(edgeChunkCount);
    }
}

bool buildAeolianActiveSubaerialIndexSets(const planetColumns::PlanetColumns& columns,
                                          const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                          std::size_t cellChunkSize, std::size_t edgeChunkSize,
                                          ColumnAeolianWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    if (cellCount == 0U || edgeCount == 0U) {
        workspace.activeSubaerialCellIndices.clear();
        workspace.activeSubaerialEdgeIndices.clear();
        return false;
    }

    workspace.cellIsSubaerialExposedFlags.resize(cellCount);
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const bool exposedAndSolid = (workspace.cellSubaerialExposure[cellIndex] > 0.0) &&
                                             (workspace.cellSolidCompetence[cellIndex] > 0.0);
                workspace.cellIsSubaerialExposedFlags[cellIndex] = exposedAndSolid ? 1U : 0U;
            }
        });

    const planetColumns::ActiveSetCompactionSummary compaction = planetColumns::buildActiveEdgesAndHaloIndexSets(
        grid, &compactGeometry, workspace.cellIsSubaerialExposedFlags, cellChunkSize, edgeChunkSize,
        workspace.edgeIsActiveSubaerialFlags, workspace.cellIsActiveSubaerialOrHaloFlags,
        workspace.compactionChunkCounts, workspace.compactionChunkOffsets, workspace.activeSubaerialCellIndices,
        workspace.activeSubaerialEdgeIndices, workQueue);
    return compaction.useActiveSet && !workspace.activeSubaerialCellIndices.empty() &&
           !workspace.activeSubaerialEdgeIndices.empty();
}

AeolianSurfacePropertiesSummary refreshAeolianSurfacePropertiesAndAbrasionMetrics(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    double seaLevelElevationMeters, bool useAuthoritativeSpatialWater,
    double localSubaerialMacroDiffusivitySquareMetersPerSecond, bool computeStabilityAndSolidAngleMetrics,
    std::size_t cellChunkSize, ColumnAeolianWorkspace& workspace, core::WorkQueue* workQueue, bool activeSubsetOnly) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t itemCount =
        activeSubsetOnly ? workspace.activeSubaerialCellIndices.size() : static_cast<std::size_t>(cellCount);
    if (itemCount == 0U) {
        return {};
    }
    const std::size_t dispatchChunkSize =
        activeSubsetOnly ? planetColumns::chooseDeterministicColumnChunkSize(itemCount) : cellChunkSize;
    const std::uint32_t* activeCellsPointer = activeSubsetOnly ? workspace.activeSubaerialCellIndices.data() : nullptr;
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    const bool hasImpactFluence = columns.impactCraters.cellImpactFluencePerSquareKilometer.size() == cellCount;

    constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double ironDensity = planetColumns::referenceIronDensityKilogramsPerCubicMeter;
    constexpr double inverseBasaltDensity = 1.0 / basaltDensity;
    constexpr double inverseFelsicDensity = 1.0 / felsicDensity;
    constexpr double inverseIronDensity = 1.0 / ironDensity;
    constexpr double basaltBuoyancyFactor = (mantleDensity - basaltDensity) / mantleDensity;
    constexpr double felsicBuoyancyFactor = (mantleDensity - felsicDensity) / mantleDensity;

    // Evaluates per-column solid competence, subaerial ocean-freeboard exposure, silicate-only regolith armoring,
    // unburied impact-gardened regolith factor, nonnegative elevation sensitivity d(elevation)/d(silicateMass) > 0,
    // and (before substep 0) explicit diffusion stability rate and global subaerial solid-angle totals.
    planetColumns::dispatchDeterministicChunks(
        itemCount, dispatchChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumRate = 0.0;
            world::CompensatedSum localSubaerialSolidAngle{};
            world::CompensatedSum localTotalSolidAngle{};
            for (std::size_t itemPosition = beginIndex; itemPosition < endIndex; ++itemPosition) {
                const auto columnIndex =
                    activeSubsetOnly ? activeCellsPointer[itemPosition] : static_cast<std::uint32_t>(itemPosition);
                double subaerialExposure = 1.0;
                if (useAuthoritativeSpatialWater) {
                    if (columns.waterMassKilograms[columnIndex] > 0.0) {
                        subaerialExposure = 0.0;
                    } else {
                        // Dry sub-zero basins with no adjacent wet column keep full 1.0 subaerial exposure; dry
                        // shoreline columns bordering a wet basin apply the Hermite coastal freeboard taper against
                        // that neighboring basin's actual water surface elevation.
                        double maximumAdjacentWaterSurface = -std::numeric_limits<double>::infinity();
                        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
                        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                            const std::uint32_t neighborIndex = grid.cellNeighborIndices[columnIndex][slot];
                            if (neighborIndex < cellCount && columns.waterMassKilograms[neighborIndex] > 0.0) {
                                const double neighborArea = std::max(grid.cellAreasSquareMeters[neighborIndex], 1.0);
                                const double neighborDepth =
                                    columns.waterMassKilograms[neighborIndex] /
                                    (neighborArea * planetColumns::referenceWaterDensityKilogramsPerCubicMeter);
                                maximumAdjacentWaterSurface =
                                    std::max(maximumAdjacentWaterSurface,
                                             columns.elevationMeters[neighborIndex] + neighborDepth);
                            }
                        }
                        subaerialExposure = computeSubaerialShorelineExposureFactor(
                            columns.elevationMeters[columnIndex], maximumAdjacentWaterSurface);
                    }
                } else {
                    subaerialExposure = computeSubaerialShorelineExposureFactor(columns.elevationMeters[columnIndex],
                                                                                seaLevelElevationMeters);
                }
                const double competence = columnImpacts::computeColumnSolidCrustCompetence(columns, columnIndex);
                workspace.cellSubaerialExposure[columnIndex] = subaerialExposure;
                workspace.cellSolidCompetence[columnIndex] = competence;
                if (computeStabilityAndSolidAngleMetrics) {
                    const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                    world::accumulate(localSubaerialSolidAngle, solidAngle * subaerialExposure);
                    world::accumulate(localTotalSolidAngle, solidAngle);
                }

                if (!(competence > 0.0) || !(subaerialExposure > 0.0)) {
                    workspace.cellErodibilityFactor[columnIndex] = 0.0;
                    continue;
                }

                const double basaltMass = columns.basaltMassKilograms[columnIndex];
                const double felsicMass = columns.felsicMassKilograms[columnIndex];
                const double surfaceIronMass = columns.surfaceIronMassKilograms[columnIndex];
                const double silicateMass = basaltMass + felsicMass;
                if (!(silicateMass > 0.0)) {
                    workspace.cellErodibilityFactor[columnIndex] = 0.0;
                    continue;
                }
                const double silicateVolume = basaltMass * inverseBasaltDensity + felsicMass * inverseFelsicDensity;
                if (!(silicateVolume > 0.0)) {
                    workspace.cellErodibilityFactor[columnIndex] = 0.0;
                    continue;
                }
                const double totalCrustVolume = silicateVolume + surfaceIronMass * inverseIronDensity;
                const double silicateExposureFraction =
                    totalCrustVolume > 0.0 ? std::clamp(silicateVolume / totalCrustVolume, 0.0, 1.0) : 0.0;
                const double damageBoost =
                    aeolianBrittleDamageErodibilityGain * std::clamp(columns.brittleDamage[columnIndex], 0.0, 1.0);
                const double regolithFactor =
                    hasImpactFluence
                        ? crustalImpacts::computeVertexGardenedRegolithStrength(columns.impactCraters, columnIndex)
                        : 0.0;
                const double rawErodibility =
                    competence * subaerialExposure * silicateExposureFraction *
                    (1.0 + damageBoost + aeolianRegolithFluenceErodibilityGain * regolithFactor);
                double erodibility = rawErodibility;
                if (columns.parameters.enableBiosphere) {
                    const double biomassDensity =
                        columnBiosphere::computeColumnVegetationCarbonDensityKilogramsPerSquareMeter(columns,
                                                                                                     columnIndex);
                    if (biomassDensity > 0.0) {
                        const double leafAreaIndex =
                            columnBiosphere::evaluateColumnVegetationTraits(biomassDensity).leafAreaIndex;
                        const double stressRatio = evaluateAeolianVegetationStressRatio(leafAreaIndex);
                        erodibility *= stressRatio * stressRatio * stressRatio;
                    }
                }
                workspace.cellErodibilityFactor[columnIndex] = erodibility;

                if (!computeStabilityAndSolidAngleMetrics ||
                    !(localSubaerialMacroDiffusivitySquareMetersPerSecond > 0.0) || !(erodibility > 0.0)) {
                    continue;
                }

                // Strictly positive Airy elevation sensitivity d(elevation)/d(silicateMass) > 0 guarantees
                // parabolic diffusion stability across all metallic iron fractions because dense iron lag remains
                // immobile.
                const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                const double basaltSilicateFraction = std::clamp(basaltMass / silicateMass, 0.0, 1.0);
                const double felsicSilicateFraction = std::max(0.0, 1.0 - basaltSilicateFraction);
                const double elevationSensitivityMetersPerKilogram =
                    (basaltSilicateFraction * (basaltBuoyancyFactor * inverseBasaltDensity) +
                     felsicSilicateFraction * (felsicBuoyancyFactor * inverseFelsicDensity)) /
                    cellArea;
                if (!(elevationSensitivityMetersPerKilogram > 0.0)) {
                    workspace.cellErodibilityFactor[columnIndex] = 0.0;
                    continue;
                }
                const double silicateDensity = silicateMass / silicateVolume;

                double geometricConductanceSum = 0.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[columnIndex][slot];
                    geometricConductanceSum += edgeMetricsPointer[edgeIndex].edgeLengthOverCenterDistance;
                }
                const double elevationDiffusionRatePerSecond =
                    localSubaerialMacroDiffusivitySquareMetersPerSecond * erodibility * silicateDensity *
                    elevationSensitivityMetersPerKilogram * geometricConductanceSum;
                const double volumetricDiffusionRatePerSecond =
                    (localSubaerialMacroDiffusivitySquareMetersPerSecond * erodibility * geometricConductanceSum) /
                    cellArea;
                localMaximumRate = std::max(
                    localMaximumRate, std::max(elevationDiffusionRatePerSecond, volumetricDiffusionRatePerSecond));
            }
            if (computeStabilityAndSolidAngleMetrics) {
                workspace.chunkMaximumFluxRatePerSecond[chunkIndex] = localMaximumRate;
                workspace.chunkSubaerialSolidAngleSteradians[chunkIndex] = world::combined(localSubaerialSolidAngle);
                workspace.chunkTotalSolidAngleSteradians[chunkIndex] = world::combined(localTotalSolidAngle);
            }
        });

    AeolianSurfacePropertiesSummary propertiesSummary{};
    if (!computeStabilityAndSolidAngleMetrics) {
        return propertiesSummary;
    }

    const double totalSolidAngle = planetColumns::sumDeterministicChunkTotals(workspace.chunkTotalSolidAngleSteradians);
    const double subaerialSolidAngle =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkSubaerialSolidAngleSteradians);
    propertiesSummary.subaerialSolidAngleFraction =
        totalSolidAngle > 0.0 ? std::clamp(subaerialSolidAngle / totalSolidAngle, 0.0, 1.0) : 0.0;
    double maximumFluxRatePerSecond = 0.0;
    for (const double chunkRate : workspace.chunkMaximumFluxRatePerSecond) {
        maximumFluxRatePerSecond = std::max(maximumFluxRatePerSecond, chunkRate);
    }
    propertiesSummary.maximumFluxRatePerSecond = maximumFluxRatePerSecond;
    return propertiesSummary;
}

} // namespace derivean::simulation::columnAeolian::detail
