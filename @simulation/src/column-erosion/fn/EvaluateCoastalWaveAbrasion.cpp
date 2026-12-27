#include "column-erosion/fn/EvaluateCoastalWaveAbrasion.hpp"

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-erosion/fn/ApplyCoastalEdgeAbrasionTransfers.hpp"
#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "column-erosion/fn/EvaluateColumnLithologyErodibility.hpp"
#include "column-erosion/fn/EvaluateSurfaceErosionLaws.hpp"
#include "column-hydrosphere/constant/OceanWindWaveConstants.hpp"
#include "column-hydrosphere/fn/EvaluateOceanWindAndFetch.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace derivean::simulation::columnErosion {

CoastalAbrasionStepResult evaluateCoastalWaveAbrasion(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    double midpointElapsedSeconds, double durationSeconds, std::size_t cellChunkSize, std::size_t edgeChunkSize,
    ColumnErosionWorkspace& workspace, core::WorkQueue* workQueue,
    const columnClimate::TwoDimensionalSurfaceWindField* precomputedSurfaceWindField) {
    CoastalAbrasionStepResult result{};
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0) ||
        !(columns.atmosphere.meanMolarMassKilogramsPerMole > 0.0) || !(durationSeconds > 0.0) || cellCount == 0U ||
        edgeCount == 0U) {
        return result;
    }

    const bool hasPrecomputedWind = precomputedSurfaceWindField != nullptr &&
                                    precomputedSurfaceWindField->windSpeedTenMetersPerSecond.size() == cellCount;
    const auto coastalWaves =
        hasPrecomputedWind
            ? columnHydrosphere::evaluateCoastalOceanWindAndFetch(columns, *precomputedSurfaceWindField, workQueue)
            : columnHydrosphere::evaluateCoastalOceanWindAndFetch(columns, midpointElapsedSeconds, workQueue);
    if (!coastalWaves.hasAnyWindWaves || coastalWaves.columnSamples.size() != cellCount) {
        return result;
    }

    const auto& grid = *columns.grid;
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    const double gravity = std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
    constexpr double waterDensity = planetColumns::referenceWaterDensityKilogramsPerCubicMeter;

    // 1. Precompute dry-shoreline normalized per-edge wave-refraction exposure and lowest adjacent storm wave base.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                if (columns.waterMassKilograms[cellIndex] > 0.0) {
                    workspace.cellWetNeighborFraction[cellIndex] = 0.0;
                    workspace.cellCoastalPerEdgeExposureFactor[cellIndex] = 0.0;
                    workspace.cellLowestAdjacentWetElevationMeters[cellIndex] = std::numeric_limits<double>::infinity();
                    continue;
                }
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                std::uint32_t wetNeighborCount = 0U;
                double lowestWaveBaseElevation = std::numeric_limits<double>::infinity();
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = grid.cellNeighborIndices[cellIndex][slot];
                    if (neighborIndex < cellCount && columns.waterMassKilograms[neighborIndex] > 0.0) {
                        ++wetNeighborCount;
                        const double neighborArea = std::max(grid.cellAreasSquareMeters[neighborIndex], 1.0);
                        const double neighborWaterDepth =
                            columns.waterMassKilograms[neighborIndex] / (neighborArea * waterDensity);
                        const double neighborSeaLevel = columns.elevationMeters[neighborIndex] + neighborWaterDepth;
                        const double neighborWaveBase = std::max(columns.elevationMeters[neighborIndex],
                                                                 neighborSeaLevel - coastalWaveBaseDepthMeters);
                        lowestWaveBaseElevation = std::min(lowestWaveBaseElevation, neighborWaveBase);
                    }
                }
                const double wetNeighborFraction =
                    neighborCount > 0U ? (static_cast<double>(wetNeighborCount) / static_cast<double>(neighborCount))
                                       : 0.0;
                workspace.cellWetNeighborFraction[cellIndex] = wetNeighborFraction;
                // Normalize total cell wave-refraction exposure by the unidirectional windward-projected edge sum
                // (1 + 0.25 * (wetNeighborCount - 1), matching sum_k (0.15 + 0.85 * max(0, cos phi_k)^2) across 1..6
                // Voronoi edges): yields monotonic ~1.4-1.55x headland/island focusing (Sunamura 1992; Anderson et al.
                // 1999) under matched windward fetch while eliminating both 8x multi-edge double-counting and leeward
                // over-dilution.
                const double totalCellExposure =
                    coastalOpenExposureBaseFactor + coastalOpenExposureGain * wetNeighborFraction;
                const double effectiveProjectedEdges =
                    wetNeighborCount > 0U ? (1.0 + 0.25 * static_cast<double>(wetNeighborCount - 1U)) : 1.0;
                workspace.cellCoastalPerEdgeExposureFactor[cellIndex] =
                    wetNeighborCount > 0U ? (totalCellExposure / effectiveProjectedEdges) : 0.0;
                workspace.cellLowestAdjacentWetElevationMeters[cellIndex] = lowestWaveBaseElevation;
            }
        });

    // 2. Evaluate raw wave-power-driven coastal cliff abrasion across every wet-dry shoreline edge (+ = first ->
    // second).
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                workspace.edgeRawRetreatMeters[edgeIndex] = 0.0;
                const auto& metrics = edgeMetricsPointer[edgeIndex];
                const bool firstIsWet = columns.waterMassKilograms[metrics.firstCellIndex] > 0.0;
                const bool secondIsWet = columns.waterMassKilograms[metrics.secondCellIndex] > 0.0;
                if (firstIsWet == secondIsWet) {
                    continue;
                }

                const bool firstIsLand = !firstIsWet;
                const std::uint32_t landCell = firstIsLand ? metrics.firstCellIndex : metrics.secondCellIndex;
                const std::uint32_t wetCell = firstIsLand ? metrics.secondCellIndex : metrics.firstCellIndex;
                const double bedrockElevationDrop =
                    columns.elevationMeters[landCell] - columns.elevationMeters[wetCell];
                if (!(bedrockElevationDrop > 1.0e-3)) {
                    continue;
                }

                const double wetIceFraction = wetCell < columns.surfaceIceFraction.size()
                                                  ? std::clamp(columns.surfaceIceFraction[wetCell], 0.0, 1.0)
                                                  : 0.0;
                if (wetIceFraction >= columnHydrosphere::packIceWindFetchBlockingFraction) {
                    continue;
                }
                const auto& waveSample = coastalWaves.columnSamples[wetCell];
                const double wavePower = computeDeepWaterWavePowerFluxWattsPerMeter(
                    static_cast<double>(waveSample.significantWaveHeightMeters),
                    static_cast<double>(waveSample.peakWavePeriodSeconds), gravity);
                const double excessWavePower = wavePower - coastalWavePowerThresholdWattsPerMeter;
                if (!(excessWavePower > 0.0)) {
                    continue;
                }

                const double landCompetence = columnImpacts::computeColumnSolidCrustCompetence(columns, landCell);
                const double wetCompetence = columnImpacts::computeColumnSolidCrustCompetence(columns, wetCell);
                if (!(landCompetence > 0.0) || !(wetCompetence > 0.0)) {
                    continue;
                }

                const double landArea = std::max(grid.cellAreasSquareMeters[landCell], 1.0);
                const double wetArea = std::max(grid.cellAreasSquareMeters[wetCell], 1.0);
                const auto landGeometry = detail::evaluateColumnSilicateErosionGeometry(columns, landCell, landArea);
                if (!(landGeometry.erodibleSilicateMassKilograms > 0.0) ||
                    !(landGeometry.silicateExposureFraction > 0.0) || !(landGeometry.airyBuoyancyFactor > 0.0)) {
                    continue;
                }

                const double wetWaterDepth = columns.waterMassKilograms[wetCell] / (wetArea * waterDensity);
                double shelfTransmission = computeCoastalShelfWaveTransmissionFactor(wetWaterDepth);
                if (columns.parameters.enableBiosphere && shelfTransmission > 0.0) {
                    const double reefThicknessMeters =
                        planetColumns::computeColumnBiogenicCarbonateThicknessMeters(columns, wetCell, wetArea);
                    if (reefThicknessMeters > 0.0) {
                        shelfTransmission *=
                            computeCoastalReefWaveTransmissionFactor(wetWaterDepth, reefThicknessMeters);
                    }
                }
                if (!(shelfTransmission > 0.0)) {
                    continue;
                }

                const auto& edge = grid.edges[edgeIndex];
                const core::Vector3Double& wetToLandUnit =
                    firstIsLand ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst;
                const core::Vector3Double waveDirection{
                    static_cast<double>(waveSample.dominantWaveDirectionX),
                    static_cast<double>(waveSample.dominantWaveDirectionY),
                    static_cast<double>(waveSample.dominantWaveDirectionZ),
                };
                const double windwardIncidence =
                    computeCoastalWindwardIncidenceFactor(core::computeDotProduct(waveDirection, wetToLandUnit));
                const double pairEdgeDamage = planetColumns::evaluatePairEdgeDamage(
                    columns.brittleDamage[metrics.firstCellIndex], columns.brittleDamage[metrics.secondCellIndex]);
                const double landEffectiveKeelMeters =
                    planetColumns::computeColumnLithosphereGeometry(columns, landCell)
                        .effectiveSubMohoKeelThicknessMeters;
                const double structuralWeakness = computeCoastalStructuralWeaknessFactor(
                    columns.brittleDamage[landCell], pairEdgeDamage, columns.lithosphereFabric[landCell],
                    landEffectiveKeelMeters);
                const double wetSeaLevel = columns.elevationMeters[wetCell] + wetWaterDepth;
                const double waveBaseElevation =
                    std::max(columns.elevationMeters[wetCell], wetSeaLevel - coastalWaveBaseDepthMeters);
                const double waveBaseDropMeters = std::max(0.0, columns.elevationMeters[landCell] - waveBaseElevation);
                if (!(waveBaseDropMeters > 1.0e-3)) {
                    continue;
                }
                const double freeboardMeters = std::max(0.0, columns.elevationMeters[landCell] - wetSeaLevel);
                const double exposureFactor = workspace.cellCoastalPerEdgeExposureFactor[landCell];
                const double freeboardDamping = 1.0 / (1.0 + freeboardMeters / coastalFreeboardDampingScaleMeters);
                const double cliffHeightMeters =
                    std::clamp(freeboardMeters + coastalCliffSubsurfaceOffsetMeters, coastalMinimumCliffHeightMeters,
                               coastalMaximumCliffHeightMeters);
                const double lithologyMultiplier =
                    evaluateColumnLithologyErodibilityMultiplier(columns, landCell, landArea, 0.0,
                                                                 columns.atmosphere.carbonDioxidePartialPressurePascals,
                                                                 cliffHeightMeters) /
                    crystallineFelsicErodibilityFactor;
                const double retreatSpeed = coastalReferenceCliffRetreatSpeedMetersPerSecond *
                                            ((excessWavePower * windwardIncidence * shelfTransmission) /
                                             coastalReferenceWavePowerWattsPerMeter) *
                                            structuralWeakness * lithologyMultiplier * exposureFactor *
                                            freeboardDamping;
                const double rawRetreatMeters = retreatSpeed * durationSeconds;
                const double rawAbradedMass = landGeometry.silicateDensityKilogramsPerCubicMeter * rawRetreatMeters *
                                              metrics.edgeLengthMeters * cliffHeightMeters * landCompetence *
                                              landGeometry.silicateExposureFraction;

                const double pairwiseElevationSensitivity =
                    (landGeometry.airyBuoyancyFactor / landGeometry.silicateDensityKilogramsPerCubicMeter) *
                    (1.0 / landArea + 1.0 / wetArea);
                const double pairwiseElevationCapMass = pairwiseElevationSensitivity > 0.0
                                                            ? (0.5 * waveBaseDropMeters / pairwiseElevationSensitivity)
                                                            : 0.0;
                const double boundedMass = std::min(rawAbradedMass, pairwiseElevationCapMass);
                if (boundedMass > 0.0) {
                    workspace.edgeRawSignedMassKilograms[edgeIndex] = firstIsLand ? boundedMass : -boundedMass;
                    workspace.edgeRawRetreatMeters[edgeIndex] =
                        rawAbradedMass > 0.0 ? (rawRetreatMeters * (boundedMass / rawAbradedMass)) : 0.0;
                }
            }
        });

    return detail::applyCoastalEdgeAbrasionTransfers(columns, compactGeometry, cellChunkSize, edgeChunkSize, workspace,
                                                     workQueue);
}

} // namespace derivean::simulation::columnErosion
