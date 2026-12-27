#include "column-erosion/fn/EvaluateColumnBioturbationCreep.hpp"

#include "column-erosion/fn/ColumnErosionThermodynamics.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnErosion {
namespace {

[[nodiscard]] bool isDrySolidBioturbationColumn(
    const planetColumns::PlanetColumns& columns,
    const columnHydrosphere::HydrosphereErosionClimateContext* climateContext, std::uint32_t cellIndex) noexcept {
    const double surfaceTemperature = columns.surfaceTemperatureKelvin[cellIndex];
    const double surfaceAccessibleLiquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
        surfaceTemperature, columns.surfaceLiquidFraction[cellIndex], columns.lithosphereThicknessMeters[cellIndex]);
    const double cryosphereCover =
        detail::computeEffectiveBioturbationCryosphereCover(columns, climateContext, cellIndex);
    return !(columns.waterMassKilograms[cellIndex] > 0.0) &&
           surfaceTemperature > fluvialFrozenRunoffLowerTemperatureKelvin &&
           surfaceTemperature < bioturbationHotCrustCutoffTemperatureKelvin &&
           surfaceAccessibleLiquidFraction <= bioturbationMoltenCrustCutoffLiquidFraction && cryosphereCover < 1.0 &&
           columnImpacts::computeColumnSolidCrustCompetence(columns, cellIndex) > 0.0;
}

[[nodiscard]] double computeOutgoingCellSoilMassKilograms(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                          std::span<const double> edgeRawSignedMassKilograms,
                                                          std::uint32_t cellIndex) noexcept {
    double outgoingSoilMass = 0.0;
    const auto& incidentEdges = grid.cellIncidentEdgeIndices[cellIndex];
    const auto& incidentSigns = grid.cellIncidentEdgeSigns[cellIndex];
    const std::uint8_t degree = grid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < degree; ++slot) {
        const double outwardMass =
            static_cast<double>(incidentSigns[slot]) * edgeRawSignedMassKilograms[incidentEdges[slot]];
        if (outwardMass > 0.0) {
            outgoingSoilMass += outwardMass;
        }
    }
    return outgoingSoilMass;
}

} // namespace

BioturbationCreepStepResult evaluateColumnBioturbationCreep(
    planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    double durationSeconds, std::size_t cellChunkSize, std::size_t edgeChunkSize, ColumnErosionWorkspace& workspace,
    core::WorkQueue* workQueue, const columnHydrosphere::HydrosphereErosionClimateContext* climateContext) {
    BioturbationCreepStepResult result{};
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    if (!columns.parameters.enableBiosphere || !(durationSeconds > 0.0) || cellCount == 0U || edgeCount == 0U ||
        columns.soilRegolithMassKilograms.size() != cellCount ||
        columns.vegetationCarbonMassKilograms.size() != cellCount) {
        return result;
    }

    const auto& grid = *columns.grid;
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    const double oxygenPartialPressurePascals =
        columns.parameters.enableAtmosphere ? std::max(0.0, columns.atmosphere.oxygenPartialPressurePascals) : 0.0;

    // 1. Evaluate raw signed nonlinear bioturbation soil-creep mass across each dry-to-dry Voronoi edge.
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            std::uint32_t localCandidateEdges = 0U;
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& metrics = edgeMetricsPointer[edgeIndex];
                const std::uint32_t first = metrics.firstCellIndex;
                const std::uint32_t second = metrics.secondCellIndex;
                const double elevationDifference = columns.elevationMeters[first] - columns.elevationMeters[second];
                if (!(std::abs(elevationDifference) > minimumFluvialRoutingElevationDropMeters) ||
                    !(metrics.centerDistanceMeters > 0.0) || !(metrics.edgeLengthMeters > 0.0) ||
                    !isDrySolidBioturbationColumn(columns, climateContext, first) ||
                    !isDrySolidBioturbationColumn(columns, climateContext, second)) {
                    workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                    continue;
                }
                const bool firstIsDonor = elevationDifference > 0.0;
                const std::uint32_t donor = firstIsDonor ? first : second;
                const std::uint32_t receiver = firstIsDonor ? second : first;
                if (!(columns.soilRegolithMassKilograms[donor] > 0.0) ||
                    !(columns.vegetationCarbonMassKilograms[donor] > 0.0)) {
                    workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                    continue;
                }
                const double donorArea = std::max(grid.cellAreasSquareMeters[donor], 1.0);
                const double receiverArea = std::max(grid.cellAreasSquareMeters[receiver], 1.0);
                const double donorBiomassDensity = columns.vegetationCarbonMassKilograms[donor] / donorArea;
                const double donorSoilThickness =
                    columns.soilRegolithMassKilograms[donor] /
                    (donorArea * planetColumns::soilRegolithDensityKilogramsPerCubicMeter);
                const double donorCryosphereCover =
                    detail::computeEffectiveBioturbationCryosphereCover(columns, climateContext, donor);
                const double unfrozenFactor = math::evaluateSmoothStep(fluvialFrozenRunoffLowerTemperatureKelvin,
                                                                       fluvialFrozenRunoffUpperTemperatureKelvin,
                                                                       columns.surfaceTemperatureKelvin[donor]);
                const double diffusivity = evaluateBioturbationEffectiveDiffusivitySquareMetersPerSecond(
                                               donorBiomassDensity, donorSoilThickness, oxygenPartialPressurePascals) *
                                           unfrozenFactor * (1.0 - donorCryosphereCover);
                if (!(diffusivity > 0.0)) {
                    workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                    continue;
                }
                const double elevationDrop = std::abs(elevationDifference);
                const double slopeGradient = elevationDrop / metrics.centerDistanceMeters;
                const double unitWidthFlux =
                    evaluateBioturbationNonlinearSlopeFluxSquareMetersPerSecond(diffusivity, slopeGradient);
                const double rawSoilMass = unitWidthFlux * metrics.edgeLengthMeters * durationSeconds *
                                           planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
                const auto donorGeometry = detail::evaluateColumnSilicateErosionGeometry(columns, donor, donorArea);
                if (!(rawSoilMass > 0.0) || !(donorGeometry.erodibleSilicateMassKilograms > 0.0) ||
                    !(donorGeometry.airyBuoyancyFactor > 0.0)) {
                    workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                    continue;
                }
                const double inversionBoundMass =
                    0.25 * elevationDrop *
                    (donorGeometry.silicateDensityKilogramsPerCubicMeter / donorGeometry.airyBuoyancyFactor) *
                    std::min(donorArea, receiverArea);
                const double boundedSoilMass = std::min(rawSoilMass, inversionBoundMass);
                workspace.edgeRawSignedMassKilograms[edgeIndex] = firstIsDonor ? boundedSoilMass : -boundedSoilMass;
                if (boundedSoilMass > 0.0) {
                    ++localCandidateEdges;
                }
            }
            workspace.chunkActiveEdgeCounts[chunkIndex] = localCandidateEdges;
        });

    std::uint32_t candidateEdges = 0U;
    for (const std::uint32_t count : workspace.chunkActiveEdgeCounts) {
        candidateEdges += count;
    }
    if (candidateEdges == 0U) {
        return result;
    }

    // 2. Per-donor soil outflow positivity limiter (never exceeding donor soil or erodible silicate crust).
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                const double outgoingMass =
                    computeOutgoingCellSoilMassKilograms(grid, workspace.edgeRawSignedMassKilograms, cellIndex);
                if (!(outgoingMass > 0.0)) {
                    workspace.cellDonorLimiter[cellIndex] = 0.0;
                    workspace.cellDonorSpecificEnthalpyJoulesPerKilogram[cellIndex] = 0.0;
                    continue;
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const auto geometry = detail::evaluateColumnSilicateErosionGeometry(columns, cellIndex, cellArea);
                const double donorSoil = std::min(std::max(0.0, columns.soilRegolithMassKilograms[cellIndex]),
                                                  geometry.silicateMassKilograms);
                const double maximumDonorMass = std::min(
                    {maximumBioturbationDonorSoilFractionPerSubstep * donorSoil, geometry.erodibleSilicateMassKilograms,
                     maximumFluvialDonorCrustFractionPerSubstep * geometry.silicateMassKilograms});
                workspace.cellDonorLimiter[cellIndex] = outgoingMass > maximumDonorMass
                                                            ? (maximumDonorMass / outgoingMass)
                                                            : (maximumDonorMass > 0.0 ? 1.0 : 0.0);
                workspace.cellDonorSpecificEnthalpyJoulesPerKilogram[cellIndex] =
                    geometry.totalCrustMassKilograms > 0.0
                        ? (columns.crustInternalEnergyJoules[cellIndex] / geometry.totalCrustMassKilograms)
                        : 0.0;
            }
        });

    // 3. Finalize antisymmetric EdgeErosionTransfer records carrying proportional silicate, soil, and crustal enthalpy.
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            world::CompensatedSum chunkSoilMassSum{};
            std::uint32_t activeEdgeCountInChunk = 0U;
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const EdgeErosionTransfer transfer = detail::buildBioturbationEdgeTransfer(
                    columns, edgeMetricsPointer[edgeIndex], workspace.edgeRawSignedMassKilograms[edgeIndex], workspace);
                workspace.edgeTransfers[edgeIndex] = transfer;
                if (transfer.directionSign != 0.0) {
                    world::accumulate(chunkSoilMassSum, transfer.donorRemovedSoilKilograms);
                    ++activeEdgeCountInChunk;
                }
            }
            workspace.chunkTransportedMassKilograms[chunkIndex] = world::combined(chunkSoilMassSum);
            workspace.chunkActiveEdgeCounts[chunkIndex] = activeEdgeCountInChunk;
        });

    result.transportedSoilMassKilograms =
        planetColumns::sumDeterministicChunkTotals(workspace.chunkTransportedMassKilograms);
    for (const std::uint32_t activeCount : workspace.chunkActiveEdgeCounts) {
        result.activeEdgeCount += activeCount;
    }
    if (!(result.transportedSoilMassKilograms > 0.0)) {
        return result;
    }

    // 4. Zero-scatter parallel cell gather in exact grid.cellIncidentEdgeIndices order (1T == NT bitwise identical).
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const auto cellIndex = static_cast<std::uint32_t>(index);
                double deltaBasalt = 0.0;
                double deltaFelsic = 0.0;
                double deltaEnergy = 0.0;
                double deltaSoil = 0.0;
                const auto& incidentEdges = grid.cellIncidentEdgeIndices[cellIndex];
                const auto& incidentSigns = grid.cellIncidentEdgeSigns[cellIndex];
                const std::uint8_t degree = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < degree; ++slot) {
                    const EdgeErosionTransfer& transfer = workspace.edgeTransfers[incidentEdges[slot]];
                    if (transfer.directionSign == 0.0) {
                        continue;
                    }
                    const double signedOrientation = static_cast<double>(incidentSigns[slot]) * transfer.directionSign;
                    if (signedOrientation > 0.0) {
                        deltaBasalt -= transfer.basaltMassKilograms;
                        deltaFelsic -= transfer.felsicMassKilograms;
                        deltaEnergy -= transfer.crustInternalEnergyJoules;
                        deltaSoil -= transfer.donorRemovedSoilKilograms;
                    } else {
                        deltaBasalt += transfer.basaltMassKilograms;
                        deltaFelsic += transfer.felsicMassKilograms;
                        deltaEnergy += transfer.crustInternalEnergyJoules;
                        deltaSoil += transfer.receiverAddedSoilKilograms;
                    }
                }
                detail::commitColumnErosionAndLithologyDeltas(columns, cellIndex, deltaBasalt, deltaFelsic, deltaEnergy,
                                                              0.0, 0.0, 0.0, 0.0, 0.0, 0.0, deltaSoil);
            }
        });
    return result;
}

} // namespace derivean::simulation::columnErosion
