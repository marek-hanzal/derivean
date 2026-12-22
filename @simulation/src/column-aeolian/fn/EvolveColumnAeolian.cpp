// Cohesive parallel conservative aeolian wind transport & eolian weathering solver (318 lines): evaluates Shao & Lu
// (2000) / Kok et al. (2012) planetary saltation capacity, executes CFL-substepped zero-scatter symmetric Voronoi pair
// mass & crustal-enthalpy transfers with exact constituent conservation and 1T == NT parity, and exports physical
// crater aeolian abrasion diffusivity for downstream ImpactCraterCatalog relaxation.
#include "column-aeolian/fn/EvolveColumnAeolian.hpp"

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "column-aeolian/fn/EvaluateAeolianTransportPhysics.hpp"
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-tectonics/fn/CompactTectonicsGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnAeolian {
namespace {

struct EdgeAeolianTransfer {
    double basaltMassKilograms = 0.0;
    double felsicMassKilograms = 0.0;
    double surfaceIronMassKilograms = 0.0;
    double crustInternalEnergyJoules = 0.0;
};

struct ColumnAeolianWorkspace {
    std::vector<double> cellErodibilityFactor;
    std::vector<double> cellSolidCompetence;
    std::vector<double> cellDonorLimiter;
    std::vector<double> edgeRawSignedMassKilograms;
    std::vector<EdgeAeolianTransfer> edgeTransfers;
    std::vector<double> chunkMaximumFluxRatePerSecond;
    std::vector<double> chunkTransportedMassKilograms;

    void resize(std::uint32_t cellCount, std::size_t edgeCount, std::size_t cellChunkCount,
                std::size_t edgeChunkCount) {
        if (cellErodibilityFactor.size() != cellCount) {
            cellErodibilityFactor.resize(cellCount);
            cellSolidCompetence.resize(cellCount);
            cellDonorLimiter.resize(cellCount);
        }
        if (edgeRawSignedMassKilograms.size() != edgeCount) {
            edgeRawSignedMassKilograms.resize(edgeCount);
            edgeTransfers.resize(edgeCount);
        }
        if (chunkMaximumFluxRatePerSecond.size() != cellChunkCount) {
            chunkMaximumFluxRatePerSecond.resize(cellChunkCount);
        }
        if (chunkTransportedMassKilograms.size() != edgeChunkCount) {
            chunkTransportedMassKilograms.resize(edgeChunkCount);
        }
    }
};

} // namespace

std::expected<ColumnAeolianStepSummary, std::string> evolveColumnAeolian(planetColumns::PlanetColumns& columns,
                                                                         const time::PhysicalInterval& interval,
                                                                         std::stop_token cancellation,
                                                                         core::WorkQueue* workQueue) {
    ColumnAeolianStepSummary summary{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return std::unexpected("Column aeolian evolution requires initialized PlanetColumns");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Column aeolian evolution requires a positive step duration");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Column aeolian evolution cancelled");
    }
    if (!columns.parameters.enableAtmosphere || !(columns.atmosphere.surfacePressurePascals > 0.0)) {
        return summary;
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const double meanSurfaceTemperature = planetColumns::computeSolidAngleWeightedMean(
        grid.cellSolidAnglesSteradians, columns.surfaceTemperatureKelvin, 288.0, workQueue);
    const double midpointSeconds = interval.beginSeconds.toDouble() + 0.5 * durationSeconds;
    const PlanetaryAeolianRegime regime =
        evaluatePlanetaryAeolianRegime(columns, midpointSeconds, meanSurfaceTemperature);

    summary.surfaceAirDensityKilogramsPerCubicMeter = regime.surfaceAirDensityKilogramsPerCubicMeter;
    summary.optimalGrainDiameterMeters = regime.optimalGrainDiameterMeters;
    summary.saltationThresholdFrictionVelocityMetersPerSecond = regime.thresholdFrictionVelocityMetersPerSecond;
    summary.characteristicWindFrictionVelocityMetersPerSecond =
        regime.characteristicWindFrictionVelocityMetersPerSecond;
    summary.saltationMassFluxKilogramsPerMeterSecond = regime.saltationMassFluxKilogramsPerMeterSecond;
    summary.macroTopographicDiffusivitySquareMetersPerSecond = regime.macroTopographicDiffusivitySquareMetersPerSecond;
    summary.craterAbrasionDiffusivitySquareMetersPerSecond = regime.craterAbrasionDiffusivitySquareMetersPerSecond;
    if (!(regime.macroTopographicDiffusivitySquareMetersPerSecond > 0.0) || edgeCount == 0U) {
        return summary;
    }

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    const std::size_t edgeChunkCount = planetColumns::computeDeterministicChunkCount(edgeCount, edgeChunkSize);

    thread_local ColumnAeolianWorkspace threadLocalWorkspace{};
    ColumnAeolianWorkspace* const workspacePointer = &threadLocalWorkspace;
    ColumnAeolianWorkspace& workspace = *workspacePointer;
    workspace.resize(cellCount, edgeCount, cellChunkCount, edgeChunkCount);

    const auto compactGeometry = columnTectonics::acquireCompactTectonicsGeometry(grid);
    const auto* edgeMetricsPointer = compactGeometry->edgeMetrics.data();
    const bool hasImpactFluence = columns.impactCraters.cellImpactFluencePerSquareKilometer.size() == cellCount;

    // Evaluate per-column solid competence, fracture/regolith erodibility, and explicit diffusion stability rate.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumRate = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const auto columnIndex = static_cast<std::uint32_t>(cellIndex);
                const double competence = columnImpacts::computeColumnSolidCrustCompetence(columns, columnIndex);
                workspace.cellSolidCompetence[columnIndex] = competence;
                if (!(competence > 0.0)) {
                    workspace.cellErodibilityFactor[columnIndex] = 0.0;
                    continue;
                }
                const double damageBoost =
                    aeolianBrittleDamageErodibilityGain * std::clamp(columns.brittleDamage[columnIndex], 0.0, 1.0);
                const double fluence =
                    hasImpactFluence
                        ? std::max(0.0, static_cast<double>(
                                            columns.impactCraters.cellImpactFluencePerSquareKilometer[columnIndex]))
                        : 0.0;
                const double regolithFactor = fluence / (fluence + aeolianRegolithSaturationFluencePerSquareKilometer);
                const double erodibility =
                    competence * (1.0 + damageBoost + aeolianRegolithFluenceErodibilityGain * regolithFactor);
                workspace.cellErodibilityFactor[columnIndex] = erodibility;

                double geometricConductanceSum = 0.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[columnIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[columnIndex][slot];
                    geometricConductanceSum += edgeMetricsPointer[edgeIndex].edgeLengthOverCenterDistance;
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[columnIndex], 1.0);
                const double localRate =
                    (regime.macroTopographicDiffusivitySquareMetersPerSecond * erodibility * geometricConductanceSum) /
                    cellArea;
                localMaximumRate = std::max(localMaximumRate, localRate);
            }
            workspace.chunkMaximumFluxRatePerSecond[chunkIndex] = localMaximumRate;
        });

    double maximumFluxRatePerSecond = 0.0;
    for (const double chunkRate : workspace.chunkMaximumFluxRatePerSecond) {
        maximumFluxRatePerSecond = std::max(maximumFluxRatePerSecond, chunkRate);
    }
    if (!(maximumFluxRatePerSecond > 0.0)) {
        return summary;
    }

    const double rawSubsteps = std::ceil((maximumFluxRatePerSecond * durationSeconds) / aeolianExplicitStabilityNumber);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumAeolianSubstepCount)));
    const double substepDurationSeconds = durationSeconds / static_cast<double>(substepCount);
    summary.transportSubsteps = substepCount;

    world::CompensatedSum totalTransportedMassSum{};
    for (std::uint32_t substep = 0U; substep < substepCount; ++substep) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Column aeolian evolution cancelled");
        }

        // 1. Raw downslope aeolian mass flux across each Voronoi edge (+ = first -> second).
        planetColumns::dispatchDeterministicChunks(
            edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const auto& metrics = edgeMetricsPointer[edgeIndex];
                    const std::uint32_t first = metrics.firstCellIndex;
                    const std::uint32_t second = metrics.secondCellIndex;
                    const double elevationDifference = columns.elevationMeters[first] - columns.elevationMeters[second];
                    if (!(std::abs(elevationDifference) > 1.0e-3)) {
                        workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                        continue;
                    }
                    const bool firstIsDonor = elevationDifference > 0.0;
                    const std::uint32_t donor = firstIsDonor ? first : second;
                    const std::uint32_t receiver = firstIsDonor ? second : first;
                    if (!(workspace.cellSolidCompetence[donor] > 0.0) ||
                        !(workspace.cellSolidCompetence[receiver] > 0.0)) {
                        workspace.edgeRawSignedMassKilograms[edgeIndex] = 0.0;
                        continue;
                    }
                    const double donorDensity = planetColumns::computeColumnCrustBulkProperties(columns, donor)
                                                    .bulkDensityKilogramsPerCubicMeter;
                    const double effectiveDiffusivity = regime.macroTopographicDiffusivitySquareMetersPerSecond *
                                                        workspace.cellErodibilityFactor[donor];
                    const double rawMass = effectiveDiffusivity * std::abs(elevationDifference) *
                                           metrics.edgeLengthOverCenterDistance * substepDurationSeconds * donorDensity;
                    workspace.edgeRawSignedMassKilograms[edgeIndex] = firstIsDonor ? rawMass : -rawMass;
                }
            });

        // 2. Per-cell donor positivity limiter so no column ever loses > maximumAeolianDonorCrustFractionPerSubstep.
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    double outgoingMass = 0.0;
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        const double signedMass = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) *
                                                  workspace.edgeRawSignedMassKilograms[edgeIndex];
                        if (signedMass > 0.0) {
                            outgoingMass += signedMass;
                        }
                    }
                    const double donorCrustMass = columns.basaltMassKilograms[cellIndex] +
                                                  columns.felsicMassKilograms[cellIndex] +
                                                  columns.surfaceIronMassKilograms[cellIndex];
                    const double maximumDonorMass = maximumAeolianDonorCrustFractionPerSubstep * donorCrustMass;
                    workspace.cellDonorLimiter[cellIndex] =
                        outgoingMass > maximumDonorMass && outgoingMass > 0.0 ? (maximumDonorMass / outgoingMass) : 1.0;
                }
            });

        // 3. Finalize signed constituent & enthalpy transfers per edge (+ = first -> second).
        planetColumns::dispatchDeterministicChunks(
            edgeCount, edgeChunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
                world::CompensatedSum chunkMass{};
                for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                    const double rawSignedMass = workspace.edgeRawSignedMassKilograms[edgeIndex];
                    if (rawSignedMass == 0.0) {
                        workspace.edgeTransfers[edgeIndex] = EdgeAeolianTransfer{};
                        continue;
                    }
                    const auto& metrics = edgeMetricsPointer[edgeIndex];
                    const bool firstIsDonor = rawSignedMass > 0.0;
                    const std::uint32_t donor = firstIsDonor ? metrics.firstCellIndex : metrics.secondCellIndex;
                    const double donorCrustMass = columns.basaltMassKilograms[donor] +
                                                  columns.felsicMassKilograms[donor] +
                                                  columns.surfaceIronMassKilograms[donor];
                    if (!(donorCrustMass > 0.0)) {
                        workspace.edgeTransfers[edgeIndex] = EdgeAeolianTransfer{};
                        continue;
                    }
                    const double limitedMass = std::abs(rawSignedMass) * workspace.cellDonorLimiter[donor];
                    const double transferFraction = std::clamp(limitedMass / donorCrustMass, 0.0, 1.0);
                    const double sign = firstIsDonor ? 1.0 : -1.0;
                    const double movedBasalt = columns.basaltMassKilograms[donor] * transferFraction;
                    const double movedFelsic = columns.felsicMassKilograms[donor] * transferFraction;
                    const double movedIron = columns.surfaceIronMassKilograms[donor] * transferFraction;
                    const double movedEnergy = columns.crustInternalEnergyJoules[donor] * transferFraction;
                    workspace.edgeTransfers[edgeIndex] = EdgeAeolianTransfer{
                        .basaltMassKilograms = sign * movedBasalt,
                        .felsicMassKilograms = sign * movedFelsic,
                        .surfaceIronMassKilograms = sign * movedIron,
                        .crustInternalEnergyJoules = sign * movedEnergy,
                    };
                    world::accumulate(chunkMass, movedBasalt + movedFelsic + movedIron);
                }
                workspace.chunkTransportedMassKilograms[chunkIndex] = world::combined(chunkMass);
            });

        world::accumulate(totalTransportedMassSum,
                          planetColumns::sumDeterministicChunkTotals(workspace.chunkTransportedMassKilograms));

        // 4. Zero-scatter parallel cell gather guaranteeing bitwise 1T == NT parity and exact zero-sum conservation.
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    double deltaBasalt = 0.0;
                    double deltaFelsic = 0.0;
                    double deltaIron = 0.0;
                    double deltaEnergy = 0.0;
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                        const double outwardSign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
                        const auto& transfer = workspace.edgeTransfers[edgeIndex];
                        deltaBasalt -= outwardSign * transfer.basaltMassKilograms;
                        deltaFelsic -= outwardSign * transfer.felsicMassKilograms;
                        deltaIron -= outwardSign * transfer.surfaceIronMassKilograms;
                        deltaEnergy -= outwardSign * transfer.crustInternalEnergyJoules;
                    }
                    if (deltaBasalt == 0.0 && deltaFelsic == 0.0 && deltaIron == 0.0 && deltaEnergy == 0.0) {
                        continue;
                    }
                    const double previousCrustTemperature = columns.crustTemperatureKelvin[cellIndex];
                    columns.basaltMassKilograms[cellIndex] =
                        std::max(0.0, columns.basaltMassKilograms[cellIndex] + deltaBasalt);
                    columns.felsicMassKilograms[cellIndex] =
                        std::max(0.0, columns.felsicMassKilograms[cellIndex] + deltaFelsic);
                    columns.surfaceIronMassKilograms[cellIndex] =
                        std::max(0.0, columns.surfaceIronMassKilograms[cellIndex] + deltaIron);
                    columns.crustInternalEnergyJoules[cellIndex] =
                        std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] + deltaEnergy);
                    columnAtmosphere::refreshColumnCrustTemperatureAfterEnergyTransfer(columns, cellIndex,
                                                                                       previousCrustTemperature);
                }
            });

        planetColumns::computeColumnIsostasy(columns, workQueue);
    }

    summary.transportedCrustMassKilograms = world::combined(totalTransportedMassSum);
    return summary;
}

} // namespace derivean::simulation::columnAeolian
