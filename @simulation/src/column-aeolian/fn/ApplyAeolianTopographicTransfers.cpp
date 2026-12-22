#include "column-aeolian/fn/ColumnAeolianTransportSteps.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnAeolian::detail {

double finalizeAeolianEdgeTransfers(const planetColumns::PlanetColumns& columns,
                                    const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                    std::size_t edgeChunkSize, ColumnAeolianWorkspace& workspace,
                                    core::WorkQueue* workQueue) {
    const std::size_t edgeCount = columns.edgeCount();
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();

    // 3. Finalize signed silicate constituent & surface-skin enthalpy transfers per edge (+ = first -> second).
    //    Dense metallic iron lag remains strictly immobile (surfaceIron change == 0).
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
                const double donorBasaltMass = columns.basaltMassKilograms[donor];
                const double donorFelsicMass = columns.felsicMassKilograms[donor];
                const double donorSilicateMass = donorBasaltMass + donorFelsicMass;
                const double donorLimiter = workspace.cellDonorLimiter[donor];
                if (!(donorSilicateMass > 0.0) || !(donorLimiter > 0.0)) {
                    workspace.edgeTransfers[edgeIndex] = EdgeAeolianTransfer{};
                    continue;
                }
                const double limitedMass = std::abs(rawSignedMass) * donorLimiter;
                const double transferFraction = std::clamp(limitedMass / donorSilicateMass, 0.0, 1.0);
                const double sign = firstIsDonor ? 1.0 : -1.0;
                const double movedBasalt = donorBasaltMass * transferFraction;
                const double movedFelsic = donorFelsicMass * transferFraction;
                const double movedSilicate = movedBasalt + movedFelsic;
                const double movedEnergy =
                    movedSilicate * workspace.cellDonorSurfaceSpecificEnthalpyJoulesPerKilogram[donor];
                workspace.edgeTransfers[edgeIndex] = EdgeAeolianTransfer{
                    .basaltMassKilograms = sign * movedBasalt,
                    .felsicMassKilograms = sign * movedFelsic,
                    .crustInternalEnergyJoules = sign * movedEnergy,
                };
                world::accumulate(chunkMass, movedSilicate);
            }
            workspace.chunkTransportedMassKilograms[chunkIndex] = world::combined(chunkMass);
        });

    return planetColumns::sumDeterministicChunkTotals(workspace.chunkTransportedMassKilograms);
}

void gatherAeolianCellTransfers(planetColumns::PlanetColumns& columns, std::size_t cellChunkSize,
                                const ColumnAeolianWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();

    // 4. Zero-scatter parallel cell gather guaranteeing bitwise 1T == NT parity, exact antisymmetric zero-sum
    //    conservation of silicate mass & crustal internal energy, and exact crustal enthalpy inversion.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                double deltaBasalt = 0.0;
                double deltaFelsic = 0.0;
                double deltaEnergy = 0.0;
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double outwardSign = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]);
                    const auto& transfer = workspace.edgeTransfers[edgeIndex];
                    deltaBasalt -= outwardSign * transfer.basaltMassKilograms;
                    deltaFelsic -= outwardSign * transfer.felsicMassKilograms;
                    deltaEnergy -= outwardSign * transfer.crustInternalEnergyJoules;
                }
                if (deltaBasalt == 0.0 && deltaFelsic == 0.0 && deltaEnergy == 0.0) {
                    continue;
                }
                columns.basaltMassKilograms[cellIndex] =
                    std::max(0.0, columns.basaltMassKilograms[cellIndex] + deltaBasalt);
                columns.felsicMassKilograms[cellIndex] =
                    std::max(0.0, columns.felsicMassKilograms[cellIndex] + deltaFelsic);
                columns.crustInternalEnergyJoules[cellIndex] =
                    std::max(0.0, columns.crustInternalEnergyJoules[cellIndex] + deltaEnergy);
                const double updatedCrustMass = columns.basaltMassKilograms[cellIndex] +
                                                columns.felsicMassKilograms[cellIndex] +
                                                columns.surfaceIronMassKilograms[cellIndex];
                if (updatedCrustMass > 0.0) {
                    const double felsicFraction =
                        std::clamp(columns.felsicMassKilograms[cellIndex] / updatedCrustMass, 0.0, 1.0);
                    const double ironFraction =
                        std::clamp(columns.surfaceIronMassKilograms[cellIndex] / updatedCrustMass, 0.0, 1.0);
                    const auto phase = planetColumns::computeCrustPhaseProperties(felsicFraction, ironFraction);
                    const auto thermalState = planetColumns::invertCrustSpecificEnthalpyWithProperties(
                        columns.crustInternalEnergyJoules[cellIndex] / updatedCrustMass, phase);
                    columns.crustTemperatureKelvin[cellIndex] = thermalState.temperatureKelvin;
                    columns.surfaceLiquidFraction[cellIndex] = thermalState.liquidFraction;
                }
            }
        });
}

} // namespace derivean::simulation::columnAeolian::detail
