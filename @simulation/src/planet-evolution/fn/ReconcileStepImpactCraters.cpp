#include "planet-evolution/fn/ReconcileStepImpactCraters.hpp"

#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-evolution/fn/AdvanceThermalAtmosphereWindow.hpp"
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation::planetEvolution::detail {

// Reconciles ImpactCraterCatalog cellSurfaceGenerationId solid/molten parity after deferred post-catalog thermal
// evolution so no solidified cell ends a committed step with an odd/molten generation identifier, and any remelted
// cell clears stale solid crater tracks, burial fluence bounds, per-band mesoscale tracks, and molten-host macro
// craters while advancing cleanly to an odd molten generation.
std::expected<void, std::string> synchronizeSurfaceGenerationParityAfterThermal(planetColumns::PlanetColumns& columns,
                                                                                core::WorkQueue* workQueue) {
    if (!columns.grid) {
        return {};
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    auto& catalog = columns.impactCraters;
    if (cellCount == 0U || catalog.cellSurfaceGenerationId.size() != cellCount) {
        return {};
    }
    const bool hasBandFluence = catalog.cellMesoscaleBandFluencePerSquareKilometer.size() == cellCount;
    const bool hasBandReferenceFluence =
        catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.size() == cellCount;
    const bool hasBandHistoryTracks = catalog.cellMesoscaleBandHistoryTracks.size() == cellCount;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<std::uint8_t> chunkRemeltedFlagsBuffer(chunkCount, 0U);
    std::uint8_t* chunkRemeltedFlags = chunkRemeltedFlagsBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            bool chunkHasRemeltedCell = false;
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const auto cellIndex = static_cast<std::uint32_t>(columnIndex);
                const double competence = columnImpacts::computeColumnSolidCrustCompetence(columns, cellIndex);
                const std::uint32_t generation = catalog.cellSurfaceGenerationId[cellIndex];
                if (competence > 0.0) {
                    if ((generation & 1U) != 0U) {
                        catalog.cellSurfaceGenerationId[cellIndex] = generation + 1U;
                    }
                } else if ((generation & 1U) == 0U) {
                    const auto& cellDirection = grid.cellDirections[cellIndex];
                    catalog.cellImpactFluencePerSquareKilometer[cellIndex] = 0.0F;
                    catalog.cellImpactBurialDepthMeters[cellIndex] = 0.0F;
                    catalog.cellImpactBurialFluenceFloor[cellIndex] = 0.0F;
                    catalog.cellImpactBurialFluenceCeiling[cellIndex] = 0.0F;
                    catalog.cellImpactDegradation[cellIndex] = 0.0F;
                    catalog.cellImpactHistoryTracks[cellIndex] = crustalImpacts::CellImpactHistoryTrack{};
                    if (hasBandFluence) {
                        catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex].fill(0.0F);
                    }
                    if (hasBandReferenceFluence) {
                        catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex] = 0.0F;
                    }
                    if (hasBandHistoryTracks) {
                        catalog.cellMesoscaleBandHistoryTracks[cellIndex].fill(
                            crustalImpacts::CellImpactHistoryTrack{});
                    }
                    catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(cellDirection.coordinateX);
                    catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(cellDirection.coordinateY);
                    catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(cellDirection.coordinateZ);
                    catalog.cellSurfaceGenerationId[cellIndex] = generation + 1U;
                    chunkHasRemeltedCell = true;
                }
            }
            if (chunkHasRemeltedCell) {
                chunkRemeltedFlags[chunkIndex] = 1U;
            }
        });

    bool anyCellRemelted = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkRemeltedFlags[chunkIndex] != 0U) {
            anyCellRemelted = true;
            break;
        }
    }
    if (anyCellRemelted && !catalog.macroCraters.empty()) {
        std::vector<crustalImpacts::ImpactCraterRecord> survivingMacroCraters;
        survivingMacroCraters.reserve(catalog.macroCraters.size());
        bool erasedAnyMacroCrater = false;
        for (std::size_t craterIndex = 0U; craterIndex < catalog.macroCraters.size(); ++craterIndex) {
            const auto& crater = catalog.macroCraters[craterIndex];
            if (crater.hostCellIndex < cellCount &&
                columnImpacts::computeColumnSolidCrustCompetence(columns, crater.hostCellIndex) > 0.0) {
                survivingMacroCraters.push_back(crater);
            } else {
                erasedAnyMacroCrater = true;
            }
        }
        if (erasedAnyMacroCrater) {
            catalog.macroCraters.clear();
            for (const auto& crater : survivingMacroCraters) {
                if (auto appended = catalog.macroCraters.append(crater); !appended) {
                    return std::unexpected("Post-thermal macro crater compaction failed: " + appended.error());
                }
            }
        }
    }
    return {};
}

std::expected<void, std::string> completePostCatalogThermalAndParitySynchronization(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& substepInterval,
    const time::PhysicalInterval& deferredSecondThermalHalf, double substepSurfaceTransportedMassKilograms,
    const PlanetStepInputs& inputs, columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut) {
    // Complete symmetric Strang thermal half-step AFTER atmospheric CO2/H2O/albedo evolution so surface skin
    // temperatures and latent heat release reach exact radiative equilibrium with the end-of-substep atmosphere,
    // then synchronize lightweight H2O/SiO vapor phases and cellSurfaceGenerationId solid/molten parity.
    if (deferredSecondThermalHalf.durationSeconds > time::ExactSeconds{0}) {
        if (auto thermalSecond = columnThermal::evolveColumnThermal(columns, deferredSecondThermalHalf,
                                                                    inputs.cancellation, inputs.workQueue);
            !thermalSecond) {
            return std::unexpected("Column thermal (second half): " + thermalSecond.error());
        }
        if (auto synchronized = synchronizeAtmosphericPhasesAfterThermal(columns, deferredSecondThermalHalf, inputs,
                                                                         atmosphereSummaryInOut,
                                                                         "Column atmosphere (post-thermal phase sync)");
            !synchronized) {
            return std::unexpected(std::move(synchronized.error()));
        }
        return synchronizeSurfaceGenerationParityAfterThermal(columns, inputs.workQueue);
    }
    if (substepSurfaceTransportedMassKilograms > 0.0 && hasActiveAtmospherePath(columns)) {
        if (auto synchronized =
                synchronizeAtmosphericPhasesAfterThermal(columns, substepInterval, inputs, atmosphereSummaryInOut,
                                                         "Column atmosphere (post-transport phase sync)");
            !synchronized) {
            return std::unexpected(std::move(synchronized.error()));
        }
        return synchronizeSurfaceGenerationParityAfterThermal(columns, inputs.workQueue);
    }
    return {};
}

} // namespace derivean::simulation::planetEvolution::detail
