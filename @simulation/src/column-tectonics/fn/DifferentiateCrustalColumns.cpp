#include "column-tectonics/fn/DifferentiateCrustalColumns.hpp"

#include "column-tectonics/fn/EvaluateCrustalDifferentiationStages.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "rheology/fn/MeltMobility.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>

namespace derivean::simulation::columnTectonics {

void CrustalDifferentiationWorkspace::resize(std::uint32_t cellCount, std::size_t chunkCount) {
    if (baseBasaltDelta.size() != cellCount) {
        baseBasaltDelta.resize(cellCount);
        baseFelsicDelta.resize(cellCount);
        baseMantleDelta.resize(cellCount);
        baseCrustEnergyDelta.resize(cellCount);
        baseMantleEnergyDelta.resize(cellCount);
        cellFreshRidgeFraction.resize(cellCount);
        cellDecompressionMeltMass.resize(cellCount);
        cellArcheanTtgMass.resize(cellCount);
        cellSubductionFelsicRecycleFraction.resize(cellCount);
        cellSurfaceRecycleFraction.resize(cellCount);
        cellArcFelsicMass.resize(cellCount);
        cellSelfArcCeilingMeters.resize(cellCount);
        cellCrustSpecificEnergy.resize(cellCount);
        cellMantleSpecificEnergy.resize(cellCount);
        cellIncomingArcLimiter.resize(cellCount);
        cellIncomingArcMass.resize(cellCount);
        cellRawOverridingShare.resize(cellCount);
        cellBaseActivityFlags.resize(cellCount);
        cellHasOverridingArc.resize(cellCount);
    }
    if (chunkRidgeEmplaced.size() != chunkCount) {
        chunkHasActiveArc.resize(chunkCount);
        chunkRidgeEmplaced.resize(chunkCount);
        chunkDecompressionMeltEmplaced.resize(chunkCount);
        chunkMeanMantleWeightedTemperature.resize(chunkCount);
        chunkMeanMantleSolidAngle.resize(chunkCount);
        chunkAmbientReferenceWeightedTemperature.resize(chunkCount);
        chunkAmbientReferenceWeight.resize(chunkCount);
        chunkBasaltRecycled.resize(chunkCount);
        chunkArcProduced.resize(chunkCount);
        chunkArcheanTtgProduced.resize(chunkCount);
        chunkOverflowRecycled.resize(chunkCount);
        chunkBuriedVegetationCarbon.resize(chunkCount);
    }
}

void differentiateCrustalColumnsSubstep(planetColumns::PlanetColumns& columns, double ridgeRateFactor,
                                        double subductionRateFactor, CrustalDifferentiationWorkspace& workspace,
                                        ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue,
                                        const planetColumns::CompactColumnGridGeometry* externalGeometry,
                                        double archeanTtgRateFactor, double decompressionMeltRateFactor,
                                        ColumnSurfaceResurfacingOutput* surfaceResurfacingOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t cellChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
    workspace.resize(cellCount, cellChunkCount);

    std::shared_ptr<const planetColumns::CompactColumnGridGeometry> ownedGeometry;
    const planetColumns::CompactColumnGridGeometry* compactGeometry = externalGeometry;
    if (compactGeometry == nullptr) {
        ownedGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
        compactGeometry = ownedGeometry.get();
    }

    detail::MantleReferenceTemperatures referenceTemperatures{};
    if (archeanTtgRateFactor > 0.0 || decompressionMeltRateFactor > 0.0) {
        referenceTemperatures = detail::computeMantleReferenceTemperatures(columns, decompressionMeltRateFactor > 0.0,
                                                                           workspace, workQueue);
    }

    const CrustalDifferentiationParameters parameters{
        .ridgeRateFactor = ridgeRateFactor,
        .subductionRateFactor = subductionRateFactor,
        .archeanCratonRateFactor = archeanTtgRateFactor,
        .decompressionMeltRateFactor = decompressionMeltRateFactor,
        .meanMantleTemperatureKelvin = referenceTemperatures.meanMantleTemperatureKelvin,
        .ambientReferenceMantleTemperatureKelvin = referenceTemperatures.ambientReferenceMantleTemperatureKelvin,
        .surfaceGravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared,
        .zeroLiquidSolidFraction = 1.0 - rheology::smoothMeltMobilityFactor(0.0),
    };

    // Pass 1 (Cells): Sparse read-only evaluation of ridge/decompression melt, Archean nucleation, subduction
    // recycling, delamination, and overriding-plate arc routing.
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localRidgeEmplaced{};
            world::CompensatedSum localDecompressionEmplaced{};
            world::CompensatedSum localBasaltRecycled{};
            std::uint8_t localHasActiveArc = 0U;

            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                workspace.cellBaseActivityFlags[cellIndex] = 0U;
                workspace.cellHasOverridingArc[cellIndex] = 0U;
                workspace.cellArcheanTtgMass[cellIndex] = 0.0;

                CellDifferentiationDelta delta{};
                detail::evaluateCellRidgeAndDecompressionMagmatism(columns, cellIndex, parameters, workspace, delta);
                if (!delta.needsFelsicDelamination && parameters.archeanCratonRateFactor > 0.0 &&
                    columns.mantleTemperatureKelvin[cellIndex] > archeanTtgMinimumMantleTemperatureKelvin &&
                    delta.solidFraction > 0.25 && columns.lithosphereThicknessMeters[cellIndex] > 8'000.0) {
                    detail::evaluateCellArcheanCratonNucleation(columns, cellIndex, parameters, workspace, delta);
                }
                if ((delta.needsBasaltSubduction || delta.needsFelsicDelamination) && delta.solidFraction > 0.05) {
                    detail::evaluateCellSubductionAndDelamination(columns, cellIndex, parameters, workspace, delta);
                    if (delta.hasSubductionOrDelamination && delta.arcFelsicMassKilograms > 0.0) {
                        detail::routeCellSubductionArcMagma(columns, *compactGeometry, cellIndex, workspace, delta);
                    }
                }

                if (delta.ridgeEmplacedMassKilograms > 0.0) {
                    world::accumulate(localRidgeEmplaced, delta.ridgeEmplacedMassKilograms);
                }
                if (delta.decompressionEmplacedMassKilograms > 0.0) {
                    world::accumulate(localDecompressionEmplaced, delta.decompressionEmplacedMassKilograms);
                }
                if (delta.hasSubductionOrDelamination) {
                    world::accumulate(localBasaltRecycled, delta.basaltRecycledMassKilograms);
                }
                if (delta.hasOverridingArc) {
                    localHasActiveArc = 1U;
                }
                if (delta.activityMask != 0U) {
                    workspace.baseBasaltDelta[cellIndex] = delta.basaltMassDeltaKilograms;
                    workspace.baseFelsicDelta[cellIndex] = delta.felsicMassDeltaKilograms;
                    workspace.baseMantleDelta[cellIndex] = delta.mantleMassDeltaKilograms;
                    workspace.baseCrustEnergyDelta[cellIndex] = delta.crustEnergyDeltaJoules;
                    workspace.baseMantleEnergyDelta[cellIndex] = delta.mantleEnergyDeltaJoules;
                    workspace.cellBaseActivityFlags[cellIndex] = delta.activityMask;
                }
            }

            workspace.chunkHasActiveArc[chunkIndex] = localHasActiveArc;
            workspace.chunkRidgeEmplaced[chunkIndex] = world::combined(localRidgeEmplaced);
            workspace.chunkDecompressionMeltEmplaced[chunkIndex] = world::combined(localDecompressionEmplaced);
            workspace.chunkBasaltRecycled[chunkIndex] = world::combined(localBasaltRecycled);
        });

    bool hasAnyActiveArc = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        hasAnyActiveArc = hasAnyActiveArc || (workspace.chunkHasActiveArc[chunkIndex] != 0U);
    }

    // Pass 2 (Cells, skipped if no active overriding arc): O(1) reverse-slot gather of incoming arc shares.
    if (hasAnyActiveArc) {
        detail::computeIncomingArcLimiters(columns, *compactGeometry, workspace, workQueue);
    }

    // Pass 3 (Cells): Gather finalized incoming + outgoing arc transfers jointly under one ceiling and commit.
    detail::gatherAndCommitCrustalDifferentiationPass(columns, *compactGeometry, hasAnyActiveArc, workspace, summary,
                                                      workQueue, surfaceResurfacingOut);
}

} // namespace derivean::simulation::columnTectonics
