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
        cellRidgeEmplacedMass.resize(cellCount);
        cellDecompressionMeltMass.resize(cellCount);
        cellArcheanTtgMass.resize(cellCount);
        cellArcheanTtgMeltedBasaltMass.resize(cellCount);
        cellLocalRecycledBasaltMass.resize(cellCount);
        cellLocalRecycledFelsicMass.resize(cellCount);
        cellLocalSubductedIronFraction.resize(cellCount);
        cellDelaminatedBasaltMass.resize(cellCount);
        cellDelaminatedSurfaceIronMass.resize(cellCount);
        cellSegregatedCoreIronEnergy.resize(cellCount);
        cellDelaminatedLithosphereMeters.resize(cellCount);
        cellSubductionFelsicRecycleFraction.resize(cellCount);
        cellSurfaceRecycleFraction.resize(cellCount);
        cellLocalSubductionVolatileRecycleFraction.resize(cellCount);
        cellArcFelsicMass.resize(cellCount);
        cellLocalArcFelsicMass.resize(cellCount);
        cellSelfArcCeilingMeters.resize(cellCount);
        cellCrustSpecificEnergy.resize(cellCount);
        cellMantleSpecificEnergy.resize(cellCount);
        cellTotalIncomingArcRawMass.resize(cellCount);
        cellIncomingArcLimiter.resize(cellCount);
        cellIncomingArcMass.resize(cellCount);
        cellArcTargetCount.resize(cellCount);
        cellArcTargetCells.resize(cellCount);
        cellArcRawShares.resize(cellCount);
        cellBaseActivityFlags.resize(cellCount);
        cellHasOverridingArc.resize(cellCount);
    }
    if (chunkRidgeEmplaced.size() != chunkCount) {
        chunkHasActiveArc.resize(chunkCount);
        chunkRidgeEmplaced.resize(chunkCount);
        chunkDecompressionMeltEmplaced.resize(chunkCount);
        chunkMeanMantleWeightedTemperature.resize(chunkCount);
        chunkMeanMantleShiftedSquaredTemperature.resize(chunkCount);
        chunkMeanMantleSolidAngle.resize(chunkCount);
        chunkMeanSurfaceWeightedTemperature.resize(chunkCount);
        chunkSpatialWaterMass.resize(chunkCount);
        chunkAmbientReferenceWeightedTemperature.resize(chunkCount);
        chunkAmbientReferenceWeight.resize(chunkCount);
        chunkBasaltRecycled.resize(chunkCount);
        chunkEdgeSubductedBasalt.resize(chunkCount);
        chunkArcProduced.resize(chunkCount);
        chunkArcheanTtgProduced.resize(chunkCount);
        chunkOverflowRecycled.resize(chunkCount);
        chunkBuriedVegetationCarbon.resize(chunkCount);
        chunkRecycledCarbonateCarbonDioxide.resize(chunkCount);
        chunkRecycledEvaporiteSalt.resize(chunkCount);
        chunkRecycledPoreFluid.resize(chunkCount);
        chunkRecycledSurfaceExchange.resize(chunkCount);
        chunkDeltaVolatileEnergy.resize(chunkCount);
        chunkSegregatedCoreIronMass.resize(chunkCount);
        chunkSegregatedCoreIronEnergy.resize(chunkCount);
    }
}

void differentiateCrustalColumnsSubstep(planetColumns::PlanetColumns& columns, double ridgeRateFactor,
                                        double subductionRateFactor, CrustalDifferentiationWorkspace& workspace,
                                        ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue,
                                        const planetColumns::CompactColumnGridGeometry* externalGeometry,
                                        double archeanTtgRateFactor, double decompressionMeltRateFactor,
                                        ColumnSurfaceResurfacingOutput* surfaceResurfacingOut,
                                        std::span<const double> cellEdgeSubductedBasaltMassKilograms,
                                        std::span<const double> cellExtensionalDivergenceGate,
                                        std::span<const double> cellLateralDivergenceFraction, double elapsedSeconds,
                                        double precomputedPlanetaryHydrationFraction) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    workspace.resize(cellCount, cellChunkCount);

    std::shared_ptr<const planetColumns::CompactColumnGridGeometry> ownedGeometry;
    const planetColumns::CompactColumnGridGeometry* compactGeometry = externalGeometry;
    if (compactGeometry == nullptr) {
        ownedGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
        compactGeometry = ownedGeometry.get();
    }

    const bool hasEdgeSubductionInput = !cellEdgeSubductedBasaltMassKilograms.empty();
    const bool needsAmbientReference = (decompressionMeltRateFactor > 0.0) || (ridgeRateFactor > 0.0);
    const bool hasPrecomputedHydration = precomputedPlanetaryHydrationFraction >= 0.0;
    const bool needsHydration = !hasPrecomputedHydration && columns.parameters.enableAtmosphere &&
                                (subductionRateFactor > 0.0 || archeanTtgRateFactor > 0.0 || hasEdgeSubductionInput);
    detail::MantleReferenceTemperatures referenceTemperatures{};
    if (needsAmbientReference || archeanTtgRateFactor > 0.0 || needsHydration) {
        referenceTemperatures = detail::computeMantleReferenceTemperatures(columns, needsAmbientReference,
                                                                           needsHydration, workspace, workQueue);
    }
    if (hasPrecomputedHydration) {
        referenceTemperatures.planetaryHydrationFraction =
            columns.parameters.enableAtmosphere ? std::clamp(precomputedPlanetaryHydrationFraction, 0.0, 1.0) : 1.0;
    }

    const CrustalDifferentiationParameters parameters{
        .ridgeRateFactor = ridgeRateFactor,
        .subductionRateFactor = subductionRateFactor,
        .archeanCratonRateFactor = archeanTtgRateFactor,
        .decompressionMeltRateFactor = decompressionMeltRateFactor,
        .meanMantleTemperatureKelvin = referenceTemperatures.meanMantleTemperatureKelvin,
        .mantleTemperatureStandardDeviationKelvin = referenceTemperatures.mantleTemperatureStandardDeviationKelvin,
        .ambientReferenceMantleTemperatureKelvin = referenceTemperatures.ambientReferenceMantleTemperatureKelvin,
        .planetaryHydrationFraction = referenceTemperatures.planetaryHydrationFraction,
        .surfaceGravityMetersPerSecondSquared = columns.parameters.surfaceGravityMetersPerSecondSquared,
        .zeroLiquidSolidFraction = 1.0 - rheology::smoothMeltMobilityFactor(0.0),
        .elapsedSeconds = elapsedSeconds,
        .cellEdgeSubductedBasaltMassKilograms = cellEdgeSubductedBasaltMassKilograms,
        .cellExtensionalDivergenceGate = cellExtensionalDivergenceGate,
        .cellLateralDivergenceFraction = cellLateralDivergenceFraction,
    };

    // Pass 1 (Cells): Sparse read-only evaluation of extensional MORB ridge / decompression melt, physical basalt-
    // melting Archean TTG nucleation, Katz (2003) hydrous subduction arcs, gravity-scaled eclogitic root delamination,
    // and Syracuse & Abers (2006) geodesic overriding-plate arc routing.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localRidgeEmplaced{};
            world::CompensatedSum localDecompressionEmplaced{};
            world::CompensatedSum localBasaltRecycled{};
            world::CompensatedSum localEdgeSubductedBasalt{};
            std::uint8_t localHasActiveArc = 0U;

            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                workspace.cellBaseActivityFlags[cellIndex] = 0U;
                workspace.cellHasOverridingArc[cellIndex] = 0U;
                workspace.cellArcTargetCount[cellIndex] = 0U;
                workspace.cellArcheanTtgMass[cellIndex] = 0.0;
                workspace.cellArcheanTtgMeltedBasaltMass[cellIndex] = 0.0;
                workspace.cellRidgeEmplacedMass[cellIndex] = 0.0;
                workspace.cellLocalRecycledBasaltMass[cellIndex] = 0.0;
                workspace.cellLocalRecycledFelsicMass[cellIndex] = 0.0;
                workspace.cellLocalSubductedIronFraction[cellIndex] = 0.0;
                workspace.cellDelaminatedBasaltMass[cellIndex] = 0.0;
                workspace.cellDelaminatedSurfaceIronMass[cellIndex] = 0.0;
                workspace.cellSegregatedCoreIronEnergy[cellIndex] = 0.0;
                workspace.cellDelaminatedLithosphereMeters[cellIndex] = 0.0;
                workspace.cellLocalSubductionVolatileRecycleFraction[cellIndex] = 0.0;

                CellDifferentiationDelta delta{};
                if (cellIndex < parameters.cellEdgeSubductedBasaltMassKilograms.size()) {
                    delta.edgeSubductedBasaltMassKilograms = parameters.cellEdgeSubductedBasaltMassKilograms[cellIndex];
                }
                detail::evaluateCellRidgeAndDecompressionMagmatism(columns, cellIndex, parameters, workspace, delta);
                if (!delta.needsEclogiteDelamination && parameters.archeanCratonRateFactor > 0.0 &&
                    columns.mantleTemperatureKelvin[cellIndex] > archeanTtgMinimumMantleTemperatureKelvin &&
                    delta.solidFraction > 0.25 && columns.lithosphereThicknessMeters[cellIndex] > 8'000.0 &&
                    (columns.basaltThicknessMeters[cellIndex] > archeanTtgMinimumBasaltThicknessMeters ||
                     delta.basaltMassDeltaKilograms > 0.0)) {
                    detail::evaluateCellArcheanCratonNucleation(columns, cellIndex, parameters, workspace, delta);
                }
                if ((delta.needsBasaltSubduction || delta.needsEclogiteDelamination ||
                     delta.edgeSubductedBasaltMassKilograms > 0.0) &&
                    delta.solidFraction > 0.05) {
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
                if (delta.hasSubductionOrDelamination && delta.basaltRecycledMassKilograms > 0.0) {
                    world::accumulate(localBasaltRecycled, delta.basaltRecycledMassKilograms);
                }
                if (delta.edgeSubductedBasaltMassKilograms > 0.0) {
                    world::accumulate(localEdgeSubductedBasalt, delta.edgeSubductedBasaltMassKilograms);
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
            workspace.chunkEdgeSubductedBasalt[chunkIndex] = world::combined(localEdgeSubductedBasalt);
        });

    bool hasAnyActiveArc = false;
    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        hasAnyActiveArc = hasAnyActiveArc || (workspace.chunkHasActiveArc[chunkIndex] != 0U);
    }

    // Pass 2 (Cells, skipped if no active overriding arc): deterministic multi-ring incoming arc gather & limiters.
    if (hasAnyActiveArc) {
        detail::computeIncomingArcLimiters(columns, *compactGeometry, workspace, workQueue);
    }

    // Pass 3 (Cells): Gather finalized incoming + outgoing arc transfers jointly under one ceiling and commit.
    detail::gatherAndCommitCrustalDifferentiationPass(columns, *compactGeometry, hasAnyActiveArc, workspace, summary,
                                                      workQueue, surfaceResurfacingOut, elapsedSeconds);
}

} // namespace derivean::simulation::columnTectonics
