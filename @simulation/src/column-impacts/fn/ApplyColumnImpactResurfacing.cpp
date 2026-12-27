#include "column-impacts/fn/AdvectColumnImpactCatalogInternal.hpp"

#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/fn/EvaluateColumnAeolianCraterExposure.hpp"
#include "column-impacts/fn/SampleColumnImpactProperties.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnImpacts::detail {

void resetMoltenCellImpactCatalog(crustalImpacts::ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                  std::uint32_t previousGeneration, const core::Vector3Double& cellDirection) noexcept {
    catalog.cellImpactFluencePerSquareKilometer[cellIndex] = 0.0F;
    catalog.cellImpactBurialDepthMeters[cellIndex] = 0.0F;
    catalog.cellImpactDegradation[cellIndex] = 0.0F;
    catalog.cellImpactHistoryTracks[cellIndex] = crustalImpacts::CellImpactHistoryTrack{};
    catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex].fill(0.0F);
    catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex] = 0.0F;
    catalog.cellMesoscaleBandHistoryTracks[cellIndex].fill(crustalImpacts::CellImpactHistoryTrack{});
    catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(cellDirection.coordinateX);
    catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(cellDirection.coordinateY);
    catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(cellDirection.coordinateZ);
    catalog.cellSurfaceGenerationId[cellIndex] =
        (previousGeneration & 1U) == 0U ? (previousGeneration + 1U) : previousGeneration;
}

void applyCellSurfaceResurfacingAndRelaxation(planetColumns::PlanetColumns& columns,
                                              const ColumnImpactAdvectionParameters& parameters,
                                              const ColumnImpactSurfaceResurfacing& surfaceResurfacing,
                                              std::uint32_t cellIndex, double competence,
                                              const core::Vector3Double& cellDirection, float sourceOriginX,
                                              float sourceOriginY, float sourceOriginZ,
                                              AdvectedCellImpactState& state) noexcept {
    auto& catalog = columns.impactCraters;
    double resurfacingOpticalIncrement = 0.0;
    if (cellIndex < surfaceResurfacing.cellStepResurfacingFraction.size()) {
        const double survival =
            std::clamp(1.0 - static_cast<double>(surfaceResurfacing.cellStepResurfacingFraction[cellIndex]), 0.0, 1.0);
        if (survival <= completeResurfacingSurvivalThreshold) {
            state.generationIdentifier += 2U;
            state.materialOrigin = cellDirection;
            state.originModified = true;
            state.fluencePerSquareKilometer = 0.0;
            state.burialDepthMeters = 0.0;
            state.degradationOpticalDepth = 0.0;
            state.historyTrack = crustalImpacts::CellImpactHistoryTrack{};
            state.bandFluencePerSquareKilometer.fill(0.0);
            state.bandDegradationOpticalDepth.fill(0.0);
            state.bandHistoryTracks.fill(crustalImpacts::CellImpactHistoryTrack{});
        } else if (survival < 1.0) {
            resurfacingOpticalIncrement = -std::log(survival);
        }
    }

    const double eruptiveBurialIncrement =
        cellIndex < surfaceResurfacing.cellStepEruptiveBurialMeters.size()
            ? std::max(0.0, static_cast<double>(surfaceResurfacing.cellStepEruptiveBurialMeters[cellIndex]))
            : 0.0;
    const double rawSedimentBurialMeters =
        cellIndex < surfaceResurfacing.cellStepSedimentBurialMeters.size()
            ? static_cast<double>(surfaceResurfacing.cellStepSedimentBurialMeters[cellIndex])
            : 0.0;
    const double sedimentBurialIncrement =
        (std::isfinite(rawSedimentBurialMeters) && rawSedimentBurialMeters > 0.0) ? rawSedimentBurialMeters : 0.0;
    const double totalBurialIncrement = eruptiveBurialIncrement + sedimentBurialIncrement;
    const double rawErodedRockDepthMeters =
        cellIndex < surfaceResurfacing.cellStepErodedRockDepthMeters.size()
            ? static_cast<double>(surfaceResurfacing.cellStepErodedRockDepthMeters[cellIndex])
            : 0.0;
    const double erodedRockDepthIncrement =
        (std::isfinite(rawErodedRockDepthMeters) && rawErodedRockDepthMeters > 0.0) ? rawErodedRockDepthMeters : 0.0;
    const double addedFluence = parameters.stepFluencePerSquareKilometer * competence;
    const double tectonicOpticalIncrement = (columns.strainRatePerSecond[cellIndex] * parameters.durationSeconds) /
                                            crustalImpacts::craterTectonicDegradationStrainScale;
    const double aeolianExposure = parameters.aeolianBaseOpticalIncrement > 0.0
                                       ? computeColumnAeolianCraterExposureFactor(
                                             columns, cellIndex, parameters.unroutedAeolianSeaLevelElevationMeters)
                                       : 0.0;
    const double aeolianOpticalIncrement = parameters.aeolianBaseOpticalIncrement * competence * aeolianExposure;
    const double erosionOpticalIncrement =
        erodedRockDepthIncrement > 0.0
            ? (erodedRockDepthIncrement /
               std::max(parameters.referenceDenudationReliefScaleMeters, minimumCraterDenudationReliefScaleMeters))
            : 0.0;

    const double updatedFluence = state.fluencePerSquareKilometer + addedFluence;
    const double updatedBurial =
        std::min(state.burialDepthMeters + totalBurialIncrement, crustalImpacts::maximumCumulativeBurialDepthMeters);
    const double updatedOpticalDepth = state.degradationOpticalDepth + std::max(0.0, tectonicOpticalIncrement) +
                                       resurfacingOpticalIncrement + aeolianOpticalIncrement + erosionOpticalIncrement;

    catalog.cellSurfaceGenerationId[cellIndex] = state.generationIdentifier;
    if (state.originModified) {
        catalog.cellMaterialOriginX[cellIndex] = static_cast<float>(state.materialOrigin.coordinateX);
        catalog.cellMaterialOriginY[cellIndex] = static_cast<float>(state.materialOrigin.coordinateY);
        catalog.cellMaterialOriginZ[cellIndex] = static_cast<float>(state.materialOrigin.coordinateZ);
    } else {
        catalog.cellMaterialOriginX[cellIndex] = sourceOriginX;
        catalog.cellMaterialOriginY[cellIndex] = sourceOriginY;
        catalog.cellMaterialOriginZ[cellIndex] = sourceOriginZ;
    }
    catalog.cellImpactFluencePerSquareKilometer[cellIndex] = static_cast<float>(updatedFluence);
    catalog.cellImpactBurialDepthMeters[cellIndex] = static_cast<float>(updatedBurial);
    catalog.cellImpactDegradation[cellIndex] =
        static_cast<float>(std::clamp(1.0 - std::exp(-std::min(updatedOpticalDepth, 60.0)), 0.0, 1.0));
    if (addedFluence > 0.0 || totalBurialIncrement > 0.0 || tectonicOpticalIncrement > 0.0 ||
        resurfacingOpticalIncrement > 0.0 || aeolianOpticalIncrement > 0.0 || erosionOpticalIncrement > 0.0) {
        if (state.historyTrack.knotCount == 0U &&
            (state.fluencePerSquareKilometer > 0.0 || state.burialDepthMeters > 0.0 ||
             state.degradationOpticalDepth > 0.0)) {
            crustalImpacts::appendCellImpactHistoryKnot(state.historyTrack, state.fluencePerSquareKilometer,
                                                        state.burialDepthMeters, state.degradationOpticalDepth);
        }
        crustalImpacts::appendCellImpactHistoryKnot(state.historyTrack, updatedFluence, updatedBurial,
                                                    updatedOpticalDepth);
    }
    catalog.cellImpactHistoryTracks[cellIndex] = state.historyTrack;

    // Per-band transmitted fluence, band-radius-scaled aeolian abrasion (~R_band^-2), semigroup-invariant
    // fluvial/glacial/coastal denudation (Craddock & Howard 2002; Howard 2007), and Solomon-Comer-Head viscoelastic
    // relaxation on large mesoscale bands (Band 0: 4-30 km, Band 1: 1.2-4 km).
    for (std::uint32_t bandIndex = 0U; bandIndex < crustalImpacts::mesoscaleBandCount; ++bandIndex) {
        const double bandAddedFluence = parameters.stepBandFluencePerSquareKilometer[bandIndex] * competence;
        const double bandAeolianOpticalIncrement =
            parameters.bandAeolianBaseOpticalIncrement[bandIndex] * competence * aeolianExposure;
        const double bandErosionOpticalIncrement =
            erodedRockDepthIncrement > 0.0
                ? (erodedRockDepthIncrement / std::max(parameters.bandDenudationReliefScaleMeters[bandIndex],
                                                       minimumCraterDenudationReliefScaleMeters))
                : 0.0;
        const double bandViscousOpticalIncrement =
            bandIndex <= 1U ? (computeColumnCraterViscousRelaxationRatePerSecond(
                                   columns, cellIndex, parameters.bandCharacteristicDiameterMeters[bandIndex],
                                   parameters.gravityMetersPerSecondSquared) *
                               parameters.durationSeconds)
                            : 0.0;
        const double updatedBandFluence = state.bandFluencePerSquareKilometer[bandIndex] + bandAddedFluence;
        const double updatedBandOpticalDepth = state.bandDegradationOpticalDepth[bandIndex] +
                                               std::max(0.0, tectonicOpticalIncrement) + resurfacingOpticalIncrement +
                                               bandAeolianOpticalIncrement + bandErosionOpticalIncrement +
                                               bandViscousOpticalIncrement;
        catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex][bandIndex] =
            static_cast<float>(updatedBandFluence);
        if (bandAddedFluence > 0.0 || totalBurialIncrement > 0.0 || tectonicOpticalIncrement > 0.0 ||
            resurfacingOpticalIncrement > 0.0 || bandAeolianOpticalIncrement > 0.0 ||
            bandErosionOpticalIncrement > 0.0 || bandViscousOpticalIncrement > 0.0) {
            if (state.bandHistoryTracks[bandIndex].knotCount == 0U &&
                (state.bandFluencePerSquareKilometer[bandIndex] > 0.0 || state.burialDepthMeters > 0.0 ||
                 state.bandDegradationOpticalDepth[bandIndex] > 0.0)) {
                crustalImpacts::appendCellImpactHistoryKnot(
                    state.bandHistoryTracks[bandIndex], state.bandFluencePerSquareKilometer[bandIndex],
                    state.burialDepthMeters, state.bandDegradationOpticalDepth[bandIndex]);
            }
            crustalImpacts::appendCellImpactHistoryKnot(state.bandHistoryTracks[bandIndex], updatedBandFluence,
                                                        updatedBurial, updatedBandOpticalDepth);
        }
        catalog.cellMesoscaleBandHistoryTracks[cellIndex][bandIndex] = state.bandHistoryTracks[bandIndex];
    }
    catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex] =
        catalog.cellImpactFluencePerSquareKilometer[cellIndex];
}

} // namespace derivean::simulation::columnImpacts::detail
