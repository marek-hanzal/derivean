#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveEditFinalizer.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveFlowOverlays.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlayFootprints.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricRegionalCoupling.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricStratifiedCoupling.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnGrid.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Applies active live surface modifiers (localized surface flow, bolide craters, deposited voxels, seismic fissures,
// rockfall carves, and deposited talus) in canonical order onto an evaluated volumetric column.
inline bool applyVolumetricLiveReliefOverlaysToColumn(
    const surfaceExplorer::SurfaceRelief* liveRelief, glm::dvec3 surfaceDirectionUnit, double filterWidthMeters,
    bool includeDepositedVoxels, VolumetricTerrainColumnContext& contextInOut,
    const glm::vec3* dryBedAlbedoRgb = nullptr, bool applyLiveWaterFlowOverlay = true,
    bool preserveOpenWaterUnderAmbientWaves = false, bool applyLiveNonWaterFlowOverlay = true) noexcept {
    if (liveRelief == nullptr) {
        return false;
    }
    bool modified = false;
    if (liveRelief->localFlow && surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*liveRelief->localFlow) &&
        !liveRelief->localFlow->ambientOnly) {
        const auto& localFlow = *liveRelief->localFlow;
        if (localFlow.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water) {
            if (applyLiveNonWaterFlowOverlay) {
                modified = applyNonWaterLocalFlowToVolumetricColumn(localFlow, surfaceDirectionUnit, filterWidthMeters,
                                                                    contextInOut);
            }
        } else if (applyLiveWaterFlowOverlay) {
            modified = applyWaterLocalFlowToVolumetricColumn(localFlow, surfaceDirectionUnit, filterWidthMeters,
                                                             contextInOut, preserveOpenWaterUnderAmbientWaves);
        }
    }

    const double previousSolidBedElevationMeters = contextInOut.solidBedElevationMeters;
    const bool hadWaterSurfaceBeforeLiveEdit =
        contextInOut.hasWater && std::isfinite(contextInOut.waterSurfaceElevationMeters);
    const double preEditTrueBedElevationMeters =
        hadWaterSurfaceBeforeLiveEdit
            ? (contextInOut.waterSurfaceElevationMeters - std::max(0.0, contextInOut.waterDepthMeters))
            : previousSolidBedElevationMeters;
    const bool hadOpenWaterBeforeLiveEdit = hadWaterSurfaceBeforeLiveEdit && !contextInOut.consolidatedSeaIce;
    const glm::vec3 preservedDryBedAlbedoRgb =
        dryBedAlbedoRgb != nullptr ? *dryBedAlbedoRgb : contextInOut.dryBedAlbedoRgb;
    const bool hasPreservedDryBedAlbedo = glm::dot(preservedDryBedAlbedoRgb, preservedDryBedAlbedoRgb) > 1.0e-12f;
    glm::vec3 editedAlbedoRgb = (hadOpenWaterBeforeLiveEdit && hasPreservedDryBedAlbedo) ? preservedDryBedAlbedoRgb
                                                                                         : contextInOut.matteAlbedoRgb;
    bool liveSurfaceEdited = false;

    if (liveRelief->liveBolideCraters &&
        surfaceBolides::hasActiveLiveBolideCraters(liveRelief->liveBolideCraters.get()) &&
        surfaceBolides::applyLiveBolideCraterLedgerOverlay(
            *liveRelief->liveBolideCraters, surfaceDirectionUnit, contextInOut.solidBedElevationMeters,
            contextInOut.surfaceTemperatureKelvin, editedAlbedoRgb, includeDepositedVoxels)) {
        liveSurfaceEdited = true;
    }
    if (liveRelief->liveSeismicEdits &&
        seismicMechanics::hasActiveLiveSeismicEdits(liveRelief->liveSeismicEdits.get()) &&
        seismicMechanics::applyLiveSeismicLedgerOverlay(
            *liveRelief->liveSeismicEdits, surfaceDirectionUnit, contextInOut.solidBedElevationMeters,
            contextInOut.surfaceTemperatureKelvin, editedAlbedoRgb, includeDepositedVoxels)) {
        liveSurfaceEdited = true;
    }
    if (liveSurfaceEdited) {
        finalizeLiveEditedVolumetricColumn(contextInOut, previousSolidBedElevationMeters, preEditTrueBedElevationMeters,
                                           preservedDryBedAlbedoRgb, hasPreservedDryBedAlbedo, editedAlbedoRgb);
        modified = true;
    }
    return modified;
}

[[nodiscard]] inline bool hasAmbientOnlyUniformShaderCooling(
    const surfaceExplorer::SurfaceRelief* liveRelief) noexcept {
    return liveRelief != nullptr && liveRelief->localFlow &&
           surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*liveRelief->localFlow) &&
           liveRelief->localFlow->ambientOnly && liveRelief->localFlow->useUniformAmbientShaderCooling;
}

inline void applyUniformAmbientCoolingToAnchorColumn(const surfaceExplorer::SurfaceRelief* liveRelief,
                                                     VolumetricTerrainColumnContext& anchorColumnInOut) noexcept {
    if (liveRelief == nullptr || !liveRelief->localFlow ||
        !surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*liveRelief->localFlow) ||
        !liveRelief->localFlow->useUniformAmbientShaderCooling || liveRelief->localFlow->ambientOnly ||
        anchorColumnInOut.hasWater || anchorColumnInOut.isArchetypeFallbackGrey ||
        anchorColumnInOut.primaryArchetype != terrainArchetypes::ArchetypeIdentifier::MoltenSilicateOcean) {
        return;
    }
    const float cooledKelvin = surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(
        *liveRelief->localFlow, anchorColumnInOut.archetypeTemperatureKelvin);
    anchorColumnInOut.archetypeTemperatureKelvin = cooledKelvin;
    anchorColumnInOut.surfaceTemperatureKelvin = cooledKelvin;
    anchorColumnInOut.archetypeWorldContext.surfaceTemperatureKelvin = static_cast<double>(cooledKelvin);
}

inline void updateVolumetricColumnGridActiveEnvelope(VolumetricTerrainColumnGrid& columnGridInOut) noexcept {
    const std::uint32_t cornerStride = columnGridInOut.cornerCountPerSide;
    const std::uint32_t activeCornerCount = volumetricBrickCellsPerSide + volumetricBrickApronCells + 1U;
    for (std::uint32_t cornerZ = 0U; cornerZ < activeCornerCount; ++cornerZ) {
        for (std::uint32_t cornerX = 0U; cornerX < activeCornerCount; ++cornerX) {
            const VolumetricTerrainColumnContext& corner =
                columnGridInOut.cornerColumns[static_cast<std::size_t>(cornerZ) * cornerStride + cornerX];
            const double bedMeters = corner.solidBedElevationMeters;
            columnGridInOut.minimumSolidBedElevationMeters =
                std::min(columnGridInOut.minimumSolidBedElevationMeters, bedMeters);
            columnGridInOut.maximumSolidBedElevationMeters =
                std::max(columnGridInOut.maximumSolidBedElevationMeters, bedMeters);
            const auto extents = computeVolumetricColumnVerticalExtentsMeters(corner);
            columnGridInOut.minimumEnvelopeElevationMeters =
                std::min(columnGridInOut.minimumEnvelopeElevationMeters, bedMeters - extents.undercutMeters);
            columnGridInOut.maximumEnvelopeElevationMeters = std::max(columnGridInOut.maximumEnvelopeElevationMeters,
                                                                      bedMeters + extents.overhangAndCryosphereMeters);
            expandEnvelopeForStratifiedTiles(corner.stratifiedContinuumTiles,
                                             columnGridInOut.minimumEnvelopeElevationMeters,
                                             columnGridInOut.maximumEnvelopeElevationMeters);
        }
    }
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
