#pragma once

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveEditFinalizer.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveFlowOverlays.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlayFootprints.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainColumnContext.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Applies active live surface modifiers (localized surface flow, bolide craters, deposited voxels, seismic fissures,
// rockfall carves, and deposited talus) in canonical order onto an evaluated volumetric column.
inline bool applyVolumetricLiveReliefOverlaysToColumn(const surfaceExplorer::SurfaceRelief* liveRelief,
                                                      glm::dvec3 surfaceDirectionUnit, double filterWidthMeters,
                                                      bool includeDepositedVoxels,
                                                      VolumetricTerrainColumnContext& contextInOut,
                                                      const glm::vec3* dryBedAlbedoRgb = nullptr,
                                                      bool applyLiveWaterFlowOverlay = true,
                                                      bool preserveOpenWaterUnderAmbientWaves = false) noexcept {
    if (liveRelief == nullptr) {
        return false;
    }
    bool modified = false;
    if (liveRelief->localFlow && surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*liveRelief->localFlow) &&
        !liveRelief->localFlow->ambientOnly) {
        const auto& localFlow = *liveRelief->localFlow;
        if (localFlow.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water) {
            modified = applyNonWaterLocalFlowToVolumetricColumn(localFlow, surfaceDirectionUnit, filterWidthMeters,
                                                                contextInOut);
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

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
