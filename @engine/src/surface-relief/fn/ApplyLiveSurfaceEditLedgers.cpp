#include "surface-relief/fn/ApplyLiveSurfaceEditLedgers.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/InternalGeologicalLayerStack.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceExplorer {
namespace {

// Matches the 0.50 consolidated floating-ice threshold shared with volumetric terrain and opaque-pass rendering so
// live impacts on continuous floating ice sheets share exact elevation and open-water punch-through parity.
constexpr float consolidatedFloatingSurfaceIceThreshold = 0.50f;

} // namespace

bool applyLiveSurfaceEditLedgersToSample(const SurfaceRelief& relief, glm::dvec3 surfaceDirection,
                                         bool includeDepositedBolideVoxels, SurfaceMaterialSample& sampleInOut,
                                         double& elevationMetersInOut) noexcept {
    const bool hasLiveCraters =
        relief.liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief.liveBolideCraters.get());
    const bool hasLiveSeismicEdits =
        relief.liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief.liveSeismicEdits.get());
    if (!hasLiveCraters && !hasLiveSeismicEdits) {
        return false;
    }

    const auto& preEditWater = sampleInOut.oceanSurfaceDecomposition;
    const bool hadWaterSurface =
        preEditWater.hasWater && std::isfinite(preEditWater.waterSurfaceReferenceElevationMeters);
    const double preservedWaterReferenceElevationMeters = preEditWater.waterSurfaceReferenceElevationMeters;
    const double preservedLiquidWaveDisplacementMeters =
        std::isfinite(preEditWater.liquidWaveDisplacementMeters) ? preEditWater.liquidWaveDisplacementMeters : 0.0;
    const double liquidWaterElevationMeters =
        preservedWaterReferenceElevationMeters + preservedLiquidWaveDisplacementMeters;
    const bool wasConsolidatedSurfaceIce =
        hadWaterSurface && preEditWater.seaIceBlendWeight >= consolidatedFloatingSurfaceIceThreshold;
    const double preEditTrueBedElevationMeters =
        hadWaterSurface
            ? ((std::isfinite(preEditWater.solidBedElevationMeters) &&
                preEditWater.solidBedElevationMeters < preservedWaterReferenceElevationMeters)
                   ? preEditWater.solidBedElevationMeters
                   : (preservedWaterReferenceElevationMeters - std::max(0.0, preEditWater.effectiveWaterDepthMeters)))
            : elevationMetersInOut;
    const bool hasPreEditDryBedAlbedo = glm::dot(preEditWater.dryBedAlbedoRgb, preEditWater.dryBedAlbedoRgb) > 1.0e-12f;
    const glm::vec3 preservedDryBedAlbedoRgb = preEditWater.dryBedAlbedoRgb;
    const float previousSeabedWetnessFraction = preEditWater.seabedWetnessFraction;

    double editedSolidElevationMeters =
        (hadWaterSurface && !wasConsolidatedSurfaceIce) ? preEditTrueBedElevationMeters : elevationMetersInOut;
    float editedSurfaceTemperatureKelvin = sampleInOut.surfaceTemperatureKelvin;
    glm::vec3 editedAlbedoRgb = (hadWaterSurface && !wasConsolidatedSurfaceIce && hasPreEditDryBedAlbedo)
                                    ? preservedDryBedAlbedoRgb
                                    : sampleInOut.matteAlbedoRgb;
    ImpactCraterOpticalState editedCraterOptical = sampleInOut.impactCraterOptical;
    if (hadWaterSurface && !wasConsolidatedSurfaceIce) {
        editedCraterOptical.overlayBlendWeight = 0.0f;
    }
    bool liveSurfaceEdited = false;

    if (hasLiveCraters &&
        surfaceBolides::applyLiveBolideCraterLedgerOverlay(
            *relief.liveBolideCraters, surfaceDirection, editedSolidElevationMeters, editedSurfaceTemperatureKelvin,
            editedAlbedoRgb, includeDepositedBolideVoxels, &editedCraterOptical)) {
        liveSurfaceEdited = true;
    }
    if (hasLiveSeismicEdits && seismicMechanics::applyLiveSeismicLedgerOverlay(
                                   *relief.liveSeismicEdits, surfaceDirection, editedSolidElevationMeters,
                                   editedSurfaceTemperatureKelvin, editedAlbedoRgb, includeDepositedBolideVoxels)) {
        liveSurfaceEdited = true;
    }
    if (!liveSurfaceEdited) {
        return false;
    }

    sampleInOut.surfaceTemperatureKelvin = editedSurfaceTemperatureKelvin;
    sampleInOut.impactCraterOptical = editedCraterOptical;
    sampleInOut.opticalProperties = applyVolcanicOverlaySurfaceOpticalProperties(sampleInOut.opticalProperties, 1.0f,
                                                                                 sampleInOut.surfaceTemperatureKelvin);

    if (hadWaterSurface && editedSolidElevationMeters < liquidWaterElevationMeters) {
        auto& waterState = sampleInOut.oceanSurfaceDecomposition;
        const double updatedSolidBedMeters = wasConsolidatedSurfaceIce
                                                 ? std::min(preEditTrueBedElevationMeters, editedSolidElevationMeters)
                                                 : editedSolidElevationMeters;
        const glm::vec3 updatedDryBedAlbedoRgb =
            (wasConsolidatedSurfaceIce && hasPreEditDryBedAlbedo) ? preservedDryBedAlbedoRgb : editedAlbedoRgb;
        waterState.hasWater = true;
        waterState.hasNearbyWaterSurface = true;
        waterState.solidBedElevationMeters = updatedSolidBedMeters;
        waterState.waterSurfaceReferenceElevationMeters = preservedWaterReferenceElevationMeters;
        waterState.liquidWaveDisplacementMeters = preservedLiquidWaveDisplacementMeters;
        waterState.effectiveWaterDepthMeters = std::max(0.0, liquidWaterElevationMeters - updatedSolidBedMeters);
        waterState.planetaryWaterDepthMeters =
            std::max(0.0, preservedWaterReferenceElevationMeters - updatedSolidBedMeters);
        waterState.seaIceFreeboardDeltaMeters = 0.0;
        waterState.seaIceDraftMeters = 0.0;
        waterState.seaIceBlendWeight = 0.0f;
        waterState.seaIceConcentrationFraction = 0.0f;
        waterState.seaIceThicknessMeters = 0.0f;
        waterState.marginalIcePenetrationMeters = 0.0f;
        waterState.effectiveFloeDiameterMeters = 0.0f;
        waterState.seaIceSurfaceAlbedoRgb = glm::vec3{0.0f};
        waterState.dryBedAlbedoRgb = updatedDryBedAlbedoRgb;
        const float depthWetnessFraction =
            static_cast<float>(magmaCrustSmoothRamp(waterState.effectiveWaterDepthMeters, 0.0, 0.05));
        waterState.seabedWetnessFraction =
            std::clamp(std::max(previousSeabedWetnessFraction, depthWetnessFraction), 0.0f, 1.0f);

        elevationMetersInOut = liquidWaterElevationMeters;
        sampleInOut.column = makeSurfaceVoxelColumn(elevationMetersInOut);
        sampleInOut.matteAlbedoRgb =
            evaluatePopeFryWaterAlbedoRgb(waterState.dryBedAlbedoRgb, waterState.effectiveWaterDepthMeters,
                                          static_cast<double>(waterState.seabedWetnessFraction));
        applyCoastalSwashSurfaceOpticalProperties(sampleInOut.opticalProperties,
                                                  static_cast<double>(waterState.seabedWetnessFraction));
        sampleInOut.opticalProperties =
            sanitizeSurfaceOpticalProperties(sampleInOut.opticalProperties, sampleInOut.surfaceTemperatureKelvin);
        sampleInOut.layerStack = applyVolcanicOverlayToSurfaceMaterialLayerStack(
            sampleInOut.layerStack, waterState.dryBedAlbedoRgb, 1.0f, sampleInOut.surfaceTemperatureKelvin);
        sampleInOut.layerStack.snowBlanketFraction = 0.0f;
        sampleInOut.layerStack.glacialBlueIceFraction = 0.0f;
    } else {
        elevationMetersInOut = editedSolidElevationMeters;
        sampleInOut.column = makeSurfaceVoxelColumn(elevationMetersInOut);
        sampleInOut.matteAlbedoRgb = editedAlbedoRgb;
        sampleInOut.layerStack = applyVolcanicOverlayToSurfaceMaterialLayerStack(
            sampleInOut.layerStack, sampleInOut.matteAlbedoRgb, 1.0f, sampleInOut.surfaceTemperatureKelvin);
        clearSurfaceSampleOceanWaterState(sampleInOut);
    }
    return true;
}

} // namespace derivean::engine::surfaceExplorer
