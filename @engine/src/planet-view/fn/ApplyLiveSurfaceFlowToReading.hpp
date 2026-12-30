#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "planet-view/schema/SurfaceCausalAttribution.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateSolidifiedBasaltCrust.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::planetView::detail {

struct LiveSurfaceFlowReadingOverlay {
    bool overlayAppliedAtDirection = false;
    bool ambientSkinAdjusted = false;
    bool isNonWaterFlow = false;
    double skinTemperatureKelvin = 0.0;
    double liquidMassFraction = 0.0;
    double waterDepthMeters = 0.0;
    double surfaceIceFraction = 0.0;
    glm::vec3 matteAlbedoRgb{0.0f};
    surfaceExplorer::SurfaceOpticalProperties opticalProperties{};
};

[[nodiscard]] inline LiveSurfaceFlowReadingOverlay evaluateLiveSurfaceFlowReadingOverlay(
    const planetRun::Snapshot& snapshot, const core::Vector3Double& unitDirection,
    const surfaceExplorer::AuthoritativeCrustalReliefData* cachedRelief,
    const surfaceExplorer::SurfaceRelief* liveSurfaceRelief) noexcept {
    LiveSurfaceFlowReadingOverlay result{};
    if (liveSurfaceRelief == nullptr || !liveSurfaceRelief->localFlow ||
        !surfaceExplorer::hasValidLocalSurfaceFlowSnapshot(*liveSurfaceRelief->localFlow)) {
        return result;
    }
    if (liveSurfaceRelief->sourceRunIdentity != 0U &&
        (liveSurfaceRelief->sourceRunIdentity != snapshot.runIdentity ||
         liveSurfaceRelief->sourceMatterRevision != snapshot.revision())) {
        return result;
    }

    const auto& localFlow = *liveSurfaceRelief->localFlow;
    const surfaceExplorer::PlanetarySurfaceRelief* planetary =
        (liveSurfaceRelief->planetaryCells &&
         surfaceExplorer::hasValidPlanetarySurfaceRelief(*liveSurfaceRelief->planetaryCells))
            ? liveSurfaceRelief->planetaryCells.get()
            : ((cachedRelief != nullptr && surfaceExplorer::hasValidPlanetarySurfaceRelief(cachedRelief->relief))
                   ? &cachedRelief->relief
                   : nullptr);
    const glm::dvec3 surfaceDirectionUnit{unitDirection.coordinateX, unitDirection.coordinateY,
                                          unitDirection.coordinateZ};
    double elevationMeters = 0.0;
    surfaceExplorer::SurfaceMaterialSample sample{};
    if (planetary != nullptr) {
        std::uint32_t hintTriangleIndex = surfaceExplorer::invalidDelaunayTriangleHint;
        sample = surfaceExplorer::samplePlanetarySurfaceWithHint(*planetary, surfaceDirectionUnit, hintTriangleIndex,
                                                                 &elevationMeters);
    } else {
        const auto datum = surfaceExplorer::sampleAuthoritativeSurfaceDatum(snapshot, unitDirection, false);
        elevationMeters = datum.elevationMeters;
        sample.column = surfaceExplorer::makeSurfaceVoxelColumn(elevationMeters);
        sample.surfaceTemperatureKelvin = static_cast<float>(datum.skinTemperatureKelvin);
        sample.matteAlbedoRgb = surfaceExplorer::defaultMatteSurfaceAlbedoRgb;
    }

    const float rawSurfaceTemperatureKelvin = sample.surfaceTemperatureKelvin;
    const float cooledTemperatureKelvin =
        surfaceExplorer::evaluateAmbientQuiescentSkinTemperatureKelvin(localFlow, rawSurfaceTemperatureKelvin);
    sample.surfaceTemperatureKelvin = cooledTemperatureKelvin;
    if (std::isfinite(cooledTemperatureKelvin) &&
        std::abs(cooledTemperatureKelvin - rawSurfaceTemperatureKelvin) > 1.0e-4f) {
        result.ambientSkinAdjusted = true;
        result.skinTemperatureKelvin = static_cast<double>(cooledTemperatureKelvin);
    }

    if (localFlow.ambientOnly) {
        return result;
    }
    if (!surfaceExplorer::applyLocalSurfaceFlowOverlayToSurfaceSample(localFlow, surfaceDirectionUnit, 0.25, false,
                                                                      sample, elevationMeters)) {
        return result;
    }

    result.overlayAppliedAtDirection = true;
    result.isNonWaterFlow = localFlow.fluidKind != surfaceExplorer::SurfaceFlowFluidKind::Water;
    result.skinTemperatureKelvin =
        (std::isfinite(sample.surfaceTemperatureKelvin) && sample.surfaceTemperatureKelvin > 0.0f)
            ? static_cast<double>(sample.surfaceTemperatureKelvin)
            : static_cast<double>(rawSurfaceTemperatureKelvin);
    result.liquidMassFraction = std::isfinite(sample.liquidMassFraction)
                                    ? std::clamp(static_cast<double>(sample.liquidMassFraction), 0.0, 1.0)
                                    : 0.0;
    const auto& ocean = sample.oceanSurfaceDecomposition;
    const bool hasLocalWater =
        ocean.hasWater && std::isfinite(ocean.effectiveWaterDepthMeters) && ocean.effectiveWaterDepthMeters > 0.0;
    if (hasLocalWater) {
        result.waterDepthMeters =
            (std::isfinite(ocean.planetaryWaterDepthMeters) &&
             ocean.planetaryWaterDepthMeters > surfaceFlowPatch::defaultLocalFlowMaximumFreeSurfaceLayerDepthMeters)
                ? ocean.planetaryWaterDepthMeters
                : ocean.effectiveWaterDepthMeters;
        const double concentration = std::isfinite(ocean.seaIceConcentrationFraction)
                                         ? std::clamp(static_cast<double>(ocean.seaIceConcentrationFraction), 0.0, 1.0)
                                         : 0.0;
        const double blend = std::isfinite(ocean.seaIceBlendWeight)
                                 ? std::clamp(static_cast<double>(ocean.seaIceBlendWeight), 0.0, 1.0)
                                 : 0.0;
        const double shorelineIceTaper = surfaceExplorer::smoothSurfaceRamp(result.waterDepthMeters, 0.05, 0.60);
        result.surfaceIceFraction = concentration > 0.0 ? (concentration * shorelineIceTaper) : blend;
    }
    result.matteAlbedoRgb = sample.matteAlbedoRgb;
    result.opticalProperties = sample.opticalProperties;
    return result;
}

inline void applyLiveSurfaceFlowOverlayToAttribution(const LiveSurfaceFlowReadingOverlay& overlay,
                                                     SurfaceCausalAttribution& attributionInOut) noexcept {
    if (!overlay.overlayAppliedAtDirection) {
        return;
    }
    attributionInOut.waterDepthMeters = std::max(0.0, overlay.waterDepthMeters);
    attributionInOut.surfaceIceFraction = std::clamp(overlay.surfaceIceFraction, 0.0, 1.0);
    if (std::isfinite(overlay.matteAlbedoRgb.r) && std::isfinite(overlay.matteAlbedoRgb.g) &&
        std::isfinite(overlay.matteAlbedoRgb.b)) {
        attributionInOut.matteAlbedoRed = static_cast<double>(overlay.matteAlbedoRgb.r);
        attributionInOut.matteAlbedoGreen = static_cast<double>(overlay.matteAlbedoRgb.g);
        attributionInOut.matteAlbedoBlue = static_cast<double>(overlay.matteAlbedoRgb.b);
    }
    attributionInOut.surfaceRoughness = static_cast<double>(overlay.opticalProperties.roughness);
    attributionInOut.surfaceWetness = static_cast<double>(overlay.opticalProperties.wetness);
    attributionInOut.snowIceCover = static_cast<double>(overlay.opticalProperties.snowIceCover);
    attributionInOut.exposedBedrockStrata = static_cast<double>(overlay.opticalProperties.exposedBedrockStrata);
}

} // namespace derivean::engine::planetView::detail
