#include "planet-surface/fn/BuildOceanWaveFieldFrameData.hpp"

#include "planet-surface/fn/OceanWaveGpuExportCache.hpp"
#include "planet-surface/fn/ProbeCoastalOceanWaveState.hpp"
#include "planet-surface/service/OceanWaveFieldTextures.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateLocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/fn/EvaluateMagmaOceanCrust.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {
namespace {

using namespace engine::surfaceExplorer;

constexpr double primaryCapillaryPatchMeters = 4.7;
constexpr double secondaryCapillaryPatchMeters = 1.65;
constexpr double primaryCapillaryAdvectionSpeedMetersPerSecond = 0.42;
constexpr double secondaryCapillaryAdvectionSpeedMetersPerSecond = 0.24;
constexpr double primaryCapillaryCosineAngle = 0.9205048534524404;
constexpr double primaryCapillarySineAngle = 0.39073112848927377;
constexpr double secondaryCapillaryCosineAngle = 0.8571673007021123;
constexpr double secondaryCapillarySineAngle = -0.5150380749100542;
constexpr double localFlowFarFieldHandoffDurationSeconds = 12.0;

[[nodiscard]] float wrapPhaseCycleFloat(double coordinateMeters, double patchLengthMeters) noexcept {
    const double normalized = coordinateMeters / std::max(patchLengthMeters, 1.0);
    const double wrapped = normalized - std::floor(normalized);
    return static_cast<float>(wrapped >= 1.0 ? 0.0 : wrapped);
}

[[nodiscard]] glm::vec2 computeAdvectedCapillaryOriginPhase(double originHorizontalMeters, double originVerticalMeters,
                                                            const glm::dvec2& windDirectionStereographic,
                                                            double advectionDistanceMeters, double cosineAngle,
                                                            double sineAngle, double patchLengthMeters) noexcept {
    const double shiftedHorizontal = originHorizontalMeters - windDirectionStereographic.x * advectionDistanceMeters;
    const double shiftedVertical = originVerticalMeters - windDirectionStereographic.y * advectionDistanceMeters;
    const double rotatedHorizontal = shiftedHorizontal * cosineAngle - shiftedVertical * sineAngle;
    const double rotatedVertical = shiftedHorizontal * sineAngle + shiftedVertical * cosineAngle;
    return {wrapPhaseCycleFloat(rotatedHorizontal, patchLengthMeters),
            wrapPhaseCycleFloat(rotatedVertical, patchLengthMeters)};
}

[[nodiscard]] glm::vec4 packVector3AndScalar(const core::Vector3Double& vector, double scalar) noexcept {
    return {static_cast<float>(vector.coordinateX), static_cast<float>(vector.coordinateY),
            static_cast<float>(vector.coordinateZ), static_cast<float>(scalar)};
}

} // namespace

OceanWaveFieldFrameData buildOceanWaveFieldFrameData(const SurfaceExplorer& explorer, const SurfaceExplorerView& view,
                                                     double radiusMeters, const SurfaceRelief* relief,
                                                     const OceanWaveFieldTextures* uploadedTextures) noexcept {
    OceanWaveFieldFrameData frameData{};
    const LocalSurfaceFlowSnapshot* authoritativeFlow =
        (relief != nullptr && relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow))
            ? relief->localFlow.get()
            : nullptr;
    // Always forward authoritative simulation time so calm bays, lakes, and pools animate physical sub-voxel
    // micro-capillary wavelets even when macro ocean swell/chop fields are inactive (.w == 0.0).
    const double authoritativeElapsedSeconds =
        authoritativeFlow != nullptr ? authoritativeFlow->sessionElapsedSeconds : 0.0;
    frameData.uniforms.elapsedSecondsWaveHeightIceDampingAndActive.x = static_cast<float>(authoritativeElapsedSeconds);
    if (relief == nullptr || !relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells) ||
        !relief->planetaryCells->hasAuthoritativeSurfaceWater) {
        return frameData;
    }

    const PlanetarySurfaceRelief& planetary = *relief->planetaryCells;
    const double safeRadiusMeters = std::max(radiusMeters > 0.0 ? radiusMeters : planetary.referenceRadiusMeters, 1.0);
    const glm::dvec3 chartFootprint =
        projectSurfaceChart(explorer.chartMeters, safeRadiusMeters) + glm::dvec3{0.0, safeRadiusMeters, 0.0};
    const glm::dvec3 observerDirectionWorld =
        glm::normalize(surfaceDirectionToWorld(explorer, glm::normalize(chartFootprint)));

    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    auto selectedOcean =
        samplePlanetarySurfaceWithHint(planetary, observerDirectionWorld, triangleHint, nullptr, nullptr, nullptr, true)
            .oceanSurfaceDecomposition;
    glm::dvec3 selectedDirectionWorld = observerDirectionWorld;
    bool foundOceanWaves = hasActiveOceanWaveState(selectedOcean);
    if (!foundOceanWaves || selectedOcean.effectiveWaterDepthMeters < offshoreOceanProbeDepthThresholdMeters) {
        foundOceanWaves =
            probeCoastalOceanWaveDirections(planetary, explorer, view, observerDirectionWorld, safeRadiusMeters,
                                            triangleHint, selectedOcean, selectedDirectionWorld);
    }
    if (!foundOceanWaves) {
        return frameData;
    }

    const LocalSurfaceFlowSnapshot* activeWaterFlow =
        (authoritativeFlow != nullptr && !authoritativeFlow->ambientOnly &&
         authoritativeFlow->fluidKind == SurfaceFlowFluidKind::Water)
            ? authoritativeFlow
            : nullptr;
    const std::uint64_t authoritativeWaveSeed =
        (authoritativeFlow != nullptr && authoritativeFlow->worldCrustSeed != 0U)
            ? authoritativeFlow->worldCrustSeed
            : derivePlanetaryBasaltCrustSeed(planetary.planetSeed);
    const simulation::columnHydrosphere::DispersiveOceanWaveQuery waveQuery{
        .surfaceDirectionUnit = {selectedDirectionWorld.x, selectedDirectionWorld.y, selectedDirectionWorld.z},
        .planetRadiusMeters = (activeWaterFlow != nullptr && activeWaterFlow->planetRadiusMeters > 0.0)
                                  ? activeWaterFlow->planetRadiusMeters
                                  : safeRadiusMeters,
        .surfaceGravityMetersPerSecondSquared =
            static_cast<double>(selectedOcean.oceanSurfaceGravityMetersPerSecondSquared),
        // Hold far-field GPU wave spectrum at a deep-water reference depth (>= 200 m) so small coastal depth shifts
        // never jump the GPU spectrum or phase; nearshore shoaling belongs to the local 2D shallow-water solver.
        .localWaterDepthMeters = std::max(selectedOcean.effectiveWaterDepthMeters, 200.0),
        .significantWaveHeightMeters = static_cast<double>(selectedOcean.oceanSignificantWaveHeightMeters),
        .peakWavePeriodSeconds = static_cast<double>(selectedOcean.oceanPeakWavePeriodSeconds),
        .dominantWaveDirectionUnit = {selectedOcean.oceanDominantWaveDirectionUnit.x,
                                      selectedOcean.oceanDominantWaveDirectionUnit.y,
                                      selectedOcean.oceanDominantWaveDirectionUnit.z},
        .elapsedSeconds = authoritativeElapsedSeconds,
        .planetSeed = authoritativeWaveSeed,
        .filterWidthMeters = 0.25,
        .seaIceConcentrationFraction = static_cast<double>(selectedOcean.seaIceConcentrationFraction),
        .seaIceThicknessMeters = static_cast<double>(selectedOcean.seaIceThicknessMeters),
        .marginalIcePenetrationMeters = static_cast<double>(selectedOcean.marginalIcePenetrationMeters),
        .floatingFloeDiameterMeters = 0.0,
    };

    const auto& cachedSnapshot = detail::resolveCachedOceanWaveGpuSnapshot(waveQuery);
    if (!cachedSnapshot.active) {
        return frameData;
    }
    if (uploadedTextures != nullptr && uploadedTextures->matchesUploadedSnapshot(cachedSnapshot)) {
        detail::copyOceanWaveSnapshotMetadata(cachedSnapshot, frameData.snapshot);
    } else {
        frameData.snapshot = cachedSnapshot;
    }

    // Smoothly ramp far-field suppression over the initial 0..12 s SWE fill transient instead of snapping at t = 0.05
    // s, preserving exact t = 0 hydrostatic continuity and packing suppression into active channel w in [1.0, 2.0].
    glm::dvec3 localFlowCenterChartMeters{0.0, 0.0, 0.0};
    float fadeStartMeters = 0.0f;
    float fadeEndMeters = 0.0f;
    float activeAndSuppressionCode = 1.0f;
    if (activeWaterFlow != nullptr) {
        double localFlowSuppressionWeight = 1.0;
        if (activeWaterFlow->carriesObstacleAwareWaves) {
            const double fillProgress =
                std::clamp(activeWaterFlow->sessionElapsedSeconds / localFlowFarFieldHandoffDurationSeconds, 0.0, 1.0);
            localFlowSuppressionWeight = fillProgress * fillProgress * (3.0 - 2.0 * fillProgress);
        }
        if (localFlowSuppressionWeight > 0.0) {
            const double centerLength = glm::length(activeWaterFlow->centerDirectionUnit);
            if (centerLength > 1.0e-9) {
                const glm::dvec3 centerWorldUnit = activeWaterFlow->centerDirectionUnit / centerLength;
                const glm::dvec3 deltaWorldMeters = (centerWorldUnit - explorer.up) * safeRadiusMeters;
                localFlowCenterChartMeters = {glm::dot(deltaWorldMeters, explorer.east),
                                              glm::dot(deltaWorldMeters, explorer.up),
                                              glm::dot(deltaWorldMeters, explorer.south)};
            }
            fadeEndMeters = static_cast<float>(std::max(0.0, activeWaterFlow->halfExtentMeters));
            fadeStartMeters = static_cast<float>(
                std::max(0.0, activeWaterFlow->halfExtentMeters - activeWaterFlow->edgeBlendMarginMeters));
            activeAndSuppressionCode = static_cast<float>(2.0 - localFlowSuppressionWeight);
        }
    }

    const auto& snapshot = cachedSnapshot;
    const glm::dvec3 faceNormalWorld{snapshot.faceNormalWorldUnit.coordinateX, snapshot.faceNormalWorldUnit.coordinateY,
                                     snapshot.faceNormalWorldUnit.coordinateZ};
    const glm::dvec3 faceHorizontalWorld{snapshot.faceHorizontalTangentWorldUnit.coordinateX,
                                         snapshot.faceHorizontalTangentWorldUnit.coordinateY,
                                         snapshot.faceHorizontalTangentWorldUnit.coordinateZ};
    const glm::dvec3 faceVerticalWorld{snapshot.faceVerticalTangentWorldUnit.coordinateX,
                                       snapshot.faceVerticalTangentWorldUnit.coordinateY,
                                       snapshot.faceVerticalTangentWorldUnit.coordinateZ};
    const double originHorizontalDot = glm::dot(explorer.up, faceHorizontalWorld);
    const double originVerticalDot = glm::dot(explorer.up, faceVerticalWorld);
    const double originDenominator = std::max(1.0 + glm::dot(explorer.up, faceNormalWorld), 0.25);
    const double originHorizontalMeters =
        snapshot.stereographicScaledRadiusMeters * (originHorizontalDot / originDenominator);
    const double originVerticalMeters =
        snapshot.stereographicScaledRadiusMeters * (originVerticalDot / originDenominator);
    const glm::dvec3 windWorld{snapshot.dominantWindDirectionWorldUnit.coordinateX,
                               snapshot.dominantWindDirectionWorldUnit.coordinateY,
                               snapshot.dominantWindDirectionWorldUnit.coordinateZ};
    const double windNormalDot = glm::dot(windWorld, faceNormalWorld);
    const glm::dvec2 pushedWind{
        glm::dot(windWorld, faceHorizontalWorld) - (originHorizontalDot / originDenominator) * windNormalDot,
        glm::dot(windWorld, faceVerticalWorld) - (originVerticalDot / originDenominator) * windNormalDot};
    const double pushedWindLength = glm::length(pushedWind);
    const glm::dvec2 windDirectionStereographic =
        pushedWindLength > 1.0e-6 ? (pushedWind / pushedWindLength) : glm::dvec2{1.0, 0.0};
    const glm::vec2 primaryCapillaryOriginPhase = computeAdvectedCapillaryOriginPhase(
        originHorizontalMeters, originVerticalMeters, windDirectionStereographic,
        primaryCapillaryAdvectionSpeedMetersPerSecond * snapshot.elapsedSeconds, primaryCapillaryCosineAngle,
        primaryCapillarySineAngle, primaryCapillaryPatchMeters);
    const glm::vec2 secondaryCapillaryOriginPhase = computeAdvectedCapillaryOriginPhase(
        originHorizontalMeters, originVerticalMeters, windDirectionStereographic,
        secondaryCapillaryAdvectionSpeedMetersPerSecond * snapshot.elapsedSeconds, secondaryCapillaryCosineAngle,
        secondaryCapillarySineAngle, secondaryCapillaryPatchMeters);

    frameData.uniforms = OceanWaveFieldUniforms{
        .faceNormalWorldAndScaledRadiusMeters =
            packVector3AndScalar(snapshot.faceNormalWorldUnit, snapshot.stereographicScaledRadiusMeters),
        .faceHorizontalWorldAndSwellAmplitudeMeters =
            packVector3AndScalar(snapshot.faceHorizontalTangentWorldUnit, snapshot.swellRootVarianceMeters),
        .faceVerticalWorldAndChopAmplitudeMeters =
            packVector3AndScalar(snapshot.faceVerticalTangentWorldUnit, snapshot.chopRootVarianceMeters),
        .localFlowCenterChartAndFadeStartMeters = {glm::vec3(localFlowCenterChartMeters), fadeStartMeters},
        .dominantWindWorldAndFadeEndMeters =
            packVector3AndScalar(snapshot.dominantWindDirectionWorldUnit, fadeEndMeters),
        .stokesSteepnessCapillaryAndSlopeVariances = {static_cast<float>(snapshot.boundedStokesSteepnessCoefficient),
                                                      static_cast<float>(snapshot.capillaryRippleSlopeScale),
                                                      static_cast<float>(snapshot.swellSlopeVariance),
                                                      static_cast<float>(snapshot.chopSlopeVariance)},
        .elapsedSecondsWaveHeightIceDampingAndActive = {static_cast<float>(snapshot.elapsedSeconds),
                                                        static_cast<float>(snapshot.significantWaveHeightMeters),
                                                        static_cast<float>(snapshot.seaIceWaveDampingFactor),
                                                        activeAndSuppressionCode},
        .chartOriginTilePhaseCoordinates = {wrapPhaseCycleFloat(originHorizontalMeters,
                                                                snapshot.swellPatchLengthMeters),
                                            wrapPhaseCycleFloat(originVerticalMeters, snapshot.swellPatchLengthMeters),
                                            wrapPhaseCycleFloat(originHorizontalMeters, snapshot.chopPatchLengthMeters),
                                            wrapPhaseCycleFloat(originVerticalMeters, snapshot.chopPatchLengthMeters)},
        .chartOriginCapillaryPhaseCoordinates = {primaryCapillaryOriginPhase.x, primaryCapillaryOriginPhase.y,
                                                 secondaryCapillaryOriginPhase.x, secondaryCapillaryOriginPhase.y},
    };
    return frameData;
}

} // namespace derivean::render::world
