#include "scene/service/SandboxWorldController.hpp"

#include "checklist/constant/SandboxChecklistCatalog.hpp"
#include "checklist/fn/ResolveSandboxChecklistPose.hpp"
#include "scene/fn/ResolveSandboxEclipseSky.hpp"
#include "scene/fn/ResolveSandboxScenePose.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <utility>

namespace derivean::sandbox {

SandboxWorldController::Result SandboxWorldController::selectChecklistItem(std::size_t itemIndex,
                                                                           std::size_t variantIndex) {
    if (!isInitialized()) {
        return std::unexpected("Sandbox world is not initialized.");
    }
    if (itemIndex >= sandboxChecklistItemCount) {
        return std::unexpected("Sandbox checklist item index out of range.");
    }

    const SandboxChecklistItemDescriptor& item = lookupSandboxChecklistItem(itemIndex);
    const std::size_t resolvedVariantIndex =
        item.variants.empty() ? 0U : std::min(variantIndex, item.variants.size() - 1U);
    const ResolvedSandboxChecklistParameters parameters = resolveSandboxChecklistParameters(item, resolvedVariantIndex);
    const ResolvedSandboxChecklistAnchor anchor = resolveSandboxChecklistAnchor(item, parameters, *snapshot_, *relief_);

    if (surfaceCollision_ != nullptr) {
        surfaceCollision_->invalidateTerrain();
    }

    const double radiusMeters = planetRadiusMeters();
    explorer_ = engine::surfaceExplorer::placeSurfaceExplorer(anchor.unitDirection);
    constexpr double pitchLimitRadians = 89.0 * std::numbers::pi / 180.0;
    explorer_.yawRadians = std::remainder(anchor.yawRadians, 2.0 * std::numbers::pi);
    explorer_.pitchRadians = std::clamp(anchor.pitchRadians, -pitchLimitRadians, pitchLimitRadians);

    const double targetAltitudeMeters =
        std::min(std::max(parameters.altitudeMeters, 0.0), engine::surfaceExplorer::maximumSurfaceAltitudeMeters);
    const bool targetFlying = item.defaultFlying || targetAltitudeMeters > 0.0 || parameters.underwaterSubmersion;
    explorer_.flying = targetFlying;
    explorer_.altitudeMeters = targetAltitudeMeters;
    engine::surfaceExplorer::settleSurfaceLanding(explorer_, radiusMeters, *relief_);
    explorer_.flying = targetFlying;
    explorer_.altitudeMeters = targetAltitudeMeters;

    if (parameters.underwaterSubmersion && anchor.hasWaterSurface) {
        // Place the flying observer cleanly submerged beneath the real coral-lagoon water surface while maintaining
        // clearance above the sculpted carbonate seabed so refractive caustics & underwater god-rays stay in view.
        const double groundMeters =
            engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(explorer_, radiusMeters, relief_.get());
        const double safeMinimumFeetMeters = anchor.seabedElevationMeters + 2.2;
        const double desiredSubmergedFeetMeters = anchor.waterSurfaceElevationMeters - 5.2;
        const double submergedFeetMeters = std::min(anchor.waterSurfaceElevationMeters - 2.6,
                                                    std::max(safeMinimumFeetMeters, desiredSubmergedFeetMeters));
        explorer_.hasAbsoluteFlightElevation = true;
        explorer_.absoluteFlightElevationMeters = submergedFeetMeters;
        explorer_.altitudeMeters = std::max(0.0, submergedFeetMeters - groundMeters);
        explorer_.synchronizedFlightAltitudeMeters = explorer_.altitudeMeters;
    }

    if (const auto linkedSceneIndex = findSandboxSceneIndexByIdentifier(item.showcaseSceneIdentifier)) {
        activeSceneIndex_ = *linkedSceneIndex;
    }
    activeLightingPreset_ = parameters.lightingPreset;
    activeWeatherPreset_ = parameters.weatherPreset;
    volumetricFogDensityMultiplier_ = std::clamp(parameters.volumetricFogDensityMultiplier, 0.0f, 4.0f);
    activeEclipseMode_ = parameters.eclipseMode;
    clayGeometryMode_ = parameters.clayGeometryMode;
    flashlightMode_ = parameters.flashlightMode;
    liveTimePlaying_ = parameters.liveTimePlaying;
    requestedHighDynamicRangePreference_ = parameters.highDynamicRangePreferenceOverride;

    const std::uint64_t astronomySeed = snapshot_->planetSeed != 0U ? snapshot_->planetSeed : configuration_.seed;
    localElapsedSeconds_ = resolveSandboxSolarElapsedSeconds(
        snapshot_->sample->time, astronomySeed, anchor.unitDirection, parameters.lightingPreset,
        parameters.seasonalDayOffset, parameters.targetSolarElevationDegrees, parameters.preferWesternHemisphereSun);

    if (parameters.cameraAimMode != SandboxChecklistCameraAimMode::PresetAngles) {
        const SandboxSpaceSkyResolution sky = resolveSandboxSpaceSky(
            snapshot_->sample->time, astronomySeed, localElapsedSeconds_, explorer_, relief_.get(), radiusMeters,
            meanSurfaceTemperatureKelvin_, atmosphericRendering_, activeEclipseMode_);
        double solvedYawRadians = explorer_.yawRadians;
        double solvedPitchRadians = explorer_.pitchRadians;
        if (parameters.cameraAimMode == SandboxChecklistCameraAimMode::TowardSun) {
            computeSandboxOrientationTowardWorldDirection(explorer_, sky.sunDirectionUnit,
                                                          parameters.aimPitchOffsetRadians, solvedYawRadians,
                                                          solvedPitchRadians);
        } else if (parameters.cameraAimMode == SandboxChecklistCameraAimMode::AntiSolarHorizon) {
            computeSandboxOrientationTowardWorldDirection(explorer_, -sky.sunDirectionUnit,
                                                          parameters.aimPitchOffsetRadians, solvedYawRadians,
                                                          solvedPitchRadians);
        } else if (parameters.cameraAimMode == SandboxChecklistCameraAimMode::TowardEclipsedMoon) {
            computeSandboxOrientationTowardWorldDirection(explorer_, sky.moonDirectionUnit,
                                                          parameters.aimPitchOffsetRadians, solvedYawRadians,
                                                          solvedPitchRadians);
        } else if (parameters.cameraAimMode == SandboxChecklistCameraAimMode::TowardNorthAuroralOval) {
            // Bias yaw smoothly toward true North (0 rad) so both snowy fjord cliffs and northern aurora curtains
            // align.
            solvedYawRadians = std::clamp(anchor.yawRadians, -0.55, 0.55);
            solvedPitchRadians = std::clamp(parameters.aimPitchOffsetRadians, -pitchLimitRadians, pitchLimitRadians);
        }
        explorer_.yawRadians = std::remainder(solvedYawRadians, 2.0 * std::numbers::pi);
        explorer_.pitchRadians = std::clamp(solvedPitchRadians, -pitchLimitRadians, pitchLimitRadians);
    }

    if (parameters.emissiveBasaltFissure) {
        buildSandboxEmissiveFissureEmitters(explorer_, *relief_, radiusMeters,
                                            static_cast<float>(atmosphericRendering_.surfaceAtmosphericPressureScale),
                                            activeVolumetricPlumes_, activeDynamicVoxels_);
    } else {
        activeVolumetricPlumes_.clear();
        activeDynamicVoxels_.clear();
    }

    checklistState_.activeItemIndex = itemIndex;
    checklistState_.activeVariantIndex = resolvedVariantIndex;
    checklistState_.checklistSceneActive = true;
    pendingInitialVolumetricSettle_ = !targetFlying;
    ++surfaceLandingGeneration_;
    refreshGroundReadings();
    refreshAtmosphericRendering();
    return {};
}

SandboxWorldController::Result SandboxWorldController::setChecklistItemStatus(std::size_t itemIndex,
                                                                              SandboxChecklistStatus status) {
    if (itemIndex >= sandboxChecklistItemCount) {
        return std::unexpected("Sandbox checklist item index out of range.");
    }
    checklistState_.statuses[itemIndex] = status;
    return {};
}

void SandboxWorldController::resetChecklistStatuses() noexcept {
    checklistState_.statuses.fill(SandboxChecklistStatus::Pending);
    checklistState_.lastBugScreenshotPath.clear();
    checklistState_.lastBugReportText.clear();
}

void SandboxWorldController::recordChecklistBugArtifact(std::string screenshotPath, std::string reportText) {
    checklistState_.lastBugScreenshotPath = std::move(screenshotPath);
    checklistState_.lastBugReportText = std::move(reportText);
}

SandboxWorldController::Result SandboxWorldController::setVolumetricFogDensityMultiplier(float multiplier) {
    if (!std::isfinite(multiplier) || multiplier < 0.0f || multiplier > 4.0f) {
        return std::unexpected("Volumetric fog density multiplier must be finite and in [0, 4].");
    }
    volumetricFogDensityMultiplier_ = multiplier;
    return {};
}

SandboxWorldController::Result SandboxWorldController::setEclipseMode(SandboxEclipseMode mode) {
    if (!isInitialized()) {
        return std::unexpected("Sandbox world is not initialized.");
    }
    activeEclipseMode_ = mode;
    ++surfaceLandingGeneration_;
    return {};
}

} // namespace derivean::sandbox
