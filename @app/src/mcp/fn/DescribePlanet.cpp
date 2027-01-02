#include "mcp/fn/DescribePlanet.hpp"

#include "desktop/schema/DesktopPowerSupplyState.hpp"
#include "device/fn/DisplayOutputMetadata.hpp"
#include "device/fn/FramePacingPolicyMetadata.hpp"
#include "frame-profiler/service/FrameProfiler.hpp"
#include "mcp/fn/DescribeFrameProfiler.hpp"
#include "mcp/fn/DescribePlanetBoundary.hpp"
#include "mcp/fn/DescribeReading.hpp"
#include "mcp/fn/SurfaceMcpTools.hpp"
#include "mcp/schema/McpTools.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/fn/EvaluateSurfaceLandingAvailability.hpp"
#include "planet/constant/PlanetLayers.hpp"
#include "planet/service/PlanetControl.hpp"
#include "temporal-super-resolution/fn/TemporalResolutionModeMetadata.hpp"

#include <nlohmann/json.hpp>
#include <stdexcept>

namespace derivean::application {
namespace {

using engine::planetRun::Phase;
using nlohmann::json;

const char* phaseName(Phase phase) {
    switch (phase) {
    case Phase::empty:
        return "empty";
    case Phase::initializing:
        return "initializing";
    case Phase::running:
        return "running";
    case Phase::pauseRequested:
        return "pauseRequested";
    case Phase::paused:
        return "paused";
    case Phase::failed:
        return "failed";
    }
    throw std::logic_error("Unknown planet run phase");
}

json describeView(const engine::planetView::View& view) {
    json data{
        {"longitudeRadians", view.longitudeRadians},
        {"latitudeRadians", view.latitudeRadians},
        {"zoom", view.zoom},
        {"flatMap", view.flatMap},
        {"flatZoom", view.flatZoom},
        {"flatCenterLongitudeRadians", view.flatCenterLongitudeRadians},
        {"flatCenterLatitudeRadians", view.flatCenterLatitudeRadians},
        {"showGrid", view.showGrid},
        {"showContours", view.showContours},
        {"daylight", view.daylight},
    };
    for (const auto& [layer, name] : planetLayers) {
        if (layer == view.layer) {
            data["layer"] = name;
        }
    }
    for (const auto& [mode, name] : planetVectorOverlays) {
        if (mode == view.vectorOverlay) {
            data["vectorOverlay"] = name;
        }
    }
    if (view.selection) {
        data["positionMeters"] = coordinates(view.selection->positionMeters);
        data["depthMeters"] = view.selection->depthMeters;
    }
    return data;
}

void addTotals(json& data, const engine::planetRun::Snapshot& snapshot) {
    const auto* columns = snapshot.columns();
    data["massKilograms"] = snapshot.balance.totalMassKilograms;
    data["internalEnergyJoules"] = snapshot.balance.totalInternalEnergyJoules;
    data["voronoiColumnCount"] = columns != nullptr ? columns->columnCount() : 0U;
    data["radialLayerCount"] = 1U;
    data["cellCount"] = columns != nullptr ? (static_cast<std::size_t>(columns->columnCount()) + 1U) : 0U;
    data["meanSurfaceTemperatureKelvin"] = snapshot.balance.meanSurfaceTemperatureKelvin;
    data["meanMantleTemperatureKelvin"] = snapshot.balance.meanMantleTemperatureKelvin;
    data["coreTemperatureKelvin"] = columns != nullptr ? columns->core.temperatureKelvin : 0.0;
    data["oxygenPartialPressurePascals"] = columns != nullptr ? columns->atmosphere.oxygenPartialPressurePascals : 0.0;
    data["ozoneColumnDobsonUnits"] = columns != nullptr ? columns->atmosphere.ozoneColumnDobsonUnits : 0.0;
    data["buriedOrganicCarbonMassKilograms"] =
        columns != nullptr ? columns->atmosphere.buriedOrganicCarbonMassKilograms : 0.0;
    data["crustalOxidizedOxygenMassKilograms"] =
        columns != nullptr ? columns->atmosphere.crustalOxidizedOxygenMassKilograms : 0.0;
}

} // namespace

nlohmann::json describePlanet(const engine::planetRun::Status& status, const engine::planetView::View& view) {
    json data{{"worldAvailable", false}};
    if (status.phase == Phase::empty) {
        return data;
    }
    const auto surfaceLanding = engine::planetRun::evaluateSurfaceLandingAvailability(status);
    data["surfaceLandingUnlocked"] = surfaceLanding.unlocked;
    data["surfaceLandingLockReason"] =
        std::string{engine::planetRun::surfaceLandingLockReasonKey(surfaceLanding.lockReason)};
    if (!surfaceLanding.unlocked) {
        data["surfaceLandingLockedMessage"] = engine::planetRun::formatSurfaceLandingLockedMessage(surfaceLanding);
    }
    const auto& configuration = status.configuration;
    data["runIdentity"] = std::to_string(status.runIdentity);
    data["seed"] = std::to_string(configuration.seed);
    data["surfaceRefinements"] = configuration.surfaceRefinements;
    data["mixingAmplitude"] = configuration.mixingAmplitude;
    data["stepCount"] = std::to_string(configuration.stepCount);
    data["targetStep"] = std::to_string(status.targetStep);
    data["phase"] = phaseName(status.phase);
    if (!status.error.empty()) {
        data["error"] = status.error;
    }
    if (status.origin) {
        data["origin"] = describeBoundary(*status.origin);
    }
    if (!status.snapshot) {
        return data;
    }

    const auto& snapshot = *status.snapshot;
    const auto boundary = engine::planetRun::describeRevision(snapshot);
    data["worldAvailable"] = true;
    data["initializationVersion"] = snapshot.version;
    data["revision"] = std::to_string(boundary.revision);
    data["step"] = std::to_string(boundary.time.step);
    data["timeMode"] = timeModeName(boundary.time.mode);
    data["elapsedSeconds"] = boundary.time.elapsedSeconds.str();
    data["ageYears"] = engine::planetRun::ageYears(boundary.time).str();
    data["meanSurfaceRadiusMeters"] = snapshot.reference.meanSurfaceRadiusMeters;
    data["equalVolumeRadiusMeters"] = snapshot.reference.equalVolumeRadiusMeters;
    data["view"] = describeView(view);
    addTotals(data, snapshot);
    return data;
}

nlohmann::json describePlanetFrame(const PlanetFrame& frame, std::optional<std::uint64_t> frameNumber) {
    auto data = describePlanet(frame.status, frame.view);
    if (frameNumber) {
        data["frameNumber"] = std::to_string(*frameNumber);
    }
    if (frame.selection) {
        const engine::surfaceExplorer::SurfaceRelief* const liveSurfaceRelief =
            frame.surface.active ? frame.surface.relief.get() : nullptr;
        data["reading"] = describeReading(*frame.selection, frame.status.snapshot.get(), liveSurfaceRelief);
    }
    return data;
}

nlohmann::json describePlanetState(const McpTools& tools) {
    const auto status = tools.planet.read();
    auto data = describePlanet(status, tools.planet.view());
    data["headless"] = tools.headless;
    data["inspectorVisible"] = tools.planet.inspectorVisible();
    data["performanceOverlayVisible"] = tools.planet.performanceOverlayVisible();
    data["clayGeometryMode"] = tools.planet.clayGeometryMode();
    data["temporalResolutionMode"] = std::string{
        render::temporalSuperResolution::temporalResolutionModeIdentifier(tools.planet.temporalResolutionMode())};
    data["temporalFixedRenderScale"] = static_cast<double>(tools.planet.temporalFixedRenderScale());
    const auto pacing = tools.planet.desktopFramePacingTelemetry();
    data["framePacing"] = json{
        {"policy", std::string{render::device::framePacingPolicyIdentifier(tools.planet.framePacingPolicy())}},
        {"quietLaptopMode",
         std::string{render::device::quietLaptopModeSettingIdentifier(tools.planet.quietLaptopModeSetting())}},
        {"throttleState", std::string{render::device::quietThrottleStateIdentifier(pacing.throttleState)}},
        {"presentMode", std::string{render::device::swapchainPresentModeIdentifier(pacing.presentMode)}},
        {"allowedFramesInFlight", pacing.allowedFramesInFlight},
        {"powerSupplyState", std::string{desktopPowerSupplyStateIdentifier(pacing.powerSupplyState)}},
        {"detectedDisplayRefreshHertz", pacing.detectedDisplayRefreshHertz},
        {"activeTargetFrameRateHertz", pacing.activeTargetFrameRateHertz},
        {"frameTimeJitterMilliseconds", pacing.frameTimeJitterMilliseconds},
        {"ninetyFifthPercentileJitterMilliseconds", pacing.ninetyFifthPercentileJitterMilliseconds},
        {"ninetyNinthPercentileJitterMilliseconds", pacing.ninetyNinthPercentileJitterMilliseconds},
        {"jitterSampleCount", pacing.jitterSampleCount},
        {"quietLaptopModeActive", pacing.quietLaptopModeActive},
    };
    const auto displayOutput = tools.planet.desktopDisplayOutputTelemetry();
    data["displayOutput"] = json{
        {"hdrPreference",
         std::string{render::device::highDynamicRangePreferenceIdentifier(tools.planet.highDynamicRangePreference())}},
        {"activeOutputMode", std::string{render::device::displayOutputModeIdentifier(displayOutput.activeOutputMode)}},
        {"swapchainComposition",
         std::string{render::device::swapchainCompositionIdentifier(displayOutput.swapchainComposition)}},
        {"swapchainTextureFormat",
         std::string{render::device::swapchainTextureFormatIdentifier(displayOutput.swapchainTextureFormat)}},
        {"displayHdrCapable", displayOutput.displayHdrCapable},
        {"supportsHdrExtendedLinear", displayOutput.supportsHdrExtendedLinear},
        {"supportsHdr10St2084", displayOutput.supportsHdr10St2084},
        {"displayHdrHeadroom", static_cast<double>(displayOutput.displayHdrHeadroom)},
        {"sdrPaperWhiteNits", static_cast<double>(displayOutput.sdrPaperWhiteNits)},
        {"displayPeakLuminanceNits", static_cast<double>(displayOutput.displayPeakLuminanceNits)},
    };
    data["audio"] = json{
        {"enabled", tools.planet.audioEnabled()},
    };
    const auto storedProfilerSnapshot = tools.planet.frameProfilerSnapshot();
    const auto effectiveProfilerSnapshot = storedProfilerSnapshot.frameSequenceNumber != 0U
                                               ? storedProfilerSnapshot
                                               : engine::frameProfiler::latestFrameProfilerSnapshot();
    data["frameProfiler"] = describeFrameProfilerSnapshot(effectiveProfilerSnapshot);
    if (status.snapshot) {
        data["surface"] = describeSurfaceStateMcp(tools.planet, status.snapshot);
    }
    if (const auto* presented = tools.planet.presented()) {
        data["presented"] = describePlanetFrame(*presented, tools.planet.presentedFrameNumber());
    }
    return data;
}

} // namespace derivean::application
