// Cohesive UI command dispatcher (281 lines): maps RmlUi button identifiers for navigation, simulation playback,
// map layers/overlays, Day-Night time scales, Temporal Super-Resolution / DRS, HDR output, and frame pacing settings
// onto PlanetControl.
#include "device/fn/DisplayOutputMetadata.hpp"
#include "device/fn/FramePacingPolicyMetadata.hpp"
#include "live-surface-time/fn/DayNightTimeScaleOperations.hpp"
#include "planet/constant/PlanetLayers.hpp"
#include "planet/service/PlanetControl.hpp"
#include "temporal-super-resolution/fn/TemporalResolutionModeMetadata.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <string_view>

namespace derivean::application::ui {
namespace {

using engine::planetRun::Phase;

} // namespace

void DiagnosticHud::activate(const std::string& action) {
    if (action == "dismissStorageNotice") {
        dismissBanner("storageNotice");
        return;
    }
    if (action == "dismissFeedback") {
        dismissBanner("feedback");
        return;
    }
    if (action == "quit" || action == "menuQuit") {
        requestQuit();
        return;
    }
    if (action == "menuResume") {
        showHomeMenu(false);
        return;
    }
    if (action == "openMenu") {
        showHomeMenu(!panelVisibility_.homeMenuVisible);
        return;
    }
    if (action == "help") {
        showHelp(!panelVisibility_.helpVisible);
        return;
    }
    if (action == "menuHelp") {
        showHelp(true);
        return;
    }
    if (action == "closeHelp") {
        showHelp(false);
        return;
    }
    if (action == "inspect") {
        if (panelVisibility_.surfaceModeActive && !panelVisibility_.surfaceMapOverlayOpen) {
            toggleSurfaceInspector();
        } else {
            showInspector(!inspectorVisible());
        }
        return;
    }
    if (action == "surfaceInspectorClose") {
        closeSurfaceInspector();
        return;
    }
    if (action == "surfaceInspectorCopy") {
        copySurfaceInspectionReport();
        return;
    }
    if (action == "newPlanet" || action == "menuNewPlanet") {
        showSetup(true);
        return;
    }
    if (action == "customPlanet") {
        panelVisibility_.customSetup = true;
        if (planet_) {
            openForm(*document_, planet_->read().configuration, panelVisibility_.displayedRun != 0U);
        }
        cancelPointerInteractions(true);
        updateLayout();
        return;
    }
    if (action == "cancel") {
        if (panelVisibility_.displayedRun != 0U) {
            showSetup(false);
        } else {
            panelVisibility_.customSetup = false;
            cancelPointerInteractions(true);
            updateLayout();
        }
        return;
    }
    if (!planet_) {
        return;
    }
    if (handleMapOverlayAction(action) || handleStorageAction(action)) {
        return;
    }
    if (action == "play") {
        auto started = planet_->play();
        if (!started) {
            label(*document_, "playError", started.error());
        } else {
            clearTransientNotices();
            showSetup(false);
        }
        return;
    }
    if (action == "start") {
        auto configuration = readForm(*document_);
        if (!configuration) {
            setFeedback(configuration.error());
            return;
        }
        if (auto started = planet_->start(*configuration); !started) {
            setFeedback(started.error());
        } else {
            clearTransientNotices();
            showSetup(false);
        }
        return;
    }

    const auto currentStatus = planet_->read();
    const bool dayTime =
        currentStatus.snapshot && currentStatus.snapshot->sample->time.mode == simulation::time::TimeMode::DayTime;
    const auto launchTargetFromDestination = [&]() -> PlanetControl::Result {
        const auto target =
            readClampedTargetStep(field(*document_, "destination").GetValue(), currentStatus.configuration.stepCount);
        if (!target) {
            return std::unexpected(target.error());
        }
        const bool resumeExistingTarget = currentStatus.phase == Phase::paused && *target == currentStatus.targetStep &&
                                          currentStatus.snapshot != nullptr &&
                                          currentStatus.snapshot->sample->time.step < *target;
        auto result = resumeExistingTarget ? planet_->resume() : planet_->runTo(*target);
        if (result) {
            field(*document_, "destination").SetValue(std::to_string(*target));
            panelVisibility_.displayedTarget = *target;
            updatePlaybackButtonState(*document_, planet_->read());
            document_->Focus();
        }
        return result;
    };
    PlanetControl::Result outcome{};
    if (action == "one") {
        outcome = dayTime ? planet_->advanceDayTime(simulation::time::ExactSeconds{60}) : planet_->advance(1U);
    } else if (action == "two") {
        outcome = dayTime ? planet_->advanceDayTime(simulation::time::ExactSeconds{3600}) : planet_->advance(2U);
    } else if (action == "five") {
        outcome = dayTime ? planet_->advanceDayTime(simulation::time::ExactSeconds{86400}) : planet_->advance(5U);
    } else if (action == "playback") {
        const auto phase = currentStatus.phase;
        if (phase == Phase::running || phase == Phase::initializing) {
            outcome = planet_->pause();
        } else if (phase == Phase::failed) {
            outcome = planet_->resume();
        } else {
            outcome = launchTargetFromDestination();
        }
    } else if (action == "timeMode") {
        outcome = dayTime ? planet_->returnToDeepTime() : planet_->enterDayTime();
    } else if (action == "fastGeneration") {
        outcome = planet_->toggleFastGenerationMode();
    } else if (action == "landSurface") {
        outcome =
            planet_->surfaceMapOverlayOpen() ? planet_->setSurfaceMapOverlay(false) : planet_->enterLocalSurface();
        if (outcome) {
            panelVisibility_.surfaceModeActive = planet_->surfaceActive();
            panelVisibility_.surfaceMapOverlayOpen = planet_->surfaceMapOverlayOpen();
            if (panelVisibility_.surfaceModeActive && !panelVisibility_.surfaceMapOverlayOpen) {
                closeAllMapOverlays();
            }
            panelVisibility_.homeMenuVisible = false;
            updateLayout();
        }
    } else if (action == "runTo") {
        outcome = launchTargetFromDestination();
    } else if (action == "zoomIn") {
        outcome = planet_->zoom(1.3);
    } else if (action == "zoomOut") {
        outcome = planet_->zoom(1.0 / 1.3);
    } else if (action == "resetView") {
        outcome = planet_->resetCamera();
    } else if (action == "daylight") {
        outcome = planet_->setDaylight(!planet_->view().daylight);
    } else if (action == "flatMap" || action == "globeMode" || action == "mapMode") {
        if (action == "flatMap") {
            outcome = planet_->surfaceActive() ? planet_->toggleSurfaceMapOverlay() : planet_->toggleFlatMap();
        } else {
            const bool enableMap = action == "mapMode";
            outcome =
                planet_->surfaceActive() ? planet_->setSurfaceMapOverlay(enableMap) : planet_->setFlatMap(enableMap);
        }
        if (outcome && planet_->surfaceActive()) {
            panelVisibility_.surfaceModeActive = planet_->surfaceActive();
            panelVisibility_.surfaceMapOverlayOpen = planet_->surfaceMapOverlayOpen();
            if (!panelVisibility_.surfaceMapOverlayOpen) {
                closeAllMapOverlays();
            }
            updateLayout();
        }
    } else if (action == "grid") {
        if (!planet_->surfaceActive() || planet_->surfaceMapOverlayOpen()) {
            outcome = planet_->toggleShowGrid();
        }
    } else if (action == "contours" || action == "toggleContours") {
        if (!planet_->surfaceActive() || planet_->surfaceMapOverlayOpen()) {
            outcome = planet_->toggleShowContours();
            refreshMapOverlays();
        }
    } else if (action == "nextLayer") {
        outcome = planet_->cycleLayer();
        refreshMapOverlays();
    } else if (action == "nextVectorOverlay") {
        outcome = planet_->cycleVectorOverlay();
        refreshMapOverlays();
    } else if (action.starts_with("temporalMode_")) {
        if (const auto parsedMode =
                render::temporalSuperResolution::parseTemporalResolutionMode(std::string_view{action}.substr(13U));
            parsedMode) {
            planet_->setTemporalResolutionMode(*parsedMode);
            refreshResolutionModeControls();
        }
        return;
    } else if (action.starts_with("temporalScale_")) {
        const std::string_view scaleSuffix = std::string_view{action}.substr(14U);
        const float requestedScale = scaleSuffix == "60"   ? 0.60f
                                     : scaleSuffix == "75" ? 0.75f
                                     : scaleSuffix == "85" ? 0.85f
                                                           : 1.00f;
        planet_->setTemporalResolutionMode(render::temporalSuperResolution::TemporalResolutionMode::FixedScale);
        planet_->setTemporalFixedRenderScale(requestedScale);
        refreshResolutionModeControls();
        return;
    } else if (action.starts_with("framePacingPolicy_")) {
        if (const auto parsedPolicy = render::device::parseFramePacingPolicy(std::string_view{action}.substr(18U));
            parsedPolicy) {
            planet_->setFramePacingPolicy(*parsedPolicy);
            refreshFramePacingControls();
        }
        return;
    } else if (action.starts_with("quietLaptopMode_")) {
        if (const auto parsedSetting =
                render::device::parseQuietLaptopModeSetting(std::string_view{action}.substr(16U));
            parsedSetting) {
            planet_->setQuietLaptopModeSetting(*parsedSetting);
            refreshFramePacingControls();
        }
        return;
    } else if (action.starts_with("hdrDisplayOutput_")) {
        if (const auto parsedPreference =
                render::device::parseHighDynamicRangePreference(std::string_view{action}.substr(17U));
            parsedPreference) {
            planet_->setHighDynamicRangePreference(*parsedPreference);
            refreshFramePacingControls();
        }
        return;
    } else if (action.starts_with("surfaceTimeScale_")) {
        if (const auto preset =
                engine::liveSurfaceTime::parseDayNightTimeScalePreset(std::string_view{action}.substr(17U));
            preset) {
            outcome = planet_->setSurfaceDayNightTimeScalePreset(*preset);
        }
    } else if (action.starts_with("inspectorVector_")) {
        if (const auto vectorOverlay = findPlanetVectorOverlayByKey(std::string_view{action}.substr(16U));
            vectorOverlay) {
            outcome = planet_->setVectorOverlay(*vectorOverlay);
            refreshMapOverlays();
        }
    } else if (const auto layer = findPlanetLayerByKey(action); layer) {
        outcome = planet_->setLayer(*layer);
        refreshMapOverlays();
    }

    setFeedback(outcome ? std::string{} : outcome.error());
}

} // namespace derivean::application::ui
