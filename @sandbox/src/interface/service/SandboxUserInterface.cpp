#include "interface/service/SandboxUserInterface.hpp"

#include "checklist/constant/SandboxChecklistCatalog.hpp"
#include "device/fn/DisplayOutputMetadata.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "interface-backend/fn/SurfaceInspectorOverlayUi.hpp"
#include "interface/fn/SandboxInterfaceDispatch.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "scene/schema/SandboxWeatherPreset.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <RmlUi/Core/ElementDocument.h>
#include <algorithm>
#include <cmath>
#include <format>
#include <string>

namespace derivean::sandbox {

SandboxUserInterface::~SandboxUserInterface() {
    shutdown();
}

bool SandboxUserInterface::initialize(const render::device::GraphicsDevice& graphicsDevice,
                                      std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                      float displayDensityScale, SandboxInterfaceCallbacks callbacks) {
    surfaceInspectorOverlayCache_ = {};
    checklistUserInterfaceCache_ = {};
    callbacks_ = std::move(callbacks);
    if (!host_.initialize(graphicsDevice, &fileBackend_, "derivean-sandbox", "sandbox.rml", viewportWidthPixels,
                          viewportHeightPixels, displayDensityScale, this, false)) {
        return false;
    }
    if (Rml::ElementDocument* document = host_.document(); document != nullptr) {
        detail::populateChecklistItemsContainer(*document);
    }
    return true;
}

void SandboxUserInterface::shutdown() noexcept {
    surfaceInspectorOverlayCache_ = {};
    checklistUserInterfaceCache_ = {};
    host_.shutdown();
}

void SandboxUserInterface::resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                          float displayDensityScale) {
    host_.resizeViewport(viewportWidthPixels, viewportHeightPixels, displayDensityScale);
}

void SandboxUserInterface::setDrawerVisible(bool visible) {
    drawerVisible_ = visible;
    Rml::ElementDocument* document = host_.document();
    if (document == nullptr) {
        return;
    }
    detail::assignElementClass(*document, "sceneDrawer", "hidden", !drawerVisible_);
    detail::assignElementClass(*document, "viewportHud", "expanded", !drawerVisible_);
}

void SandboxUserInterface::setActiveDrawerTab(SandboxDrawerTab tab) {
    activeDrawerTab_ = tab;
}

void SandboxUserInterface::setPointerLockActive(bool locked) {
    if (Rml::ElementDocument* document = host_.document(); document != nullptr) {
        detail::assignElementClass(*document, "centerReticle", "hidden", !locked);
    }
}

void SandboxUserInterface::synchronizeWorldState(
    const SandboxWorldController& world, const render::device::SwapchainColorSpaceConfiguration& displayColorSpace) {
    Rml::ElementDocument* document = host_.document();
    if (document == nullptr || !world.isInitialized()) {
        return;
    }

    const auto& checklistState = world.checklistState();
    activeChecklistItemIndex_ = checklistState.activeItemIndex;
    detail::synchronizeSandboxChecklistDocument(*document, checklistState, activeDrawerTab_,
                                                checklistUserInterfaceCache_);

    const std::size_t activeIndex = world.activeSceneIndex();
    for (std::size_t index = 0U; index < sandboxSceneCount; ++index) {
        const auto& descriptor = sandboxSceneCatalog[index];
        detail::assignElementClass(*document,
                                   std::string(detail::sceneButtonPrefix) + std::string(descriptor.identifier),
                                   "chosen", !checklistState.checklistSceneActive && index == activeIndex);
    }

    const SandboxLightingPreset lighting = world.activeLightingPreset();
    detail::assignElementClass(*document, "lighting_morning", "chosen", lighting == SandboxLightingPreset::Morning);
    detail::assignElementClass(*document, "lighting_noon", "chosen", lighting == SandboxLightingPreset::Noon);
    detail::assignElementClass(*document, "lighting_golden", "chosen", lighting == SandboxLightingPreset::GoldenHour);
    detail::assignElementClass(*document, "lighting_twilight", "chosen", lighting == SandboxLightingPreset::Twilight);
    detail::assignElementClass(*document, "lighting_night", "chosen", lighting == SandboxLightingPreset::Night);

    const SandboxWeatherPreset weather = world.activeWeatherPreset();
    detail::assignElementClass(*document, "weather_clear", "chosen", weather == SandboxWeatherPreset::Clear);
    detail::assignElementClass(*document, "weather_cumulus-high", "chosen",
                               weather == SandboxWeatherPreset::CumulusHigh);
    detail::assignElementClass(*document, "weather_alpine-low", "chosen", weather == SandboxWeatherPreset::AlpineLow);
    detail::assignElementClass(*document, "weather_d6-overcast", "chosen", weather == SandboxWeatherPreset::OvercastD6);

    detail::assignElementClass(*document, "action_toggleLiveTime", "chosen", world.liveTimePlaying());
    detail::assignElementText(*document, "action_toggleLiveTime", world.liveTimePlaying() ? "Live: On" : "Live: Off");

    const bool flying = world.explorer().flying;
    detail::assignElementClass(*document, "action_toggleFlight", "chosen", flying);
    detail::assignElementText(*document, "action_toggleFlight", flying ? "Mode: Fly" : "Mode: Walk");

    const auto flashlight = world.flashlightMode();
    detail::assignElementClass(*document, "action_cycleFlashlight", "chosen",
                               flashlight != render::world::SurfaceFlashlightMode::Off);
    detail::assignElementText(*document, "action_cycleFlashlight",
                              std::format("Light: {}", render::world::surfaceFlashlightModeLabel(flashlight)));
    const bool clayMode = world.clayGeometryMode();
    detail::assignElementClass(*document, "action_toggleClayMode", "chosen", clayMode);

    const bool automaticHighDynamicRange =
        displayColorSpace.preference == render::device::HighDynamicRangePreference::Automatic;
    detail::assignElementClass(*document, "action_toggleHighDynamicRange", "chosen", automaticHighDynamicRange);
    detail::assignElementText(
        *document, "action_toggleHighDynamicRange",
        std::format("Display: {}", render::device::displayOutputModeShortBadge(displayColorSpace.activeOutputMode)));

    const std::uint32_t columnCount =
        world.snapshot()->columns() != nullptr ? world.snapshot()->columns()->columnCount() : 0U;
    detail::assignElementText(*document, "drawerSubtitle",
                              std::format("Seed {} · L{} ({} columns)", world.configuration().seed,
                                          world.configuration().surfaceRefinements, columnCount));

    if (checklistState.checklistSceneActive) {
        const auto& checklistItem = lookupSandboxChecklistItem(checklistState.activeItemIndex);
        std::string titleText = std::format("Checklist {}/{} · {}", checklistState.activeItemIndex + 1U,
                                            sandboxChecklistItemCount, checklistItem.displayName);
        if (checklistState.activeVariantIndex < checklistItem.variants.size()) {
            titleText += std::format(" [{}]", checklistItem.variants[checklistState.activeVariantIndex].label);
        }
        detail::assignElementText(*document, "sceneCardTitle", titleText);
        detail::assignElementText(*document, "sceneCardSubtitle", std::string(checklistItem.watchHint));
    } else {
        const SandboxSceneDescriptor& activeScene = world.activeSceneDescriptor();
        detail::assignElementText(*document, "sceneCardTitle", std::string(activeScene.displayName));
        detail::assignElementText(*document, "sceneCardSubtitle", std::string(activeScene.subtitle));
    }

    const glm::dvec3 direction =
        engine::surfaceExplorer::surfaceExplorerDirection(world.explorer(), world.planetRadiusMeters());
    const auto geographic =
        simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
    const double sunDegrees = world.solarElevationDegrees();
    const double temperatureCelsius = world.surfaceSkinTemperatureKelvin() - 273.15;
    const std::string_view clayModeSuffix = clayMode ? std::string_view{" · CLAY"} : std::string_view{};
    detail::assignElementText(
        *document, "sceneCardMetrics",
        std::format("{:.2f}°{} {:.2f}°{} · {} · Alt {:.1f} m · Sun {:.0f}° · {:.1f}°C · {} · {}{}",
                    std::abs(geographic.latitudeDegrees), geographic.latitudeDegrees >= 0.0 ? "N" : "S",
                    std::abs(geographic.longitudeDegrees), geographic.longitudeDegrees >= 0.0 ? "E" : "W",
                    flying ? "FLY" : "WALK", world.explorer().altitudeMeters, sunDegrees, temperatureCelsius,
                    render::device::displayOutputModeShortBadge(displayColorSpace.activeOutputMode),
                    sandboxWeatherPresetLabel(weather), clayModeSuffix));
}

void SandboxUserInterface::updatePerformanceMetrics(double framesPerSecond, double frameMilliseconds,
                                                    const SandboxRenderStatistics& renderStatistics) {
    Rml::ElementDocument* document = host_.document();
    if (document == nullptr) {
        return;
    }
    detail::assignElementText(*document, "performanceFrameRate", std::format("{:.0f} FPS", framesPerSecond));
    detail::assignElementText(*document, "performanceFrameDetails",
                              std::format("{:.1f} ms · {} bricks · {} tris", frameMilliseconds,
                                          renderStatistics.activeVolumetricTileCount,
                                          renderStatistics.activeTerrainTriangleCount));
}

void SandboxUserInterface::updateToast(const SandboxToastState& toastState) {
    Rml::ElementDocument* document = host_.document();
    if (document == nullptr) {
        return;
    }
    detail::assignElementClass(*document, "notificationBanner", "hidden", !toastState.visible);
    detail::assignElementClass(*document, "notificationBanner", "error", toastState.isError);
    if (toastState.visible) {
        detail::assignElementText(*document, "notificationBannerText", toastState.message);
    }
}

int SandboxUserInterface::computeDrawerPixels(std::uint32_t targetWidthPixels) const noexcept {
    const int rawDrawer = static_cast<int>(std::lround(drawerWidthDensityPixels * host_.displayDensityScale()));
    return std::clamp(rawDrawer, 0, static_cast<int>(targetWidthPixels) / 2);
}

SDL_Rect SandboxUserInterface::computeSurfaceViewportPixels(std::uint32_t targetWidthPixels,
                                                            std::uint32_t targetHeightPixels,
                                                            bool hideUserInterface) const noexcept {
    const int safeWidth = static_cast<int>(std::max(targetWidthPixels, 1U));
    const int safeHeight = static_cast<int>(std::max(targetHeightPixels, 1U));
    if (hideUserInterface || !drawerVisible_) {
        return SDL_Rect{0, 0, safeWidth, safeHeight};
    }
    const int drawerPixels = computeDrawerPixels(static_cast<std::uint32_t>(safeWidth));
    return SDL_Rect{drawerPixels, 0, std::max(1, safeWidth - drawerPixels), safeHeight};
}

bool SandboxUserInterface::isPointInsideDrawer(float logicalCoordinateX, bool hideUserInterface) const noexcept {
    if (hideUserInterface || !drawerVisible_) {
        return false;
    }
    const int drawerPixels = computeDrawerPixels(host_.viewportWidthPixels());
    return logicalCoordinateX >= 0.0f &&
           logicalCoordinateX < static_cast<float>(drawerPixels) / std::max(host_.displayDensityScale(), 1.0e-3f);
}

bool SandboxUserInterface::isPointInsideSurfaceInspector(float logicalCoordinateX, float logicalCoordinateY,
                                                         bool hideUserInterface) const {
    if (hideUserInterface) {
        return false;
    }
    return render::interfaceBackend::isPointInsideSurfaceInspectorOverlay(host_.document(), logicalCoordinateX,
                                                                          logicalCoordinateY);
}

void SandboxUserInterface::updateSurfaceInspector(const engine::surfaceInspection::SurfacePointInspectionReport* report,
                                                  bool visible, std::uint64_t reportRevision,
                                                  const SandboxWorldController& world, bool hideUserInterface) {
    Rml::ElementDocument* document = host_.document();
    if (document == nullptr || !world.isInitialized()) {
        return;
    }
    const SDL_Rect stageViewport =
        computeSurfaceViewportPixels(host_.viewportWidthPixels(), host_.viewportHeightPixels(), hideUserInterface);
    const double density = std::max(static_cast<double>(host_.displayDensityScale()), 1.0e-3);
    const double stageWidthLogical = static_cast<double>(stageViewport.w) / density;
    const double stageHeightLogical = static_cast<double>(stageViewport.h) / density;
    const double aspectRatio =
        stageViewport.h > 0 ? (static_cast<double>(stageViewport.w) / static_cast<double>(stageViewport.h)) : 1.6;
    render::interfaceBackend::updateSurfaceInspectorOverlayDocument(
        *document, report, visible && !hideUserInterface, reportRevision, surfaceInspectorOverlayCache_,
        world.explorer(), world.planetRadiusMeters(), world.relief().get(), stageWidthLogical, stageHeightLogical,
        aspectRatio);
}

void SandboxUserInterface::ProcessEvent(Rml::Event& event) {
    detail::routeSandboxInterfaceClick(event, callbacks_, activeChecklistItemIndex_);
}

} // namespace derivean::sandbox
