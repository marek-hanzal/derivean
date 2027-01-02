#include "interface/service/CatalogUserInterface.hpp"

#include "interface/fn/CatalogInterfaceElements.hpp"
#include "reference-grid/fn/CatalogReferenceGridMath.hpp"
#include "specimen/constant/CatalogSpecimenTable.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <algorithm>
#include <cmath>
#include <format>
#include <string>
#include <string_view>

namespace derivean::catalog {

CatalogUserInterface::~CatalogUserInterface() {
    shutdown();
}

bool CatalogUserInterface::initialize(const render::device::GraphicsDevice& graphicsDevice,
                                      std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                      float displayDensityScale, CatalogUserInterfaceCallbacks callbacks) {
    callbacks_ = std::move(callbacks);
    if (!host_.initialize(graphicsDevice, &fileBackend_, "derivean-catalog", "catalog.rml", viewportWidthPixels,
                          viewportHeightPixels, displayDensityScale, this, true)) {
        return false;
    }
    applySidebarPresentation();
    return true;
}

void CatalogUserInterface::shutdown() noexcept {
    host_.shutdown();
}

void CatalogUserInterface::resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                          float displayDensityScale) {
    host_.resizeViewport(viewportWidthPixels, viewportHeightPixels, displayDensityScale);
}

void CatalogUserInterface::applySidebarPresentation() {
    Rml::ElementDocument* document = host_.document();
    if (document == nullptr) {
        return;
    }
    for (const detail::CatalogSidebarTabBinding& binding : detail::catalogSidebarTabBindings) {
        const bool isActive = binding.tabKind == activeTabKind_;
        detail::setElementChosenClass(*document, binding.buttonIdentifier, isActive);
        detail::setElementClass(*document, binding.paneIdentifier, "hidden", !isActive);
    }
    detail::setElementClass(*document, "sidebarPanel", "sidebarHidden", !sidebarVisible_);
    detail::setElementClass(*document, "stageOverlay", "sidebarHidden", !sidebarVisible_);
}

void CatalogUserInterface::setActiveTab(CatalogSidebarTabKind activeTabKind) {
    activeTabKind_ = activeTabKind;
    applySidebarPresentation();
}

void CatalogUserInterface::setSidebarVisible(bool sidebarVisible) {
    sidebarVisible_ = sidebarVisible;
    applySidebarPresentation();
}

void CatalogUserInterface::synchronizeControls(CatalogSpecimenKind activeSpecimen,
                                               const CatalogLightingState& lightingState, bool referenceGridEnabled) {
    Rml::ElementDocument* document = host_.document();
    if (document == nullptr) {
        return;
    }
    suppressingElementEvents_ = true;

    for (const CatalogSpecimenDescriptor& descriptor : catalogSpecimenTable) {
        detail::setElementChosenClass(*document,
                                      std::string(detail::specimenButtonPrefix) + std::string(descriptor.identifier),
                                      descriptor.kind == activeSpecimen);
    }

    detail::setElementChosenClass(*document, "preset_noon", lightingState.activePreset == CatalogLightingPreset::Noon);
    detail::setElementChosenClass(*document, "preset_goldenHour",
                                  lightingState.activePreset == CatalogLightingPreset::GoldenHour);
    detail::setElementChosenClass(*document, "preset_backlight",
                                  lightingState.activePreset == CatalogLightingPreset::Backlight);

    const int azimuthRounded = static_cast<int>(std::lround(lightingState.sunAzimuthDegrees));
    const int elevationRounded = static_cast<int>(std::lround(lightingState.sunElevationDegrees));
    const int wetnessPercent = static_cast<int>(std::lround(lightingState.surfaceWetness * 100.0f));
    detail::setRangeSliderValue(*document, "sunAzimuthSlider", azimuthRounded);
    detail::setRangeSliderValue(*document, "sunElevationSlider", elevationRounded);
    detail::setRangeSliderValue(*document, "surfaceWetnessSlider", wetnessPercent);
    detail::setElementText(*document, "sunAzimuthValue", std::format("{}°", azimuthRounded));
    detail::setElementText(*document, "sunElevationValue", std::format("{}°", elevationRounded));
    detail::setElementText(*document, "surfaceWetnessValue", std::format("{:.2f}", lightingState.surfaceWetness));

    const CatalogSpecimenDescriptor& activeDescriptor = lookupCatalogSpecimen(activeSpecimen);
    detail::setElementText(*document, "specimenBadgeTitle", activeDescriptor.displayName);
    detail::setElementText(*document, "specimenBadgeSubtitle", activeDescriptor.subtitle);
    const glm::vec3 fullDimensions = activeDescriptor.boundingBoxHalfExtentsMeters * 2.0f;
    if (activeDescriptor.isMacroLandscape) {
        detail::setElementText(*document, "specimenBadgeDimensions",
                               std::format("Domain {:.1f} x {:.1f} x {:.1f} km · {}", fullDimensions.x * 0.001f,
                                           fullDimensions.y * 0.001f, fullDimensions.z * 0.001f,
                                           lightingState.clayGeometryMode ? "CLAY" : "Relief Tint"));
        detail::setElementText(*document, "shortcutBar", "B Panel · C Clay · F Frame · G Grid · WASD/QE Fly");
    } else {
        const std::string_view claySuffix =
            lightingState.clayGeometryMode ? std::string_view{" · CLAY"} : std::string_view{};
        detail::setElementText(*document, "specimenBadgeDimensions",
                               std::format("Bounds {:.1f} x {:.1f} x {:.1f} m{}", fullDimensions.x, fullDimensions.y,
                                           fullDimensions.z, claySuffix));
        detail::setElementText(*document, "shortcutBar", "B Panel · C Clay · F Frame · G Grid");
    }
    detail::setElementClass(*document, "specimenBadgeGridScale", "hidden", !referenceGridEnabled);
    if (referenceGridEnabled) {
        const float gridDomainSpanMeters = computeCatalogReferenceGridDomainSpanMeters(activeDescriptor);
        detail::setElementText(*document, "specimenBadgeGridScale",
                               formatCatalogReferenceGridScaleSummary(gridDomainSpanMeters));
    }
    suppressingElementEvents_ = false;
}

void CatalogUserInterface::updateTelemetry(double framesPerSecond, double frameMilliseconds,
                                           double startupMilliseconds) {
    Rml::ElementDocument* document = host_.document();
    if (document == nullptr) {
        return;
    }
    detail::setElementText(*document, "telemetryFrameRate", std::format("{:.0f} FPS", framesPerSecond));
    detail::setElementText(*document, "telemetryFrameTime",
                           std::format("{:.2f} ms/frame · startup {:.0f} ms", frameMilliseconds, startupMilliseconds));
}

void CatalogUserInterface::updateToast(const CatalogToastState& toastState) {
    Rml::ElementDocument* document = host_.document();
    if (document == nullptr) {
        return;
    }
    if (Rml::Element* banner = document->GetElementById("toastBanner"); banner != nullptr) {
        banner->SetClass("hidden", !toastState.visible);
        if (toastState.visible) {
            detail::setElementText(*document, "toastBannerText", toastState.message);
        }
    }
}

SDL_Rect CatalogUserInterface::computeTurntableViewportPixelsForTarget(std::uint32_t targetWidthPixels,
                                                                       std::uint32_t targetHeightPixels,
                                                                       bool hideUserInterface) const noexcept {
    const int safeWidth = static_cast<int>(std::max(targetWidthPixels, 1U));
    const int safeHeight = static_cast<int>(std::max(targetHeightPixels, 1U));
    if (hideUserInterface || !sidebarVisible_) {
        return SDL_Rect{0, 0, safeWidth, safeHeight};
    }
    const int clampedSidebar = detail::computeClampedSidebarPixels(
        static_cast<std::uint32_t>(safeWidth), host_.displayDensityScale(), sidebarWidthDensityPixels);
    return SDL_Rect{clampedSidebar, 0, std::max(1, safeWidth - clampedSidebar), safeHeight};
}

SDL_Rect CatalogUserInterface::computeTurntableViewportPixels(bool hideUserInterface) const noexcept {
    return computeTurntableViewportPixelsForTarget(host_.viewportWidthPixels(), host_.viewportHeightPixels(),
                                                   hideUserInterface);
}

bool CatalogUserInterface::isPointInsideSidebar(float logicalX) const noexcept {
    if (!sidebarVisible_) {
        return false;
    }
    const int clampedSidebar = detail::computeClampedSidebarPixels(
        host_.viewportWidthPixels(), host_.displayDensityScale(), sidebarWidthDensityPixels);
    return logicalX >= 0.0f &&
           logicalX < static_cast<float>(clampedSidebar) / std::max(host_.displayDensityScale(), 1.0e-3f);
}

void CatalogUserInterface::processPointerMotion(float logicalX, float logicalY) {
    host_.processPointerMotion(logicalX, logicalY);
}

void CatalogUserInterface::processMouseButton(int buttonIndex, bool pressed) {
    host_.processMouseButton(buttonIndex, pressed);
}

void CatalogUserInterface::processMouseWheel(float wheelDeltaY) {
    host_.processMouseWheel(wheelDeltaY);
}

bool CatalogUserInterface::renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture) {
    return host_.renderOverlay(commandBuffer, colorTargetTexture);
}

void CatalogUserInterface::finishFrameSubmission(bool wasSubmitted) noexcept {
    host_.finishFrameSubmission(wasSubmitted);
}

void CatalogUserInterface::ProcessEvent(Rml::Event& event) {
    if (suppressingElementEvents_) {
        return;
    }
    if (const auto selectedTab = detail::findCatalogSidebarTabFromClickEvent(event); selectedTab) {
        setActiveTab(*selectedTab);
        return;
    }
    detail::dispatchCatalogInterfaceEvent(event, callbacks_);
}

} // namespace derivean::catalog
