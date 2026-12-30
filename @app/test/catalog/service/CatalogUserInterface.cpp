#include "service/CatalogUserInterface.hpp"

#include "constant/CatalogSpecimenTable.hpp"
#include "fn/CatalogInterfaceElementHelpers.hpp"

#include <RmlUi/Core/Core.h>
#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/Event.h>
#include <RmlUi/Core/ScrollTypes.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <format>
#include <string>

namespace derivean::application::catalog {

CatalogUserInterface::~CatalogUserInterface() {
    shutdown();
}

bool CatalogUserInterface::initialize(const render::device::GraphicsDevice& graphicsDevice,
                                      const std::filesystem::path& interfaceDirectory,
                                      std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                      float displayDensityScale, CatalogUserInterfaceCallbacks callbacks) {
    viewportWidthPixels_ = std::max(viewportWidthPixels, 1U);
    viewportHeightPixels_ = std::max(viewportHeightPixels, 1U);
    displayDensityScale_ = displayDensityScale > 0.0f ? displayDensityScale : 1.0f;
    callbacks_ = std::move(callbacks);

    if (!renderBackend_.initialize(graphicsDevice)) {
        return false;
    }

    systemBackend_.setWindow(graphicsDevice.windowHandle());
    fileBackend_ = std::make_unique<CatalogFileBackend>(interfaceDirectory);
    Rml::SetSystemInterface(&systemBackend_);
    Rml::SetFileInterface(fileBackend_.get());
    Rml::SetRenderInterface(&renderBackend_);

    if (!Rml::Initialise()) {
        std::fprintf(stderr, "[catalog-ui] Rml::Initialise failed.\n");
        renderBackend_.shutdown();
        return false;
    }
    libraryInitialized_ = true;
    if (!Rml::LoadFontFace("fonts/Inter.ttf", true) || !Rml::LoadFontFace("fonts/JetBrainsMono-Medium.ttf", false)) {
        std::fprintf(stderr, "[catalog-ui] Failed to load embedded Inter / JetBrainsMono fonts.\n");
        shutdown();
        return false;
    }
    context_ = Rml::CreateContext("derivean-archetype-catalog", Rml::Vector2i(static_cast<int>(viewportWidthPixels_),
                                                                              static_cast<int>(viewportHeightPixels_)));
    if (context_ == nullptr) {
        shutdown();
        return false;
    }
    context_->SetDensityIndependentPixelRatio(displayDensityScale_);
    context_->SetDefaultScrollBehavior(Rml::ScrollBehavior::Instant, 1);
    document_ = context_->LoadDocument("catalog.rml");
    if (document_ == nullptr) {
        std::fprintf(stderr, "[catalog-ui] Failed to load catalog.rml from %s.\n", interfaceDirectory.string().c_str());
        shutdown();
        return false;
    }
    document_->AddEventListener(Rml::EventId::Click, this);
    document_->AddEventListener(Rml::EventId::Change, this);
    document_->Show();
    context_->Update();
    return true;
}

void CatalogUserInterface::shutdown() noexcept {
    if (document_ != nullptr) {
        document_->RemoveEventListener(Rml::EventId::Click, this);
        document_->RemoveEventListener(Rml::EventId::Change, this);
        document_->Close();
        document_ = nullptr;
    }
    if (context_ != nullptr) {
        Rml::RemoveContext(context_->GetName());
        context_ = nullptr;
    }
    if (libraryInitialized_) {
        Rml::Shutdown();
        libraryInitialized_ = false;
    }
    renderBackend_.shutdown();
    fileBackend_.reset();
}

void CatalogUserInterface::resizeViewport(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels,
                                          float displayDensityScale) {
    viewportWidthPixels_ = std::max(viewportWidthPixels, 1U);
    viewportHeightPixels_ = std::max(viewportHeightPixels, 1U);
    displayDensityScale_ = displayDensityScale > 0.0f ? displayDensityScale : 1.0f;
    if (context_ != nullptr) {
        context_->SetDensityIndependentPixelRatio(displayDensityScale_);
        context_->SetDimensions(
            Rml::Vector2i(static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_)));
    }
}

void CatalogUserInterface::synchronizeControls(CatalogSpecimenKind activeSpecimen,
                                               const CatalogLightingState& lightingState) {
    if (document_ == nullptr) {
        return;
    }
    suppressingElementEvents_ = true;

    for (const CatalogSpecimenDescriptor& descriptor : catalogSpecimenTable) {
        detail::setElementChosenClass(*document_,
                                      std::string(detail::specimenButtonPrefix) + std::string(descriptor.identifier),
                                      descriptor.kind == activeSpecimen);
    }

    detail::setElementChosenClass(*document_, "preset_noon", lightingState.activePreset == CatalogLightingPreset::Noon);
    detail::setElementChosenClass(*document_, "preset_goldenHour",
                                  lightingState.activePreset == CatalogLightingPreset::GoldenHour);
    detail::setElementChosenClass(*document_, "preset_backlight",
                                  lightingState.activePreset == CatalogLightingPreset::Backlight);

    const int azimuthRounded = static_cast<int>(std::lround(lightingState.sunAzimuthDegrees));
    const int elevationRounded = static_cast<int>(std::lround(lightingState.sunElevationDegrees));
    const int wetnessPercent = static_cast<int>(std::lround(lightingState.surfaceWetness * 100.0f));
    detail::setRangeSliderValue(*document_, "sunAzimuthSlider", azimuthRounded);
    detail::setRangeSliderValue(*document_, "sunElevationSlider", elevationRounded);
    detail::setRangeSliderValue(*document_, "surfaceWetnessSlider", wetnessPercent);
    detail::setElementText(*document_, "sunAzimuthValue", std::format("{}°", azimuthRounded));
    detail::setElementText(*document_, "sunElevationValue", std::format("{}°", elevationRounded));
    detail::setElementText(*document_, "surfaceWetnessValue", std::format("{:.2f}", lightingState.surfaceWetness));

    detail::setElementChosenClass(*document_, "material_default",
                                  lightingState.materialOverrideClass == catalogMaterialOverrideDefault);
    for (std::uint32_t materialClass = 0U; materialClass < 12U; ++materialClass) {
        detail::setElementChosenClass(*document_,
                                      std::string(detail::materialButtonPrefix) + std::to_string(materialClass),
                                      lightingState.materialOverrideClass == materialClass);
    }

    const CatalogSpecimenDescriptor& activeDescriptor = lookupCatalogSpecimen(activeSpecimen);
    detail::setElementText(*document_, "specimenBadgeTitle", activeDescriptor.displayName);
    detail::setElementText(*document_, "specimenBadgeSubtitle", activeDescriptor.subtitle);
    const glm::vec3 fullDimensions = activeDescriptor.boundingBoxHalfExtentsMeters * 2.0f;
    detail::setElementText(
        *document_, "specimenBadgeDimensions",
        std::format("Bounds {:.1f} x {:.1f} x {:.1f} m", fullDimensions.x, fullDimensions.y, fullDimensions.z));
    suppressingElementEvents_ = false;
}

void CatalogUserInterface::updateTelemetry(double framesPerSecond, double frameMilliseconds,
                                           double startupMilliseconds) {
    if (document_ == nullptr) {
        return;
    }
    detail::setElementText(*document_, "telemetryFrameRate", std::format("{:.0f} FPS", framesPerSecond));
    detail::setElementText(*document_, "telemetryFrameTime",
                           std::format("{:.2f} ms/frame · startup {:.0f} ms", frameMilliseconds, startupMilliseconds));
}

void CatalogUserInterface::updateToast(const CatalogToastState& toastState) {
    if (document_ == nullptr) {
        return;
    }
    if (Rml::Element* banner = document_->GetElementById("toastBanner"); banner != nullptr) {
        banner->SetClass("hidden", !toastState.visible);
        banner->SetClass("error", toastState.isError);
        if (toastState.visible) {
            detail::setElementText(*document_, "toastBannerText", toastState.message);
        }
    }
}

SDL_Rect CatalogUserInterface::computeTurntableViewportPixelsForTarget(std::uint32_t targetWidthPixels,
                                                                       std::uint32_t targetHeightPixels,
                                                                       bool hideUserInterface) const noexcept {
    const int safeWidth = static_cast<int>(std::max(targetWidthPixels, 1U));
    const int safeHeight = static_cast<int>(std::max(targetHeightPixels, 1U));
    if (hideUserInterface) {
        return SDL_Rect{0, 0, safeWidth, safeHeight};
    }
    const int clampedSidebar = detail::computeClampedSidebarPixels(static_cast<std::uint32_t>(safeWidth),
                                                                   displayDensityScale_, sidebarWidthDensityPixels);
    return SDL_Rect{clampedSidebar, 0, std::max(1, safeWidth - clampedSidebar), safeHeight};
}

SDL_Rect CatalogUserInterface::computeTurntableViewportPixels(bool hideUserInterface) const noexcept {
    return computeTurntableViewportPixelsForTarget(viewportWidthPixels_, viewportHeightPixels_, hideUserInterface);
}

bool CatalogUserInterface::isPointInsideSidebar(float logicalX) const noexcept {
    const int clampedSidebar =
        detail::computeClampedSidebarPixels(viewportWidthPixels_, displayDensityScale_, sidebarWidthDensityPixels);
    return logicalX >= 0.0f && logicalX < static_cast<float>(clampedSidebar) / std::max(displayDensityScale_, 1.0e-3f);
}

void CatalogUserInterface::processPointerMotion(float logicalX, float logicalY) {
    if (context_ != nullptr) {
        context_->ProcessMouseMove(static_cast<int>(std::lround(logicalX * displayDensityScale_)),
                                   static_cast<int>(std::lround(logicalY * displayDensityScale_)), 0);
    }
}

void CatalogUserInterface::processMouseButton(int buttonIndex, bool pressed) {
    if (context_ == nullptr) {
        return;
    }
    if (pressed) {
        context_->ProcessMouseButtonDown(buttonIndex, 0);
    } else {
        context_->ProcessMouseButtonUp(buttonIndex, 0);
    }
}

void CatalogUserInterface::processMouseWheel(float wheelDeltaY) {
    if (context_ != nullptr) {
        context_->ProcessMouseWheel(-wheelDeltaY, 0);
    }
}

bool CatalogUserInterface::renderOverlay(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture) {
    if (context_ == nullptr || document_ == nullptr) {
        return true;
    }
    if (!context_->Update()) {
        return false;
    }
    renderBackend_.beginFrameRecording(viewportWidthPixels_, viewportHeightPixels_);
    const bool rendered = context_->Render();
    if (renderBackend_.textureGenerationFailed()) {
        Rml::ReleaseFontResources();
        return false;
    }
    return rendered && renderBackend_.uploadAndDrawFrame(commandBuffer, colorTargetTexture);
}

void CatalogUserInterface::finishFrameSubmission(bool wasSubmitted) noexcept {
    renderBackend_.finishFrameSubmission(wasSubmitted);
}

void CatalogUserInterface::ProcessEvent(Rml::Event& event) {
    if (!suppressingElementEvents_) {
        detail::dispatchCatalogInterfaceEvent(event, callbacks_);
    }
}

} // namespace derivean::application::catalog
