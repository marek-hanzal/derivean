#pragma once

#include <RmlUi/Core/Element.h>
#include <SDL3/SDL_rect.h>
#include <cmath>
#include <string_view>

namespace derivean::application::ui {

[[nodiscard]] inline const Rml::Element* findOwningButton(const Rml::Element* hovered) noexcept {
    for (const Rml::Element* current = hovered; current != nullptr; current = current->GetParentNode()) {
        if (current->GetTagName() == "button") {
            return current;
        }
    }
    return nullptr;
}

[[nodiscard]] inline bool isButtonDisabled(const Rml::Element& button) noexcept {
    return button.IsClassSet("inactive") || button.IsPseudoClassSet("disabled") || !button.IsVisible(true);
}

[[nodiscard]] inline const Rml::Element* findDismissibleBanner(const Rml::Element* hovered) noexcept {
    for (const Rml::Element* current = hovered; current != nullptr; current = current->GetParentNode()) {
        const std::string_view identifier = current->GetId();
        if (identifier == "storageNotice" || identifier == "feedback") {
            return current;
        }
    }
    return nullptr;
}

[[nodiscard]] inline bool isOverInteractiveControl(const Rml::Element* hovered) noexcept {
    for (const Rml::Element* current = hovered; current != nullptr; current = current->GetParentNode()) {
        const std::string_view tag = current->GetTagName();
        if (tag == "button" || tag == "input" || tag == "select" || tag == "label" || tag == "a") {
            return true;
        }
        const std::string_view identifier = current->GetId();
        if (identifier == "details" || identifier == "timeline" || identifier == "setup" || identifier == "guide" ||
            identifier == "pauseMenu" || identifier == "archiveBrowser" || identifier == "shade" ||
            identifier == "storageNotice" || identifier == "feedback" || identifier == "legendPanel" ||
            identifier == "mapLayersPanel" || identifier == "archetypesPanel" || identifier == "poiPopover" ||
            identifier == "bolidePopover" || identifier == "archetypePopover" ||
            identifier == "surfaceInspectorOverlay" || identifier == "surfaceTimeScaleControls") {
            return true;
        }
    }
    return false;
}

[[nodiscard]] inline bool isPointInViewport(const SDL_Rect& viewport, float horizontal, float vertical,
                                            float displayDensityScale) noexcept {
    if (viewport.w <= 0 || viewport.h <= 0) {
        return false;
    }
    const int pixelHorizontal = static_cast<int>(std::lround(horizontal * displayDensityScale));
    const int pixelVertical = static_cast<int>(std::lround(vertical * displayDensityScale));
    return pixelHorizontal >= viewport.x && pixelHorizontal < viewport.x + viewport.w && pixelVertical >= viewport.y &&
           pixelVertical < viewport.y + viewport.h;
}

} // namespace derivean::application::ui
