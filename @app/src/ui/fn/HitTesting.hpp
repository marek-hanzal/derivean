#pragma once

#include "string-identifier/fn/StringIdentifierOperations.hpp"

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

[[nodiscard]] inline bool isInteractiveTagName(std::string_view tagName) noexcept {
    using engine::stringIdentifier::hashStringIdentifier;
    using engine::stringIdentifier::makeCompileTimeStringIdentifier;
    switch (hashStringIdentifier(tagName).value) {
    case makeCompileTimeStringIdentifier("button").value:
    case makeCompileTimeStringIdentifier("input").value:
    case makeCompileTimeStringIdentifier("select").value:
    case makeCompileTimeStringIdentifier("label").value:
    case makeCompileTimeStringIdentifier("a").value:
        return true;
    default:
        return false;
    }
}

[[nodiscard]] inline bool isInteractiveContainerIdentifier(std::string_view identifier) noexcept {
    using engine::stringIdentifier::hashStringIdentifier;
    using engine::stringIdentifier::makeCompileTimeStringIdentifier;
    switch (hashStringIdentifier(identifier).value) {
    case makeCompileTimeStringIdentifier("details").value:
    case makeCompileTimeStringIdentifier("timeline").value:
    case makeCompileTimeStringIdentifier("setup").value:
    case makeCompileTimeStringIdentifier("guide").value:
    case makeCompileTimeStringIdentifier("pauseMenu").value:
    case makeCompileTimeStringIdentifier("archiveBrowser").value:
    case makeCompileTimeStringIdentifier("shade").value:
    case makeCompileTimeStringIdentifier("storageNotice").value:
    case makeCompileTimeStringIdentifier("feedback").value:
    case makeCompileTimeStringIdentifier("legendPanel").value:
    case makeCompileTimeStringIdentifier("mapLayersPanel").value:
    case makeCompileTimeStringIdentifier("archetypesPanel").value:
    case makeCompileTimeStringIdentifier("poiPopover").value:
    case makeCompileTimeStringIdentifier("bolidePopover").value:
    case makeCompileTimeStringIdentifier("archetypePopover").value:
    case makeCompileTimeStringIdentifier("surfaceInspectorOverlay").value:
    case makeCompileTimeStringIdentifier("surfaceTimeScaleControls").value:
        return true;
    default:
        return false;
    }
}

[[nodiscard]] inline bool isOverInteractiveControl(const Rml::Element* hovered) noexcept {
    for (const Rml::Element* current = hovered; current != nullptr; current = current->GetParentNode()) {
        if (isInteractiveTagName(current->GetTagName()) || isInteractiveContainerIdentifier(current->GetId())) {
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
