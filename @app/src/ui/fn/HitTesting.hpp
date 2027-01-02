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
        return tagName == "button";
    case makeCompileTimeStringIdentifier("input").value:
        return tagName == "input";
    case makeCompileTimeStringIdentifier("select").value:
        return tagName == "select";
    case makeCompileTimeStringIdentifier("label").value:
        return tagName == "label";
    case makeCompileTimeStringIdentifier("a").value:
        return tagName == "a";
    default:
        return false;
    }
}

[[nodiscard]] inline bool isInteractiveContainerIdentifier(std::string_view identifier) noexcept {
    using engine::stringIdentifier::hashStringIdentifier;
    using engine::stringIdentifier::makeCompileTimeStringIdentifier;
    switch (hashStringIdentifier(identifier).value) {
    case makeCompileTimeStringIdentifier("details").value:
        return identifier == "details";
    case makeCompileTimeStringIdentifier("timeline").value:
        return identifier == "timeline";
    case makeCompileTimeStringIdentifier("setup").value:
        return identifier == "setup";
    case makeCompileTimeStringIdentifier("guide").value:
        return identifier == "guide";
    case makeCompileTimeStringIdentifier("pauseMenu").value:
        return identifier == "pauseMenu";
    case makeCompileTimeStringIdentifier("archiveBrowser").value:
        return identifier == "archiveBrowser";
    case makeCompileTimeStringIdentifier("shade").value:
        return identifier == "shade";
    case makeCompileTimeStringIdentifier("storageNotice").value:
        return identifier == "storageNotice";
    case makeCompileTimeStringIdentifier("feedback").value:
        return identifier == "feedback";
    case makeCompileTimeStringIdentifier("legendPanel").value:
        return identifier == "legendPanel";
    case makeCompileTimeStringIdentifier("mapLayersPanel").value:
        return identifier == "mapLayersPanel";
    case makeCompileTimeStringIdentifier("archetypesPanel").value:
        return identifier == "archetypesPanel";
    case makeCompileTimeStringIdentifier("poiPopover").value:
        return identifier == "poiPopover";
    case makeCompileTimeStringIdentifier("bolidePopover").value:
        return identifier == "bolidePopover";
    case makeCompileTimeStringIdentifier("archetypePopover").value:
        return identifier == "archetypePopover";
    case makeCompileTimeStringIdentifier("surfaceInspectorOverlay").value:
        return identifier == "surfaceInspectorOverlay";
    case makeCompileTimeStringIdentifier("surfaceTimeScaleControls").value:
        return identifier == "surfaceTimeScaleControls";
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
