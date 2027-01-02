#pragma once

#include "interface/schema/SandboxInterfaceCallbacks.hpp"
#include "scene/constant/SandboxSceneCatalog.hpp"
#include "scene/schema/SandboxLightingPreset.hpp"
#include "scene/schema/SandboxWeatherPreset.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <RmlUi/Core/StringUtilities.h>
#include <string_view>

namespace derivean::sandbox::detail {

inline constexpr std::string_view sceneButtonPrefix = "scene_";
inline constexpr std::string_view lightingButtonPrefix = "lighting_";
inline constexpr std::string_view weatherButtonPrefix = "weather_";

inline void assignElementText(Rml::ElementDocument& document, const std::string& elementIdentifier,
                              const std::string& text) {
    if (Rml::Element* element = document.GetElementById(elementIdentifier); element != nullptr) {
        const auto* previousRawText = element->GetAttribute("last-raw-text");
        if (previousRawText != nullptr && previousRawText->GetReference<Rml::String>() == text) {
            return;
        }
        element->SetAttribute("last-raw-text", text);
        element->SetInnerRML(Rml::StringUtilities::EncodeRml(text));
    }
}

inline void assignElementClass(Rml::ElementDocument& document, const std::string& elementIdentifier,
                               const std::string& className, bool enabled) {
    if (Rml::Element* element = document.GetElementById(elementIdentifier); element != nullptr) {
        if (element->IsClassSet(className) != enabled) {
            element->SetClass(className, enabled);
        }
    }
}

inline void routeSandboxInterfaceClick(Rml::Event& event, const SandboxInterfaceCallbacks& callbacks) {
    if (event.GetId() != Rml::EventId::Click) {
        return;
    }
    Rml::Element* target = event.GetTargetElement();
    while (target != nullptr && target->GetId().empty()) {
        target = target->GetParentNode();
    }
    if (target == nullptr) {
        return;
    }
    const std::string_view identifier = target->GetId();
    if (identifier.starts_with(sceneButtonPrefix)) {
        const auto sceneIndex = findSandboxSceneIndexByIdentifier(identifier.substr(sceneButtonPrefix.size()));
        if (sceneIndex && callbacks.onSelectScene) {
            callbacks.onSelectScene(*sceneIndex);
        }
        return;
    }
    if (identifier.starts_with(lightingButtonPrefix)) {
        const auto preset = parseSandboxLightingPreset(identifier.substr(lightingButtonPrefix.size()));
        if (preset && callbacks.onSelectLightingPreset) {
            callbacks.onSelectLightingPreset(*preset);
        }
        return;
    }
    if (identifier.starts_with(weatherButtonPrefix)) {
        const auto preset = parseSandboxWeatherPreset(identifier.substr(weatherButtonPrefix.size()));
        if (preset && callbacks.onSelectWeatherPreset) {
            callbacks.onSelectWeatherPreset(*preset);
        }
        return;
    }
    if (identifier == "action_advanceSolarHour" && callbacks.onAdvanceSolarHour) {
        callbacks.onAdvanceSolarHour();
    } else if (identifier == "action_toggleLiveTime" && callbacks.onToggleLiveTime) {
        callbacks.onToggleLiveTime();
    } else if (identifier == "action_toggleFlight" && callbacks.onToggleFlight) {
        callbacks.onToggleFlight();
    } else if (identifier == "action_cycleFlashlight" && callbacks.onCycleFlashlight) {
        callbacks.onCycleFlashlight();
    } else if (identifier == "action_toggleClayMode" && callbacks.onToggleClayGeometryMode) {
        callbacks.onToggleClayGeometryMode();
    } else if (identifier == "action_resetPose" && callbacks.onResetPose) {
        callbacks.onResetPose();
    } else if (identifier == "action_captureScreenshot" && callbacks.onCaptureScreenshot) {
        callbacks.onCaptureScreenshot();
    } else if (identifier == "surfaceInspectorClose" && callbacks.onCloseSurfaceInspector) {
        callbacks.onCloseSurfaceInspector();
    } else if (identifier == "surfaceInspectorCopy" && callbacks.onCopySurfaceInspector) {
        callbacks.onCopySurfaceInspector();
    }
}

} // namespace derivean::sandbox::detail
