#pragma once

#include "checklist/constant/SandboxChecklistCatalog.hpp"
#include "interface/schema/SandboxInterfaceCallbacks.hpp"
#include "scene/constant/SandboxSceneCatalog.hpp"
#include "scene/schema/SandboxLightingPreset.hpp"
#include "scene/schema/SandboxWeatherPreset.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Event.h>
#include <RmlUi/Core/StringUtilities.h>
#include <charconv>
#include <cstddef>
#include <string>
#include <string_view>

namespace derivean::sandbox::detail {

inline constexpr std::string_view drawerTabButtonPrefix = "tab_";
inline constexpr std::string_view sceneButtonPrefix = "scene_";
inline constexpr std::string_view lightingButtonPrefix = "lighting_";
inline constexpr std::string_view weatherButtonPrefix = "weather_";
inline constexpr std::string_view checklistItemButtonPrefix = "checklistItem_";
inline constexpr std::string_view checklistStatusButtonPrefix = "checklistStatus_";
inline constexpr std::string_view checklistVariantButtonPrefix = "checklistVariant_";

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

inline void routeSandboxInterfaceClick(Rml::Event& event, const SandboxInterfaceCallbacks& callbacks,
                                       std::size_t activeChecklistItemIndex) {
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

    if (identifier.starts_with(drawerTabButtonPrefix)) {
        const auto tab = parseSandboxDrawerTab(identifier.substr(drawerTabButtonPrefix.size()));
        if (tab && callbacks.onSelectDrawerTab) {
            callbacks.onSelectDrawerTab(*tab);
        }
        return;
    }
    if (identifier.starts_with(checklistItemButtonPrefix)) {
        const auto itemIndex =
            findSandboxChecklistItemIndexByIdentifier(identifier.substr(checklistItemButtonPrefix.size()));
        if (itemIndex && callbacks.onSelectChecklistItem) {
            callbacks.onSelectChecklistItem(*itemIndex);
        }
        return;
    }
    if (identifier.starts_with(checklistStatusButtonPrefix)) {
        const auto itemIndex =
            findSandboxChecklistItemIndexByIdentifier(identifier.substr(checklistStatusButtonPrefix.size()));
        if (itemIndex && callbacks.onCycleChecklistItemStatus) {
            callbacks.onCycleChecklistItemStatus(*itemIndex);
        }
        return;
    }
    if (identifier.starts_with(checklistVariantButtonPrefix)) {
        const std::string_view suffix = identifier.substr(checklistVariantButtonPrefix.size());
        std::size_t variantIndex = 0U;
        const auto parseResult = std::from_chars(suffix.data(), suffix.data() + suffix.size(), variantIndex);
        if (parseResult.ec == std::errc{} && parseResult.ptr == suffix.data() + suffix.size() &&
            callbacks.onSelectChecklistVariant) {
            callbacks.onSelectChecklistVariant(variantIndex);
        }
        return;
    }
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

    if (identifier == "checklist_previous" && callbacks.onNavigateChecklistDelta) {
        callbacks.onNavigateChecklistDelta(-1);
    } else if (identifier == "checklist_next" && callbacks.onNavigateChecklistDelta) {
        callbacks.onNavigateChecklistDelta(1);
    } else if (identifier == "checklist_markOk" && callbacks.onSetChecklistItemStatus) {
        callbacks.onSetChecklistItemStatus(activeChecklistItemIndex, SandboxChecklistStatus::Passed);
    } else if (identifier == "checklist_markBug" && callbacks.onSetChecklistItemStatus) {
        callbacks.onSetChecklistItemStatus(activeChecklistItemIndex, SandboxChecklistStatus::Failed);
    } else if (identifier == "checklist_markPending" && callbacks.onSetChecklistItemStatus) {
        callbacks.onSetChecklistItemStatus(activeChecklistItemIndex, SandboxChecklistStatus::Pending);
    } else if (identifier == "checklist_resetAll" && callbacks.onResetChecklistStatuses) {
        callbacks.onResetChecklistStatuses();
    } else if (identifier == "action_advanceSolarHour" && callbacks.onAdvanceSolarHour) {
        callbacks.onAdvanceSolarHour();
    } else if (identifier == "action_toggleLiveTime" && callbacks.onToggleLiveTime) {
        callbacks.onToggleLiveTime();
    } else if (identifier == "action_toggleFlight" && callbacks.onToggleFlight) {
        callbacks.onToggleFlight();
    } else if (identifier == "action_cycleFlashlight" && callbacks.onCycleFlashlight) {
        callbacks.onCycleFlashlight();
    } else if (identifier == "action_toggleClayMode" && callbacks.onToggleClayGeometryMode) {
        callbacks.onToggleClayGeometryMode();
    } else if (identifier == "action_toggleHighDynamicRange" && callbacks.onToggleHighDynamicRangePreference) {
        callbacks.onToggleHighDynamicRangePreference();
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
