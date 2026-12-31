#pragma once

#include "interface/service/CatalogUserInterface.hpp"
#include "specimen/constant/CatalogSpecimenTable.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Elements/ElementFormControlInput.h>
#include <RmlUi/Core/Event.h>
#include <RmlUi/Core/StringUtilities.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <string>
#include <string_view>

namespace derivean::catalog::detail {

inline constexpr std::string_view specimenButtonPrefix = "specimen_";
inline constexpr std::string_view materialButtonPrefix = "material_";

inline void setElementText(Rml::ElementDocument& document, const char* elementIdentifier, std::string_view text) {
    if (Rml::Element* element = document.GetElementById(elementIdentifier); element != nullptr) {
        element->SetInnerRML(Rml::StringUtilities::EncodeRml(Rml::String(text)));
    }
}

inline void setElementChosenClass(Rml::ElementDocument& document, const std::string& elementIdentifier, bool chosen) {
    if (Rml::Element* element = document.GetElementById(elementIdentifier); element != nullptr) {
        element->SetClass("chosen", chosen);
    }
}

inline void setRangeSliderValue(Rml::ElementDocument& document, const char* elementIdentifier, int value) {
    if (Rml::Element* element = document.GetElementById(elementIdentifier); element != nullptr) {
        if (auto* inputElement = dynamic_cast<Rml::ElementFormControlInput*>(element); inputElement != nullptr) {
            inputElement->SetValue(std::to_string(value));
        }
    }
}

inline void dispatchCatalogInterfaceEvent(Rml::Event& event, const CatalogUserInterfaceCallbacks& callbacks) {
    Rml::Element* targetElement = event.GetTargetElement();
    if (targetElement == nullptr) {
        return;
    }
    const std::string identifier = targetElement->GetId();
    if (event.GetId() == Rml::EventId::Click) {
        if (identifier.starts_with(specimenButtonPrefix)) {
            const std::string_view specimenIdentifier =
                std::string_view(identifier).substr(specimenButtonPrefix.size());
            if (const auto kind = findCatalogSpecimenByIdentifier(specimenIdentifier);
                kind && callbacks.onSelectSpecimen) {
                callbacks.onSelectSpecimen(*kind);
            }
        } else if (identifier == "preset_noon" && callbacks.onSelectLightingPreset) {
            callbacks.onSelectLightingPreset(CatalogLightingPreset::Noon);
        } else if (identifier == "preset_goldenHour" && callbacks.onSelectLightingPreset) {
            callbacks.onSelectLightingPreset(CatalogLightingPreset::GoldenHour);
        } else if (identifier == "preset_backlight" && callbacks.onSelectLightingPreset) {
            callbacks.onSelectLightingPreset(CatalogLightingPreset::Backlight);
        } else if (identifier == "material_default" && callbacks.onSelectMaterialOverride) {
            callbacks.onSelectMaterialOverride(catalogMaterialOverrideDefault);
        } else if (identifier.starts_with(materialButtonPrefix) && callbacks.onSelectMaterialOverride) {
            const std::string suffix = identifier.substr(materialButtonPrefix.size());
            const auto classValue = static_cast<std::uint32_t>(std::strtoul(suffix.c_str(), nullptr, 10));
            if (classValue < 12U) {
                callbacks.onSelectMaterialOverride(classValue);
            }
        } else if (identifier == "action_reload" && callbacks.onRequestHotReload) {
            callbacks.onRequestHotReload();
        } else if (identifier == "action_screenshot" && callbacks.onRequestScreenshot) {
            callbacks.onRequestScreenshot();
        } else if (identifier == "action_frame" && callbacks.onRequestFrameCamera) {
            callbacks.onRequestFrameCamera();
        } else if (identifier == "action_clayMode" && callbacks.onToggleClayGeometryMode) {
            callbacks.onToggleClayGeometryMode();
        }
    } else if (event.GetId() == Rml::EventId::Change) {
        const auto* inputElement = dynamic_cast<Rml::ElementFormControlInput*>(targetElement);
        if (inputElement == nullptr) {
            return;
        }
        const float parsedValue = std::strtof(inputElement->GetValue().c_str(), nullptr);
        if (identifier == "sunAzimuthSlider" && callbacks.onChangeSunAzimuthDegrees) {
            callbacks.onChangeSunAzimuthDegrees(parsedValue);
        } else if (identifier == "sunElevationSlider" && callbacks.onChangeSunElevationDegrees) {
            callbacks.onChangeSunElevationDegrees(parsedValue);
        } else if (identifier == "surfaceWetnessSlider" && callbacks.onChangeSurfaceWetness) {
            callbacks.onChangeSurfaceWetness(std::clamp(parsedValue * 0.01f, 0.0f, 1.0f));
        }
    }
}

[[nodiscard]] inline int computeClampedSidebarPixels(std::uint32_t targetWidthPixels, float displayDensityScale,
                                                     float sidebarWidthDensityPixels) noexcept {
    const int sidebarPixels = static_cast<int>(std::lround(sidebarWidthDensityPixels * displayDensityScale));
    return std::clamp(sidebarPixels, 0, std::max(0, static_cast<int>(targetWidthPixels) - 64));
}

} // namespace derivean::catalog::detail
