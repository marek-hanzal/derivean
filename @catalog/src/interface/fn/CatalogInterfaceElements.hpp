#pragma once

#include "interface/schema/CatalogSidebarTabKind.hpp"
#include "interface/service/CatalogUserInterface.hpp"
#include "specimen/constant/CatalogSpecimenTable.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Elements/ElementFormControlInput.h>
#include <RmlUi/Core/Event.h>
#include <RmlUi/Core/StringUtilities.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <optional>
#include <string>
#include <string_view>

namespace derivean::catalog::detail {

inline constexpr std::string_view specimenButtonPrefix = "specimen_";

struct CatalogSidebarTabBinding {
    CatalogSidebarTabKind tabKind = CatalogSidebarTabKind::Catalogue;
    std::string_view buttonIdentifier{};
    std::string_view paneIdentifier{};
};

inline constexpr std::array<CatalogSidebarTabBinding, 2U> catalogSidebarTabBindings{{
    {CatalogSidebarTabKind::Catalogue, "catalogueTabButton", "catalogueTabPane"},
    {CatalogSidebarTabKind::Lighting, "lightingTabButton", "lightingTabPane"},
}};

inline void setElementText(Rml::ElementDocument& document, const char* elementIdentifier, std::string_view text) {
    if (Rml::Element* element = document.GetElementById(elementIdentifier); element != nullptr) {
        element->SetInnerRML(Rml::StringUtilities::EncodeRml(Rml::String(text)));
    }
}

inline void setElementClass(Rml::ElementDocument& document, std::string_view elementIdentifier,
                            std::string_view className, bool enabled) {
    if (Rml::Element* element = document.GetElementById(std::string(elementIdentifier)); element != nullptr) {
        element->SetClass(std::string(className), enabled);
    }
}

inline void setElementChosenClass(Rml::ElementDocument& document, std::string_view elementIdentifier, bool chosen) {
    setElementClass(document, elementIdentifier, "chosen", chosen);
}

inline void setRangeSliderValue(Rml::ElementDocument& document, const char* elementIdentifier, int value) {
    if (Rml::Element* element = document.GetElementById(elementIdentifier); element != nullptr) {
        if (auto* inputElement = dynamic_cast<Rml::ElementFormControlInput*>(element); inputElement != nullptr) {
            inputElement->SetValue(std::to_string(value));
        }
    }
}

[[nodiscard]] inline std::optional<CatalogSidebarTabKind> findCatalogSidebarTabFromClickEvent(
    Rml::Event& event) noexcept {
    if (event.GetId() != Rml::EventId::Click) {
        return std::nullopt;
    }
    const Rml::Element* targetElement = event.GetTargetElement();
    if (targetElement == nullptr) {
        return std::nullopt;
    }
    const std::string_view identifier = targetElement->GetId();
    for (const CatalogSidebarTabBinding& binding : catalogSidebarTabBindings) {
        if (binding.buttonIdentifier == identifier) {
            return binding.tabKind;
        }
    }
    return std::nullopt;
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
