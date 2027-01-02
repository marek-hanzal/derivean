#pragma once
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Elements/ElementFormControlInput.h>
#include <RmlUi/Core/ID.h>
#include <RmlUi/Core/Property.h>
#include <RmlUi/Core/StringUtilities.h>
#include <RmlUi/Core/StyleTypes.h>
#include <stdexcept>
#include <string_view>

namespace derivean::application::ui {
inline Rml::Element& element(Rml::ElementDocument& document, const std::string& identifier) {
    auto* found = document.GetElementById(identifier);
    if (!found) {
        throw std::logic_error("Missing desktop element " + identifier);
    }
    return *found;
}

inline Rml::ElementFormControlInput& field(Rml::ElementDocument& document, const std::string& identifier) {
    auto& found = element(document, identifier);
    if (found.GetTagName() != "input") {
        throw std::logic_error("Expected a text input for " + identifier);
    }
    return static_cast<Rml::ElementFormControlInput&>(found);
}

inline void showElement(Rml::Element& target, bool visible) {
    const Rml::Property* displayProperty = target.GetLocalProperty(Rml::PropertyId::Display);
    const bool hasInlineNone = displayProperty != nullptr && displayProperty->unit == Rml::Unit::KEYWORD &&
                               displayProperty->Get<int>() == static_cast<int>(Rml::Style::Display::None);
    if (visible) {
        if (displayProperty != nullptr) {
            target.RemoveProperty(Rml::PropertyId::Display);
        }
    } else if (!hasInlineNone) {
        target.SetProperty(Rml::PropertyId::Display, Rml::Property(Rml::Style::Display::None));
    }
}

inline void show(Rml::ElementDocument& document, const std::string& identifier, bool visible) {
    showElement(element(document, identifier), visible);
}

inline void encodeRmlTextIntoBuffer(std::string_view text, std::string& encodedOut) {
    encodedOut.clear();
    encodedOut.reserve(text.size());
    for (const char character : text) {
        switch (character) {
        case '&':
            encodedOut.append("&amp;");
            break;
        case '<':
            encodedOut.append("&lt;");
            break;
        case '>':
            encodedOut.append("&gt;");
            break;
        default:
            encodedOut.push_back(character);
            break;
        }
    }
}

inline void labelCachedElement(Rml::Element& target, std::string_view text, std::string& lastRawTextCache,
                               bool& hasCachedRawText, std::string& encodedBuffer) {
    if (hasCachedRawText && lastRawTextCache == text) {
        return;
    }
    encodeRmlTextIntoBuffer(text, encodedBuffer);
    lastRawTextCache.assign(text);
    hasCachedRawText = true;
    target.SetAttribute("last-raw-text", lastRawTextCache);
    target.SetAttribute("last-content", encodedBuffer);
    target.SetInnerRML(encodedBuffer);
}

// RmlUi reparses and recreates the subtree on every SetInnerRML, including unchanged text.
inline void markup(Rml::ElementDocument& document, const std::string& identifier, const std::string& content) {
    auto& target = element(document, identifier);
    const auto* previous = target.GetAttribute("last-content");
    if (!previous || previous->GetReference<Rml::String>() != content) {
        target.RemoveAttribute("last-raw-text");
        target.SetAttribute("last-content", content);
        target.SetInnerRML(content);
    }
}

inline void label(Rml::ElementDocument& document, const std::string& identifier, const std::string& text) {
    auto& target = element(document, identifier);
    const auto* previousRawText = target.GetAttribute("last-raw-text");
    if (previousRawText != nullptr && previousRawText->GetReference<Rml::String>() == text) {
        return;
    }
    const Rml::String encoded = Rml::StringUtilities::EncodeRml(text);
    target.SetAttribute("last-raw-text", text);
    const auto* previousContent = target.GetAttribute("last-content");
    if (!previousContent || previousContent->GetReference<Rml::String>() != encoded) {
        target.SetAttribute("last-content", encoded);
        target.SetInnerRML(encoded);
    }
}
} // namespace derivean::application::ui
