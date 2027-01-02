#pragma once
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/ElementText.h>
#include <RmlUi/Core/Elements/ElementFormControlInput.h>
#include <RmlUi/Core/ID.h>
#include <RmlUi/Core/Property.h>
#include <RmlUi/Core/StringUtilities.h>
#include <RmlUi/Core/StyleTypes.h>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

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

inline void setElementPlainText(Rml::Element& target, const std::string& rawText) {
    if (target.GetNumChildren() == 1) {
        if (auto* textChild = rmlui_dynamic_cast<Rml::ElementText*>(target.GetFirstChild()); textChild != nullptr) {
            if (textChild->GetText() != rawText) {
                textChild->SetText(rawText);
            }
            return;
        }
    }
    if (target.GetNumChildren() > 0) {
        target.SetInnerRML("");
    }
    target.RemoveAttribute("last-content");
    target.RemoveAttribute("last-raw-text");
    if (rawText.empty()) {
        return;
    }
    if (Rml::ElementDocument* ownerDocument = target.GetOwnerDocument(); ownerDocument != nullptr) {
        if (Rml::ElementPtr textNode = ownerDocument->CreateTextNode(rawText); textNode != nullptr) {
            target.AppendChild(std::move(textNode));
            return;
        }
    }
    target.SetInnerRML(Rml::StringUtilities::EncodeRml(rawText));
}

inline void labelCachedElement(Rml::Element& target, std::string_view text, std::string& lastRawTextCache,
                               bool& hasCachedRawText) {
    if (hasCachedRawText && lastRawTextCache == text) {
        return;
    }
    lastRawTextCache.assign(text);
    hasCachedRawText = true;
    setElementPlainText(target, lastRawTextCache);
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
    if (target.GetNumChildren() == 1) {
        if (auto* textChild = rmlui_dynamic_cast<Rml::ElementText*>(target.GetFirstChild()); textChild != nullptr) {
            if (textChild->GetText() != text) {
                textChild->SetText(text);
            }
            return;
        }
    }
    if (target.GetNumChildren() == 0 && text.empty()) {
        return;
    }
    setElementPlainText(target, text);
}
} // namespace derivean::application::ui
