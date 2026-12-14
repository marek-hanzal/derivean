#pragma once
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Elements/ElementFormControlInput.h>
#include <RmlUi/Core/StringUtilities.h>
#include <stdexcept>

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

inline void show(Rml::ElementDocument& document, const std::string& identifier, bool visible) {
    auto& target = element(document, identifier);
    if (visible) {
        target.RemoveProperty("display");
    } else {
        target.SetProperty("display", "none");
    }
}

// RmlUi reparses and recreates the subtree on every SetInnerRML, including unchanged text.
inline void markup(Rml::ElementDocument& document, const std::string& identifier, const std::string& content) {
    auto& target = element(document, identifier);
    const auto* previous = target.GetAttribute("last-content");
    if (!previous || previous->GetReference<Rml::String>() != content) {
        target.SetAttribute("last-content", content);
        target.SetInnerRML(content);
    }
}

inline void label(Rml::ElementDocument& document, const std::string& identifier, const std::string& text) {
    markup(document, identifier, Rml::StringUtilities::EncodeRml(text));
}
} // namespace derivean::application::ui
