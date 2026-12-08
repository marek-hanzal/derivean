#pragma once

#include <RmlUi/Core/ElementDocument.h>

namespace derivean::application::ui {

inline void setDocumentElementActive(Rml::ElementDocument& document, const char* elementIdentifier, bool isActive) {
    if (Rml::Element* element = document.GetElementById(elementIdentifier)) {
        element->SetClass("is-active", isActive);
    }
}

} // namespace derivean::application::ui
