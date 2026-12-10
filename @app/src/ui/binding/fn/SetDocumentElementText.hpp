#pragma once

#include <RmlUi/Core/ElementDocument.h>

namespace derivean::application::ui {

inline void setDocumentElementText(Rml::ElementDocument& document, const char* elementIdentifier,
                                   const char* textValue) {
    if (Rml::Element* element = document.GetElementById(elementIdentifier)) {
        element->SetInnerRML(textValue);
    }
}

} // namespace derivean::application::ui
