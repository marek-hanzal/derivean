#pragma once

#include "ui/binding/fn/SetDocumentElementText.hpp"

#include <cstdio>

namespace derivean::application::ui {

inline void setDocumentElementNumber(Rml::ElementDocument& document, const char* identifier, const char* format,
                                     double value) {
    char text[64];
    std::snprintf(text, sizeof(text), format, value);
    setDocumentElementText(document, identifier, text);
}

} // namespace derivean::application::ui
