#pragma once

#include <span>

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

void publishStripProfile(Rml::ElementDocument& document, const char* profileIdentifier,
    std::span<const double> offsetsMeters, double halfScaleMeters);

} // namespace derivean::application::ui
