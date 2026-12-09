#pragma once

#include <cstddef>
#include <span>

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

void publishStripProfile(Rml::ElementDocument& document, const char* profileIdentifier,
    std::span<const double> samples, double halfScale, std::size_t edgePaddingCells = 0);

} // namespace derivean::application::ui
