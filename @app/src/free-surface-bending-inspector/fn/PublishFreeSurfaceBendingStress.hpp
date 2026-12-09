#pragma once

#include <span>

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

void publishFreeSurfaceBendingStress(Rml::ElementDocument& document, std::span<const double> upperStressPascals,
    double cellLengthMeters);

} // namespace derivean::application::ui
