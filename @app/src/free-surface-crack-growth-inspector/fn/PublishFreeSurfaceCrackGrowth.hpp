#pragma once

#include "free-surface-bending/schema/FreeSurfaceBendingTrial.hpp"

namespace Rml {
class ElementDocument;
}

namespace derivean::application::ui {

void publishFreeSurfaceCrackGrowth(Rml::ElementDocument& document, const FreeSurfaceBendingTrial& trial);

} // namespace derivean::application::ui
