#pragma once

#include "free-surface-thermal-load-transfer/schema/FreeSurfaceThermalLoadTransfer.hpp"

#include <optional>

namespace Rml { class ElementDocument; }

namespace derivean::application::ui {

void publishFreeSurfaceCrackFeed(Rml::ElementDocument& document,
    const std::optional<freeSurfaceThermalLoadTransfer::FreeSurfaceThermalLoadTransfer>& captured,
    double elapsedSeconds);

} // namespace derivean::application::ui
