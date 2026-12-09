#pragma once

#include "free-surface-thermal-load-transfer/schema/FreeSurfaceThermalLoadTransfer.hpp"

#include <optional>

namespace Rml { class ElementDocument; }

namespace derivean::application::ui {

void publishFreeSurfaceCrackBridge(Rml::ElementDocument& document,
    const std::optional<freeSurfaceThermalLoadTransfer::FreeSurfaceThermalLoadTransfer>& captured);

} // namespace derivean::application::ui
