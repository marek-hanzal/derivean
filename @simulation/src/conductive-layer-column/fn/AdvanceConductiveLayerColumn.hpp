#pragma once

#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "conductive-layer-column/schema/ConductiveLayer.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::conductiveLayerColumn {

// Layers run from the radiating surface to the insulated floor. The input span is a private
// candidate step and may be partially updated on failure. The result is emitted energy.
[[nodiscard]] std::optional<double> advanceConductiveLayerColumn(
    std::span<ConductiveLayer> layers, const ConductiveColumnProperties& properties, double stepSeconds) noexcept;

} // namespace derivean::simulation::conductiveLayerColumn
