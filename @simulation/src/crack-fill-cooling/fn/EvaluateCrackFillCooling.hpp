#pragma once

#include "conductive-layer-column/schema/ConductiveColumnProperties.hpp"
#include "crack-fill-cooling/schema/CrackFillCooling.hpp"
#include "crack-fill-cooling/schema/CrackFillFace.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::crackFillCooling {

[[nodiscard]] double crackFillCapacityKilograms(
    std::span<const CrackFillFace> faces, double apertureMeters, double densityKilogramsPerCubicMeter) noexcept;

// Place a finite feed at the liquidus across a fixed aperture, then conduct into isothermal walls.
[[nodiscard]] std::optional<CrackFillCooling> evaluateCrackFillCooling(
    std::span<const CrackFillFace> faces, double apertureMeters, double feedKilograms, double secondsAfterPlacement,
    const conductiveLayerColumn::ConductiveColumnProperties& properties);

} // namespace derivean::simulation::crackFillCooling
