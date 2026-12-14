#pragma once
#include "section/schema/ThermalLighting.hpp"
#include "section/schema/ThermalProjection.hpp"
#include "thermodynamic-graph/fn/ReadThermodynamics.hpp"
#include <SDL3/SDL_pixels.h>
#include <expected>
#include <span>
#include <string>

namespace derivean::render {
[[nodiscard]] std::expected<ThermalProjection, std::string> projectTemperatures(
    const simulation::thermal::ThermodynamicView& readings);

// Read the S04 column directly when it is already retained by the caller.
[[nodiscard]] std::expected<ThermalProjection, std::string> projectTemperatures(
    const std::shared_ptr<const world::MaterialFields>& fields,
    std::span<const simulation::thermodynamics::ThermodynamicState> states);

// Check lighting and directions independently of the presence of radiating matter.
[[nodiscard]] std::expected<double, std::string> thermalIncidenceCosine(const ThermalLighting& lighting,
                                                                        world::Vector3Double outward);

// The same output encoding is used for opaque surfaces and for cuts into their interiors.
[[nodiscard]] std::expected<SDL_FColor, std::string> thermalColor(simulation::material::LinearRgbColor blackbody,
                                                                  const ThermalLighting& lighting,
                                                                  world::Vector3Double outward);
} // namespace derivean::render
