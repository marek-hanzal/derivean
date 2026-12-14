#pragma once
#include "Probe.hpp"
#include "initial-planet/schema/Initialization.hpp"
#include "section/schema/ThermalProjection.hpp"
#include <SDL3/SDL_surface.h>
#include <array>
#include <optional>

namespace derivean::application::test::initialPlanet {
struct Panel {
    world::MatterView matter;
    render::ThermalProjection projection;
    engine::initialPlanet::Balance balance;
    double potentialTemperatureKelvin;
    double volumeRadiusMeters;
    std::array<Probe, 4> probes;
};

[[nodiscard]] Panel inspect(engine::initialPlanet::Initialization&& result, double metersPerPixel);
[[nodiscard]] std::string labelsForPair(const std::array<Panel, 2>& panels, double metersPerPixel,
                                        std::optional<double> originalMassFactor);
void checkPixels(SDL_Surface* pixels, const std::array<Panel, 2>& panels, double metersPerPixel);
} // namespace derivean::application::test::initialPlanet
