#pragma once
#include "Layout.hpp"
#include "Probe.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "section/fn/ThermalColor.hpp"
#include <SDL3/SDL_surface.h>

namespace derivean::application::test::seededPlanet {
struct Panel {
    world::MatterView matter;
    simulation::thermal::ThermodynamicView states;
    render::ThermalProjection projection;
    world::SectionReading section;
    std::array<Probe, sites.size()> probes;
};

using Comparison = std::array<Panel, 1 + seeds.size()>;
using State = simulation::thermodynamics::ThermodynamicState;

[[nodiscard]] Panel inspect(world::MatterView matter, std::vector<State> material);
[[nodiscard]] const State& state(const Panel& panel, std::uint32_t point);
[[nodiscard]] std::array<double, fieldColumns.size()> values(const Panel& panel, const Panel& control,
                                                             std::uint32_t point);
void verifyComparison(const Comparison& panels);
[[nodiscard]] std::string comparisonLabels(const Comparison& panels);
void checkPixels(SDL_Surface* pixels, const Comparison& panels);
} // namespace derivean::application::test::seededPlanet
