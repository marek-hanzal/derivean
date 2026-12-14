#pragma once
#include "hydrostatic/schema/Initialization.hpp"
#include "thermodynamic-graph/fn/ReadThermodynamics.hpp"
#include <SDL3/SDL_surface.h>
#include <array>

namespace derivean::application::test::hydrostatic {
inline constexpr int framingRadiusPixels = 124;

[[nodiscard]] double commonMetersPerPixel(const engine::hydrostatic::Initialization& first,
                                          const engine::hydrostatic::Initialization& second);
[[nodiscard]] double volumeRadiusMeters(const engine::hydrostatic::Initialization& body);
[[nodiscard]] double findExitMeters(const world::MatterView& matter, world::Vector3Double insideMeters,
                                    world::Vector3Double ray, double outsideMeters);
[[nodiscard]] double findBoundaryMeters(const world::MatterView& matter, std::pair<int, int> step,
                                        double outsideMeters);
[[nodiscard]] simulation::thermal::ThermodynamicView retainedStates(engine::hydrostatic::Initialization& body);

[[nodiscard]] std::array<int, 3> colorAt(SDL_Surface* pixels, int column, int row);
[[nodiscard]] double projectedLimit(const world::MaterialFields& fields, world::Vector3Double along,
                                    world::Vector3Double across);
void silhouette(SDL_Surface* pixels, int centerColumn, int centerRowPixels, std::pair<int, int> step,
                double expectedMeters, double metersPerPixel, const char* view);
} // namespace derivean::application::test::hydrostatic
