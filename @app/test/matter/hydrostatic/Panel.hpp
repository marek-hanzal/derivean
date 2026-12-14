#pragma once
#include "Observation.hpp"
#include "hydrostatic/schema/Initialization.hpp"
#include "section/schema/ThermalProjection.hpp"
#include <SDL3/SDL_surface.h>
#include <array>

namespace derivean::application::test::hydrostatic {
// Integer steps join pixel centers in the XY cut. S01 uses the corresponding unit directions.
inline constexpr std::array directions{std::pair{1, 0}, std::pair{2, 1}, std::pair{1, 1}, std::pair{0, 1}};
inline constexpr int framingRadiusPixels = 124;
inline constexpr int outsidePixels = 184;

struct Panel {
    render::ThermalProjection projection;
    world::MatterView matter;
    double massKilograms;
    double radialRadiusMeters;
    double volumeRadiusMeters;
    std::array<double, directions.size()> surfaceMeters;
    std::array<Observation, 5> observations;
};

[[nodiscard]] double framingRadiusMeters(const engine::hydrostatic::Initialization& body);
[[nodiscard]] Panel inspectBody(engine::hydrostatic::Initialization&& body, double metersPerPixel);
[[nodiscard]] std::string panelLabels(const std::array<Panel, 2>& panels, double metersPerPixel);
void checkPixels(SDL_Surface* pixels, const Panel& panel, std::size_t index, double metersPerPixel,
                 double arrowScaleSecondsSquared);
} // namespace derivean::application::test::hydrostatic
