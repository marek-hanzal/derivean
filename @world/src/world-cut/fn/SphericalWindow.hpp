#pragma once

#include "world-contact/fn/Window.hpp"

namespace derivean::world::intersection {

std::optional<bool> uniformSide(const CarriedCut& cut, const MetricCube& cube);

double clippedMeasure(const ContactWindow& window, const MetricCube& cube, const CutPlane* wall);

[[nodiscard]] std::optional<RadialCut> projection(const CarriedCut& cut, double edgeMeters);

} // namespace derivean::world::intersection
