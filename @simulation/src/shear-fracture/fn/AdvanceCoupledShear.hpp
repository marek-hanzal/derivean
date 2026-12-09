#pragma once

#include "shear-fracture/schema/CoupledShearReading.hpp"

#include <optional>

namespace derivean::simulation::shearFracture {

// Both equal-area bands and their shared support use the same stiffness per unit of their respective areas.
// A missing fracture age permits relaxation of existing fractures only.
[[nodiscard]] CoupledShearReading advanceCoupledShear(CoupledShearReading previous,
    double imposedOffsetMeters, double stiffnessPascalsPerMeter, const std::array<double, 2>& frictionLimitsPascals,
    double separationWorkJoulesPerSquareMeter, std::optional<double> fractureAgeSeconds) noexcept;

[[nodiscard]] CoupledShearReading unloadCoupledShear(CoupledShearReading previous) noexcept;

} // namespace derivean::simulation::shearFracture
