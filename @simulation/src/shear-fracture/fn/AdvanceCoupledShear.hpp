#pragma once

#include "shear-fracture/schema/CoupledShearReading.hpp"

namespace derivean::simulation::shearFracture {

// The support and each contact use the same stiffness per unit of solid area.
// With no fracture age, only existing fractures can slip.
[[nodiscard]] CoupledShearReading advanceCoupledShear(CoupledShearReading previous,
    const std::array<ShearContactLoading, maximumCoupledShearContacts>& loading, double stiffnessPascalsPerMeter,
    double separationWorkJoulesPerSquareMeter, std::optional<double> fractureAgeSeconds,
    bool holdPrimaryContact = false) noexcept;

} // namespace derivean::simulation::shearFracture
