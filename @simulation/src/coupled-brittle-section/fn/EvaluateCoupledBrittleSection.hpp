#pragma once

#include "coupled-brittle-section/schema/CoupledBrittleReading.hpp"
#include "coupled-brittle-section/schema/CoupledBrittleSection.hpp"

namespace derivean::simulation::coupledBrittleSection {

[[nodiscard]] CoupledBrittleReading advanceCoupledBrittleSection(CoupledBrittleReading previous,
    CoupledBrittleSection section, const std::array<double, 2>& intactForcesNewtons, double ageSeconds) noexcept;

[[nodiscard]] CoupledBrittleReading sampleCoupledBrittleSection(CoupledBrittleReading history,
    CoupledBrittleSection section, const std::array<double, 2>& intactForcesNewtons) noexcept;

} // namespace derivean::simulation::coupledBrittleSection
