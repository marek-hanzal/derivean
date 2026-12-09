#pragma once

#include "free-surface-thermal-onset/schema/FreeSurfaceThermalOnsetHistory.hpp"
#include "thermoelastic-restraint/schema/ThermoelasticSection.hpp"

#include <span>

namespace derivean::application::freeSurfaceThermalOnset {

// Observe each accepted cooling step until both independent strength cases have reached onset.
void observeFreeSurfaceThermalOnset(FreeSurfaceThermalOnsetHistory& history,
    std::span<const simulation::thermoelasticRestraint::ThermoelasticSection> sections, double elapsedSeconds);

} // namespace derivean::application::freeSurfaceThermalOnset
