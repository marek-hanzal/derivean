#pragma once

#include "astronomy/schema/PlanetaryOrbitConfiguration.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <string>
#include <vector>

namespace derivean::simulation::radialMechanics {

// Evaluates the degree-2 lunar + solar tidal radial acceleration coefficient alpha_tide(column) in s^-2
// (positive outward at sub-lunar/anti-lunar points in Day Time, and positive outward at the equator in
// rotation-averaged Deep Time). Outward radial tidal acceleration at radius r is alpha_tide * r.
// Follows Love (1909) and Murray & Dermott (1999), Chapter 4.
[[nodiscard]] std::expected<std::vector<double>, std::string> computeColumnTidalRadialCoefficients(
    const world::MaterialFields& fields, const time::PhysicalInterval& interval,
    const astronomy::PlanetaryOrbitConfiguration& orbitConfiguration);

} // namespace derivean::simulation::radialMechanics
