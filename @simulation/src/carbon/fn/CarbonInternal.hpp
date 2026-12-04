#pragma once

#include "carbon/fn/CarbonChemistry.hpp"
#include "chemistry/constant/MolarMass.hpp"
#include "geometry/constant/Sphere.hpp"
#include "physics/constant/Earth.hpp"

#include <numbers>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::carbon {

inline constexpr double CarbonPlanetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
inline constexpr double CarbonPaPerBar = 1e5;
inline constexpr double CarbonMolPerBar = CarbonPaPerBar * CarbonPlanetArea / (physics::Gravity * chemistry::CarbonDioxideMolarKg);
inline constexpr double CarbonToColumnMass = chemistry::CarbonDioxideMolarKg / CarbonPlanetArea;

void addAtmosphericCarbon(planet::Planet& planet, double moles);
void stepUreyDecarbonation(planet::Planet& planet, double dtYears);
double calciteExtent(const OceanCarbonEquilibrium& ocean, CarbonSolution initial,
                     double mobile, double calcium, double calcite);

} // namespace derivean::carbon
