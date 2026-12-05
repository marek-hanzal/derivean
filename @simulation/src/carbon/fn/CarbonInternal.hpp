#pragma once

#include "carbon/fn/CarbonChemistry.hpp"
#include "carbon/type/CarbonContext.hpp"
#include "chemistry/constant/MolarMass.hpp"
#include "geometry/constant/Sphere.hpp"
#include "physics/constant/Earth.hpp"

#include <numbers>

namespace derivean::carbon {

inline constexpr double CarbonPlanetArea = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
inline constexpr double CarbonPaPerBar = 1e5;
inline constexpr double CarbonMolPerBar = CarbonPaPerBar * CarbonPlanetArea / (physics::Gravity * chemistry::CarbonDioxideMolarKg);
inline constexpr double CarbonToColumnMass = chemistry::CarbonDioxideMolarKg / CarbonPlanetArea;

void addAtmosphericCarbon(CarbonContext& ctx, double moles);
void stepUreyDecarbonation(CarbonContext& ctx, double dtYears);
double calciteExtent(const OceanCarbonEquilibrium& ocean, CarbonSolution initial,
                     double mobile, double calcium, double calcite,
                     double closedOceanDissMol = -1.0, double lidOpen = 1.0);
struct CarbonWeatheringCache;
void commitReactiveSeafloorCellStocks(CarbonContext& ctx, const CarbonWeatheringCache& cache,
                                      std::span<const double> marineStocks);

} // namespace derivean::carbon
