#pragma once

#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/fn/ColumnImpactExcavation.hpp"
#include "column-impacts/schema/ColumnImpactApplicationWorkspace.hpp"
#include "column-impacts/schema/ColumnImpactStepSummary.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>
#include <expected>
#include <string>
#include <vector>

namespace derivean::simulation::columnImpacts {

[[nodiscard]] std::uint64_t computeDeterministicImpactFractureSeed(
    std::uint64_t bombardmentSeed, const crustalImpacts::PhysicalBolideImpactEvent& bolide) noexcept;

// Closes incoming, escaping-rock + escaping-atmosphere, and planetary recoil linear/angular momentum consistently with
// kinetic energy.
void accumulateBolideImpactMomentum(const crustalImpacts::PhysicalBolideImpactEvent& bolide,
                                    double escapedRockMassKilograms, double escapedRockKineticEnergyJoules,
                                    double escapedAtmosphereMassKilograms, double escapedAtmosphereKineticEnergyJoules,
                                    double escapedAtmosphereMomentumMagnitudeKilogramMetersPerSecond,
                                    double planetRadiusMeters, ColumnImpactStepSummary& summaryInOut) noexcept;

// Through-lithosphere spherical shock-wave plate cracking (Melosh 1989; O'Neill et al. 2017, 2020): gated strictly on
// uncapped basin diameter, full lithosphere penetration, and peak shock pressure.
void applyGiantImpactPlateCracking(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                   const crustalImpacts::PhysicalBolideImpactEvent& bolide,
                                   const crustalImpacts::BolideImpactSurfaceResponse& response,
                                   double characteristicCellSpacingMeters, ColumnImpactApplicationWorkspace& workspace,
                                   ColumnImpactStepSummary& summaryInOut);

// Resolves a single bolide impact against PlanetColumns: atmospheric airbursts & drag heating, Holsapple/Melosh
// crater scaling, full non-escaping kinetic-energy thermalization, volatile delivery and Shuvalov blowoff, exact
// linear/angular momentum closure, resolved-basin excavation with prior-crater overprinting, and plate cracking.
[[nodiscard]] std::expected<void, std::string> applyBolideImpactToColumns(
    planetColumns::PlanetColumns& columns, const crustalImpacts::PhysicalBolideImpactEvent& bolide,
    const crustalImpacts::BolideSpeciesCatalog& speciesCatalog, double escapeVelocityMetersPerSecond,
    double characteristicCellSpacingMeters, ColumnImpactApplicationWorkspace& workspace,
    ColumnImpactStepSummary& summaryInOut, std::vector<double>* newMacroCraterArrivalTimesOut = nullptr,
    double globalMeanSurfaceTemperatureKelvin = -1.0, bool deferAtmosphereRadiativeRefresh = false,
    bool* atmosphereMutatedOut = nullptr);

} // namespace derivean::simulation::columnImpacts
