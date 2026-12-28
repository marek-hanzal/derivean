#pragma once

#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/schema/ColumnImpactApplicationWorkspace.hpp"
#include "column-impacts/schema/ColumnImpactStepSummary.hpp"
#include "column-impacts/schema/ProjectileMaterialComposition.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>

namespace derivean::simulation::columnImpacts {

void refreshColumnThermalStateAfterImpact(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                          double crustShockHeatAddedJoules, double mantleShockHeatAddedJoules) noexcept;

[[nodiscard]] double computeCrustShockHeatShare(const planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                                double transientCraterDiameterMeters) noexcept;

void depositShockHeatConservativelyOnCell(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                          double shockThermalEnergyJoules,
                                          double transientCraterDiameterMeters) noexcept;

void depositAccretedProjectileMassOnCell(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                         const ProjectileMaterialComposition& projectileMaterial, double massKilograms,
                                         double incomingEnthalpyJoules);

// Performs exact polygon-quadrature volume- and enthalpy-conserving basin excavation and rim/ejecta redistribution on
// PlanetColumns. Returns false without modifying columns if quadrature yields zero resolvable negative/positive volume
// so the caller can fall back cleanly to analytical tracking in macroCraters with zero vanishing craters.
[[nodiscard]] bool excavateResolvedColumnImpactBasin(
    planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
    const crustalImpacts::ImpactCraterRecord& freshCrater, const crustalImpacts::BolideImpactSurfaceResponse& response,
    const ProjectileMaterialComposition& projectileMaterial, double solidAccretedMassKilograms,
    double solidIncomingEnthalpyJoules, double surfaceGravityMetersPerSecondSquared,
    double characteristicCellSpacingMeters, ColumnImpactApplicationWorkspace& workspace,
    ColumnImpactStepSummary& summaryInOut, double& meltWeightSumOut, double& accretionWeightSumOut);

// Overprints pre-existing explicit macro craters and mesoscale crater fluence/history across a newly excavated
// resolved basin: excavated bowl cells reset their surface generation and obliterate interior macro craters, while
// rim and continuous ejecta blanket cells bury and attenuate prior craters proportionally to ejecta thickness vs depth.
void overprintPriorCratersUnderResolvedBasin(planetColumns::PlanetColumns& columns,
                                             const crustalImpacts::ImpactCraterRecord& freshCrater,
                                             double surfaceGravityMetersPerSecondSquared,
                                             ColumnImpactApplicationWorkspace& workspace,
                                             bool compactObliteratedMacroCraters);

// Distributes shock, seismic, and ejecta fallback thermal energy conservatively in ONE combined pass per affected
// column across the resolved crater interior melt sheet and proximal continuous ejecta footprint, guaranteeing
// continuous thermal-skin transitions across the D = 2h resolved-vs-sub-resolution boundary.
void depositResolvedBasinCombinedThermalEnergy(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                               const crustalImpacts::BolideImpactSurfaceResponse& response,
                                               double shockThermalEnergyJoules, double fallbackThermalEnergyJoules,
                                               const ColumnImpactApplicationWorkspace& workspace, double meltWeightSum,
                                               double accretionWeightSum);

// Distributes shock thermal energy conservatively across the resolved crater interior melt sheet.
void depositResolvedBasinShockHeat(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                   const crustalImpacts::BolideImpactSurfaceResponse& response,
                                   double shockThermalEnergyJoules, const ColumnImpactApplicationWorkspace& workspace,
                                   double meltWeightSum) noexcept;

// Distributes thermalized seismic and non-escaping ejecta fallback kinetic energy conservatively across the resolved
// basin bowl and proximal continuous ejecta footprint (matching melt-sheet exact remainder closure).
void depositResolvedBasinFallbackHeat(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                      const crustalImpacts::BolideImpactSurfaceResponse& response,
                                      double fallbackThermalEnergyJoules,
                                      const ColumnImpactApplicationWorkspace& workspace,
                                      double accretionWeightSum) noexcept;

} // namespace derivean::simulation::columnImpacts
