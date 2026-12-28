#pragma once

#include "column-impacts/schema/BolideAccretionPartition.hpp"
#include "column-impacts/schema/ColumnImpactStepSummary.hpp"
#include "column-impacts/schema/PromptImpactIronCorePartition.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::simulation::columnImpacts {

// Evaluates the resolution-invariant prompt core-segregation fraction [0, 1] of accreted dense metallic iron during a
// hypervelocity impact onto solid or partially molten crust (Rubie et al. 2003; Monteux et al. 2009; Dahl & Stevenson
// 2010; Golabek et al. 2009; Kendall & Melosh 2016; Marchi et al. 2018):
//   - Requires shock-melt pond mobilization (V_melt / V_Fe across [1, 5]) paired with through-lithosphere transient
//     cavity breach (d_tc / H_L across [0.5, 1.0]) or pre-existing target thermal softening (1 - competence).
//   - Smoothly approaches 1.0 as solidCrustCompetenceFactor -> 0.0 (matching molten-target segregation continuously)
//     while retaining >= 5% finely emulsified late-veneer ejecta on fully solid lithosphere impacts.
[[nodiscard]] double computePromptSolidImpactIronCoreSegregationFraction(
    const crustalImpacts::BolideImpactSurfaceResponse& response, double accretedIronMassKilograms) noexcept;

// Pure read-only conservative split of solid accreted projectile mass and incoming enthalpy between prompt core
// diapiric segregation and crustal retention so transactional catalog insertion remains atomic before mutation.
[[nodiscard]] PromptImpactIronCorePartition partitionPromptSolidImpactRefractoryAccretion(
    const crustalImpacts::BolideImpactSurfaceResponse& response, const BolideAccretionPartition& accretion) noexcept;

// Commits the prompt core-segregated metallic iron mass and 106-bit compensated incoming thermal enthalpy to
// PlanetCoreReservoir and records it on ColumnImpactStepSummary::accretedCoreMassKilograms.
void commitPromptImpactIronCoreSegregation(planetColumns::PlanetColumns& columns,
                                           const PromptImpactIronCorePartition& partition,
                                           ColumnImpactStepSummary& summaryInOut) noexcept;

} // namespace derivean::simulation::columnImpacts
