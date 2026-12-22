#pragma once

#include "column-atmosphere/fn/EvolveColumnAtmosphere.hpp"
#include "column-impacts/schema/BolideAccretionPartition.hpp"
#include "column-impacts/schema/ColumnImpactStepSummary.hpp"
#include "column-impacts/schema/GroundThermalizedEnergyPartition.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>

namespace derivean::simulation::columnImpacts::detail {

[[nodiscard]] BolideAccretionPartition computeBolideAccretionPartition(
    const planetColumns::PlanetColumns& columns, const crustalImpacts::PhysicalBolideImpactEvent& bolide,
    const crustalImpacts::BolideSpeciesCatalog& speciesCatalog,
    const crustalImpacts::BolideImpactSurfaceResponse& response) noexcept;

[[nodiscard]] GroundThermalizedEnergyPartition computeGroundThermalizedEnergyPartition(
    const crustalImpacts::BolideImpactSurfaceResponse& response, double grossGroundThermalizableEnergyJoules,
    const columnAtmosphere::ImpactAtmosphericErosionResult& erosion) noexcept;

[[nodiscard]] columnAtmosphere::ImpactAtmosphericErosionResult depositBolideVolatilesAndErodeAtmosphere(
    planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
    const crustalImpacts::PhysicalBolideImpactEvent& bolide,
    const crustalImpacts::BolideImpactSurfaceResponse& response, const BolideAccretionPartition& accretion,
    double escapeVelocityMetersPerSecond, double planetRadiusMeters, double grossGroundThermalizableEnergyJoules,
    double globalMeanSurfaceTemperatureKelvin, bool deferAtmosphereRadiativeRefresh,
    bool* atmosphereMutatedOut) noexcept;

void recordBolideLedgerSummary(const crustalImpacts::PhysicalBolideImpactEvent& bolide,
                               const crustalImpacts::BolideImpactSurfaceResponse& response,
                               const BolideAccretionPartition& accretion,
                               const columnAtmosphere::ImpactAtmosphericErosionResult& erosion,
                               const GroundThermalizedEnergyPartition& groundPartition, double planetRadiusMeters,
                               ColumnImpactStepSummary& summaryInOut) noexcept;

void depositRefractoryIntoMoltenColumn(planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
                                       const BolideAccretionPartition& accretion,
                                       ColumnImpactStepSummary& summaryInOut) noexcept;

} // namespace derivean::simulation::columnImpacts::detail
