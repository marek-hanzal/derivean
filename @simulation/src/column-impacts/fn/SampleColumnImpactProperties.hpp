#pragma once

#include "column-impacts/constant/ColumnImpactConstants.hpp"
#include "column-impacts/schema/ColumnImpactSurfaceResurfacing.hpp"
#include "column-impacts/schema/ProjectileMaterialComposition.hpp"
#include "crustal-impacts/fn/BolideImpactPhysics.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnImpacts {

// Resolves continuous projectile constituent mass fractions and specific heat directly from BolideSpeciesCatalog EOS
// (safe even on single-species catalogs where metallicIronSpeciesKey aliases silicateChondriticSpeciesKey).
[[nodiscard]] ProjectileMaterialComposition resolveProjectileMaterialComposition(
    const crustalImpacts::BolideSpeciesCatalog& speciesCatalog, std::uint8_t projectileSpeciesKey) noexcept;

[[nodiscard]] double computeColumnSolidCrustCompetence(const planetColumns::PlanetColumns& columns,
                                                       std::uint32_t cellIndex) noexcept;

// Resolves hydrostatic surface air density [kg/m^3] and isothermal scale height [m] from authoritative PlanetColumns
// atmosphere state (exact 0.0 in vacuum when enableAtmosphere == false or surfacePressurePascals <= 0).
void resolveColumnAtmosphericEntryProfile(const planetColumns::PlanetColumns& columns, double fallbackTemperatureKelvin,
                                          double& surfaceAirDensityKilogramsPerCubicMeterOut,
                                          double& scaleHeightMetersOut) noexcept;

// Single authoritative target sampler shared across Deep-Time planetary bombardment and Day-Time live forecasting.
[[nodiscard]] crustalImpacts::LocalImpactTargetProperties sampleColumnImpactTargetProperties(
    const planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
    double escapeVelocityMetersPerSecond) noexcept;

[[nodiscard]] double readPriorDegradationOpticalDepth(const crustalImpacts::CellImpactHistoryTrack& track,
                                                      float degradationScalar) noexcept;

// Evaluates Solomon, Comer & Head (1982) viscoelastic relaxation rate 1 / tau_visc [s^-1] shared by macro craters and
// large mesoscale bands (Band 0 & Band 1). Uses a two-segment conductive crustal/Moho geotherm consistent with column
// crust & mantle temperatures and composition-aware ShearViscosity.cpp rheology (explicit felsic + iron fractions).
[[nodiscard]] double computeColumnCraterViscousRelaxationRatePerSecond(const planetColumns::PlanetColumns& columns,
                                                                       std::uint32_t cellIndex,
                                                                       double craterDiameterMeters,
                                                                       double gravityMetersPerSecondSquared) noexcept;

// Characteristic crater denudation relief scale [m] for semigroup-invariant fluvial/glacial/coastal rim degradation
// exp(-erodedRockDepthMeters / H) (Craddock & Howard 2002; Howard 2007).
[[nodiscard]] inline double computeCraterDenudationReliefScaleMeters(double rimHeightMeters,
                                                                     double excavationDepthMeters) noexcept {
    const double characteristicReliefMeters =
        craterDenudationRimHeightWeight * (std::max(rimHeightMeters, 0.0) + craterDenudationExcavationDepthFraction *
                                                                                std::max(excavationDepthMeters, 0.0));
    return std::max(minimumCraterDenudationReliefScaleMeters, characteristicReliefMeters);
}

// Resolves per-column aeolian crater abrasion exposure in [0, 1] from the cycle-free field exported by column-aeolian
// (covering water, sea ice, terrestrial snow/glaciers, and Raupach-Okin vegetation sheltering), falling back cleanly
// to subaerial waterMassKilograms <= 0 gating in standalone impact-catalog calls where the exposure span is empty.
[[nodiscard]] inline double resolveColumnAeolianCraterExposure(const planetColumns::PlanetColumns& columns,
                                                               const ColumnImpactSurfaceResurfacing& surfaceResurfacing,
                                                               std::uint32_t cellIndex) noexcept {
    if (cellIndex < surfaceResurfacing.cellStepAeolianCraterExposure.size()) {
        const double providedExposure =
            static_cast<double>(surfaceResurfacing.cellStepAeolianCraterExposure[cellIndex]);
        return std::isfinite(providedExposure) ? std::clamp(providedExposure, 0.0, 1.0) : 0.0;
    }
    if (cellIndex < columns.waterMassKilograms.size() && columns.waterMassKilograms[cellIndex] > 0.0) {
        return 0.0;
    }
    return 1.0;
}

} // namespace derivean::simulation::columnImpacts
