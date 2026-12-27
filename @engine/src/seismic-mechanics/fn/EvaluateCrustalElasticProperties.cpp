#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "planet-columns/fn/ColumnCrustProperties.hpp"

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "surface-relief/fn/SurfaceAccessibleMeltFraction.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::seismicMechanics {
namespace {

[[nodiscard]] glm::dvec3 normalizeDirectionOrDefault(const glm::dvec3& direction) noexcept {
    const double length = glm::length(direction);
    return (std::isfinite(length) && length > 1.0e-9) ? (direction / length) : glm::dvec3{0.0, 1.0, 0.0};
}

} // namespace

LocalCrustalElasticProperties computeElasticWaveSpeedsFromEquationOfState(
    double densityKilogramsPerCubicMeter, double bulkModulusPascals, double internalFrictionCoefficient,
    double cohesionPascals, double plasticDamage, double strainRateInvariantPerSecond,
    const glm::vec3& surfaceMatteAlbedoRgb, bool isLiquidPhase) noexcept {
    const bool treatAsLiquid = isLiquidPhase || (cohesionPascals <= 0.0 && internalFrictionCoefficient <= 0.0);
    if (treatAsLiquid) {
        const double safeDensity = std::clamp(densityKilogramsPerCubicMeter, 100.0, 20'000.0);
        const double safeBulkModulus = std::clamp(bulkModulusPascals, 1.0e6, 3.0e11);
        return LocalCrustalElasticProperties{
            .densityKilogramsPerCubicMeter = safeDensity,
            .bulkModulusPascals = safeBulkModulus,
            .shearModulusPascals = 0.0,
            .lameFirstParameterPascals = safeBulkModulus,
            .primaryWaveSpeedMetersPerSecond = std::sqrt(safeBulkModulus / safeDensity),
            .shearWaveSpeedMetersPerSecond = 0.0,
            .rayleighWaveSpeedMetersPerSecond = 0.0,
            .internalFrictionCoefficient = 0.0,
            .cohesionPascals = 0.0,
            .plasticDamage = 0.0,
            .strainRateInvariantPerSecond = std::max(strainRateInvariantPerSecond, 0.0),
            .surfaceMatteAlbedoRgb = surfaceMatteAlbedoRgb,
        };
    }

    const double safeDensity = std::clamp(densityKilogramsPerCubicMeter, 900.0, 9'000.0);
    const double safeBulkModulus = std::clamp(bulkModulusPascals, 1.0e8, 3.0e11);
    const double clampedDamage = std::clamp(plasticDamage, 0.0, 1.0);
    const double effectiveBulkModulus = std::max(safeBulkModulus * (1.0 - 0.08 * clampedDamage), 1.0e8);
    const double effectiveShearModulus =
        std::max(silicateShearToBulkModulusRatio * safeBulkModulus * (1.0 - 0.18 * clampedDamage), 1.0e8);
    const double lameFirst = std::max(effectiveBulkModulus - (2.0 / 3.0) * effectiveShearModulus, 0.0);
    const double effectivePoissonRatio =
        std::clamp(lameFirst / std::max(2.0 * (lameFirst + effectiveShearModulus), 1.0), 0.0, 0.499);
    const double primarySpeed = std::sqrt((lameFirst + 2.0 * effectiveShearModulus) / safeDensity);
    const double shearSpeed = std::sqrt(effectiveShearModulus / safeDensity);
    const double rayleighSpeed = ((0.862 + 1.14 * effectivePoissonRatio) / (1.0 + effectivePoissonRatio)) * shearSpeed;

    return LocalCrustalElasticProperties{
        .densityKilogramsPerCubicMeter = safeDensity,
        .bulkModulusPascals = effectiveBulkModulus,
        .shearModulusPascals = effectiveShearModulus,
        .lameFirstParameterPascals = lameFirst,
        .primaryWaveSpeedMetersPerSecond = primarySpeed,
        .shearWaveSpeedMetersPerSecond = shearSpeed,
        .rayleighWaveSpeedMetersPerSecond = rayleighSpeed,
        .internalFrictionCoefficient = std::clamp(internalFrictionCoefficient, 0.25, 1.10),
        .cohesionPascals = std::max(cohesionPascals, 1.0e5),
        .plasticDamage = clampedDamage,
        .strainRateInvariantPerSecond = std::max(strainRateInvariantPerSecond, 0.0),
        .surfaceMatteAlbedoRgb = surfaceMatteAlbedoRgb,
    };
}

LocalCrustalElasticProperties sampleCrustalElasticPropertiesForCell(const planetRun::Snapshot* snapshot,
                                                                    const surfaceExplorer::SurfaceRelief* relief,
                                                                    std::uint32_t surfaceCellIndex) noexcept {
    const auto& basalt = simulation::thermodynamics::basaltEquationOfState;
    const auto& felsic = simulation::thermodynamics::felsicEquationOfState;
    double density = basalt.referenceDensityKilogramsPerCubicMeter;
    double bulkModulus = basalt.referenceBulkModulusPascals;
    double friction = basalt.internalFrictionCoefficient;
    double cohesion = basalt.cohesionPascals;
    double damage = 0.0;
    double strainRate = 0.0;
    bool isLiquid = false;
    glm::vec3 albedo{static_cast<float>(basalt.matteAlbedoRed), static_cast<float>(basalt.matteAlbedoGreen),
                     static_cast<float>(basalt.matteAlbedoBlue)};

    if (const auto* columns = snapshot != nullptr ? snapshot->columns() : nullptr;
        columns != nullptr && surfaceCellIndex < columns->columnCount()) {
        const auto bulk = simulation::planetColumns::computeColumnCrustBulkProperties(*columns, surfaceCellIndex);
        const auto& iron = simulation::thermodynamics::ironEquationOfState;
        const double felsicSilicateFraction = bulk.felsicSilicateFraction;
        const double ironFraction = bulk.ironMassFraction;
        density = bulk.bulkDensityKilogramsPerCubicMeter;
        const double silicateBulkModulus = (1.0 - felsicSilicateFraction) * basalt.referenceBulkModulusPascals +
                                           felsicSilicateFraction * felsic.referenceBulkModulusPascals;
        bulkModulus = (1.0 - ironFraction) * silicateBulkModulus + ironFraction * iron.referenceBulkModulusPascals;
        const double silicateFriction = (1.0 - felsicSilicateFraction) * basalt.internalFrictionCoefficient +
                                        felsicSilicateFraction * felsic.internalFrictionCoefficient;
        friction = (1.0 - ironFraction) * silicateFriction + ironFraction * iron.internalFrictionCoefficient;
        const double silicateCohesion =
            (1.0 - felsicSilicateFraction) * basalt.cohesionPascals + felsicSilicateFraction * felsic.cohesionPascals;
        cohesion = (1.0 - ironFraction) * silicateCohesion + ironFraction * iron.cohesionPascals;
        damage = std::clamp(columns->brittleDamage[surfaceCellIndex], 0.0, 1.0);
        strainRate = std::max(0.0, columns->strainRatePerSecond[surfaceCellIndex]);
        isLiquid = surfaceExplorer::readColumnEffectiveSurfaceLiquidFraction(*columns, surfaceCellIndex) >
                   simulation::planetColumns::crustMeltPercolationThreshold;
    }
    if (relief != nullptr && relief->planetaryCells != nullptr &&
        surfaceCellIndex < relief->planetaryCells->cellMatteAlbedoRgb.size()) {
        albedo = relief->planetaryCells->cellMatteAlbedoRgb[surfaceCellIndex];
    }

    return computeElasticWaveSpeedsFromEquationOfState(density, bulkModulus, friction, cohesion, damage, strainRate,
                                                       albedo, isLiquid);
}

LocalCrustalElasticProperties sampleLocalCrustalElasticProperties(const planetRun::Snapshot* snapshot,
                                                                  const surfaceExplorer::SurfaceRelief* relief,
                                                                  const glm::dvec3& unitDirection) noexcept {
    const glm::dvec3 normalized = normalizeDirectionOrDefault(unitDirection);
    const core::Vector3Double direction{normalized.x, normalized.y, normalized.z};
    if (const auto* grid = snapshot != nullptr ? snapshot->surfaceGrid() : nullptr;
        grid != nullptr && grid->totalCellCount > 0U) {
        return sampleCrustalElasticPropertiesForCell(snapshot, relief,
                                                     world::voronoiSphere::locateVoronoiCell(*grid, direction));
    }
    if (relief != nullptr && relief->planetaryCells != nullptr && relief->planetaryCells->grid != nullptr &&
        relief->planetaryCells->grid->totalCellCount > 0U) {
        return sampleCrustalElasticPropertiesForCell(
            snapshot, relief, world::voronoiSphere::locateVoronoiCell(*relief->planetaryCells->grid, direction));
    }
    return computeElasticWaveSpeedsFromEquationOfState(
        fallbackCrustDensityKilogramsPerCubicMeter, fallbackCrustBulkModulusPascals,
        fallbackCrustInternalFrictionCoefficient, fallbackCrustCohesionPascals, 0.0, 0.0, {0.14f, 0.125f, 0.105f},
        false);
}

} // namespace derivean::engine::seismicMechanics
