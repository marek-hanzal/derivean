#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"

#include "matter/fn/ColumnGeometry.hpp"
#include "seismic-mechanics/constant/SeismicMechanicsConstants.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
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
    const glm::vec3& surfaceMatteAlbedoRgb) noexcept {
    const double safeDensity = std::clamp(densityKilogramsPerCubicMeter, 900.0, 9000.0);
    const double safeBulkModulus = std::clamp(bulkModulusPascals, 1.0e10, 3.0e11);
    const double shearModulus = silicateShearToBulkModulusRatio * safeBulkModulus;
    const double lameFirst = silicateLameToBulkModulusRatio * safeBulkModulus;
    const double damageWeakening = 1.0 - 0.18 * std::clamp(plasticDamage, 0.0, 1.0);
    const double effectiveShearModulus = std::max(shearModulus * damageWeakening, 1.0e9);
    const double primarySpeed = std::sqrt((lameFirst + 2.0 * effectiveShearModulus) / safeDensity);
    const double shearSpeed = std::sqrt(effectiveShearModulus / safeDensity);
    const double rayleighSpeed = rayleighToShearWaveSpeedRatio * shearSpeed;

    return LocalCrustalElasticProperties{
        .densityKilogramsPerCubicMeter = safeDensity,
        .bulkModulusPascals = safeBulkModulus,
        .shearModulusPascals = effectiveShearModulus,
        .lameFirstParameterPascals = lameFirst,
        .primaryWaveSpeedMetersPerSecond = primarySpeed,
        .shearWaveSpeedMetersPerSecond = shearSpeed,
        .rayleighWaveSpeedMetersPerSecond = rayleighSpeed,
        .internalFrictionCoefficient = std::clamp(internalFrictionCoefficient, 0.45, 1.10),
        .cohesionPascals = std::max(cohesionPascals, 1.0e5),
        .plasticDamage = std::clamp(plasticDamage, 0.0, 1.0),
        .strainRateInvariantPerSecond = std::max(strainRateInvariantPerSecond, 0.0),
        .surfaceMatteAlbedoRgb = surfaceMatteAlbedoRgb,
    };
}

LocalCrustalElasticProperties sampleCrustalElasticPropertiesForCell(const planetRun::Snapshot* snapshot,
                                                                    const surfaceExplorer::SurfaceRelief* relief,
                                                                    std::uint32_t surfaceCellIndex) noexcept {
    double density = fallbackCrustDensityKilogramsPerCubicMeter;
    double bulkModulus = fallbackCrustBulkModulusPascals;
    double friction = fallbackCrustInternalFrictionCoefficient;
    double cohesion = fallbackCrustCohesionPascals;
    double damage = 0.0;
    double strainRate = 0.0;
    glm::vec3 albedo{0.14f, 0.125f, 0.105f};

    const auto laws = simulation::thermodynamics::defaultComponentLaws();
    const auto* planetary =
        (relief != nullptr && relief->planetaryCells != nullptr) ? relief->planetaryCells.get() : nullptr;
    if (planetary != nullptr && planetary->grid != nullptr && surfaceCellIndex < planetary->grid->totalCellCount) {
        if (surfaceCellIndex < planetary->cellPlasticDamages.size()) {
            damage = std::max(0.0, static_cast<double>(planetary->cellPlasticDamages[surfaceCellIndex]));
        }
        if (surfaceCellIndex < planetary->cellMatteAlbedoRgb.size()) {
            albedo = planetary->cellMatteAlbedoRgb[surfaceCellIndex];
        }
        if (planetary->crustalSurface != nullptr) {
            const auto& crustal = *planetary->crustalSurface;
            if (surfaceCellIndex < crustal.strainRateInvariantPerSecond.size()) {
                strainRate = std::max(0.0, static_cast<double>(crustal.strainRateInvariantPerSecond[surfaceCellIndex]));
            }
            const auto& upperKeys = crustal.layerPrimarySpeciesKeys[simulation::crustalSurface::upperCrustLayerIndex];
            const auto& capKeys = crustal.layerPrimarySpeciesKeys[simulation::crustalSurface::surfaceCapLayerIndex];
            const std::uint8_t speciesKey =
                (surfaceCellIndex < capKeys.size() && capKeys[surfaceCellIndex] != 0U)
                    ? capKeys[surfaceCellIndex]
                    : ((surfaceCellIndex < upperKeys.size()) ? upperKeys[surfaceCellIndex] : 0U);
            if (speciesKey != 0U) {
                if (const auto* equation = simulation::thermodynamics::findMaterialEquationOfState(laws, speciesKey);
                    equation != nullptr && equation->referenceDensityKilogramsPerCubicMeter > 0.0) {
                    density = equation->referenceDensityKilogramsPerCubicMeter;
                    if (equation->referenceBulkModulusPascals > 0.0) {
                        bulkModulus = equation->referenceBulkModulusPascals;
                    }
                    if (equation->internalFrictionCoefficient > 0.0) {
                        friction = equation->internalFrictionCoefficient;
                    }
                    if (equation->cohesionPascals > 0.0) {
                        cohesion = equation->cohesionPascals;
                    }
                }
            }
        }
        return computeElasticWaveSpeedsFromEquationOfState(density, bulkModulus, friction, cohesion, damage, strainRate,
                                                           albedo);
    }

    if (snapshot != nullptr && snapshot->sample && snapshot->sample->matter && snapshot->sample->matter->grid &&
        snapshot->sample->matter->fields && surfaceCellIndex < snapshot->sample->matter->grid->totalCellCount) {
        const auto& matter = *snapshot->sample->matter;
        const std::uint32_t topCell = world::surfaceCellIndex(surfaceCellIndex, matter.fields->radialLayerCount);
        if (topCell < snapshot->material.size() && snapshot->material[topCell].densityKilogramsPerCubicMeter > 0.0) {
            density = snapshot->material[topCell].densityKilogramsPerCubicMeter;
        }
    }
    return computeElasticWaveSpeedsFromEquationOfState(density, bulkModulus, friction, cohesion, damage, strainRate,
                                                       albedo);
}

LocalCrustalElasticProperties sampleLocalCrustalElasticProperties(const planetRun::Snapshot* snapshot,
                                                                  const surfaceExplorer::SurfaceRelief* relief,
                                                                  const glm::dvec3& unitDirection) noexcept {
    const glm::dvec3 normalized = normalizeDirectionOrDefault(unitDirection);
    const core::Vector3Double directionCore{normalized.x, normalized.y, normalized.z};
    const auto* planetary =
        (relief != nullptr && relief->planetaryCells != nullptr) ? relief->planetaryCells.get() : nullptr;
    if (planetary != nullptr && planetary->grid != nullptr && planetary->grid->totalCellCount > 0U) {
        const std::uint32_t cellIndex = world::voronoiSphere::locateVoronoiCell(*planetary->grid, directionCore);
        return sampleCrustalElasticPropertiesForCell(snapshot, relief, cellIndex);
    }
    if (snapshot != nullptr && snapshot->sample && snapshot->sample->matter && snapshot->sample->matter->grid &&
        snapshot->sample->matter->fields && snapshot->sample->matter->grid->totalCellCount > 0U) {
        const std::uint32_t columnIndex =
            world::voronoiSphere::locateVoronoiCell(*snapshot->sample->matter->grid, directionCore);
        return sampleCrustalElasticPropertiesForCell(snapshot, relief, columnIndex);
    }
    return computeElasticWaveSpeedsFromEquationOfState(
        fallbackCrustDensityKilogramsPerCubicMeter, fallbackCrustBulkModulusPascals,
        fallbackCrustInternalFrictionCoefficient, fallbackCrustCohesionPascals, 0.0, 0.0, {0.14f, 0.125f, 0.105f});
}

} // namespace derivean::engine::seismicMechanics
