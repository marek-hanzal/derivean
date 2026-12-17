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

[[nodiscard]] bool isLiquidLayerAtSurface(const simulation::thermodynamics::MaterialEquationOfState& equation,
                                          double surfaceTemperatureKelvin) noexcept {
    if (equation.cohesionPascals <= 0.0 && equation.internalFrictionCoefficient <= 0.0) {
        return true;
    }
    const double solidusKelvin = simulation::thermodynamics::solidusTemperatureKelvin(equation, 0.0);
    return solidusKelvin > 0.0 && surfaceTemperatureKelvin > solidusKelvin &&
           equation.referenceBulkModulusPascals < 1.0e10;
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
        const double primarySpeed = std::sqrt(safeBulkModulus / safeDensity);
        return LocalCrustalElasticProperties{
            .densityKilogramsPerCubicMeter = safeDensity,
            .bulkModulusPascals = safeBulkModulus,
            .shearModulusPascals = 0.0,
            .lameFirstParameterPascals = safeBulkModulus,
            .primaryWaveSpeedMetersPerSecond = primarySpeed,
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
    const double shearModulus = silicateShearToBulkModulusRatio * safeBulkModulus;
    const double damageWeakening = 1.0 - 0.18 * clampedDamage;
    const double effectiveShearModulus = std::max(shearModulus * damageWeakening, 1.0e8);
    const double lameFirst = std::max(effectiveBulkModulus - (2.0 / 3.0) * effectiveShearModulus, 0.0);
    const double effectivePoissonRatio =
        std::clamp(lameFirst / std::max(2.0 * (lameFirst + effectiveShearModulus), 1.0), 0.0, 0.499);
    const double primarySpeed = std::sqrt((lameFirst + 2.0 * effectiveShearModulus) / safeDensity);
    const double shearSpeed = std::sqrt(effectiveShearModulus / safeDensity);
    // Bergmann (1948) / Achenbach (1973) Rayleigh wave speed ratio as a function of damaged Poisson's ratio.
    const double rayleighRatio = (0.862 + 1.14 * effectivePoissonRatio) / (1.0 + effectivePoissonRatio);
    const double rayleighSpeed = rayleighRatio * shearSpeed;

    return LocalCrustalElasticProperties{
        .densityKilogramsPerCubicMeter = safeDensity,
        .bulkModulusPascals = effectiveBulkModulus,
        .shearModulusPascals = effectiveShearModulus,
        .lameFirstParameterPascals = lameFirst,
        .primaryWaveSpeedMetersPerSecond = primarySpeed,
        .shearWaveSpeedMetersPerSecond = shearSpeed,
        .rayleighWaveSpeedMetersPerSecond = rayleighSpeed,
        .internalFrictionCoefficient = std::clamp(internalFrictionCoefficient, 0.45, 1.10),
        .cohesionPascals = std::max(cohesionPascals, 1.0e5),
        .plasticDamage = clampedDamage,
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
    double surfaceTemperatureKelvin = 290.0;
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
        if (surfaceCellIndex < planetary->cellSurfaceTemperaturesKelvin.size() &&
            planetary->cellSurfaceTemperaturesKelvin[surfaceCellIndex] > 0.0f) {
            surfaceTemperatureKelvin = static_cast<double>(planetary->cellSurfaceTemperaturesKelvin[surfaceCellIndex]);
        }
        if (planetary->crustalSurface != nullptr) {
            const auto& crustal = *planetary->crustalSurface;
            if (surfaceCellIndex < crustal.strainRateInvariantPerSecond.size()) {
                strainRate = std::max(0.0, static_cast<double>(crustal.strainRateInvariantPerSecond[surfaceCellIndex]));
            }
            if (surfaceCellIndex < crustal.surfaceSkinTemperatureKelvin.size() &&
                crustal.surfaceSkinTemperatureKelvin[surfaceCellIndex] > 0.0f) {
                surfaceTemperatureKelvin = static_cast<double>(crustal.surfaceSkinTemperatureKelvin[surfaceCellIndex]);
            }

            // Thickness-weighted average across all stratigraphic layers (including surfaceCap when thickness > 0).
            // Zero-rigidity liquid ocean layers are excluded from solid crust shear modulus; a pure liquid column
            // returns exact mu = 0, v_S = 0, v_R = 0 with true liquid K.
            double solidThicknessSum = 0.0;
            double solidDensitySum = 0.0;
            double solidBulkSum = 0.0;
            double solidFrictionSum = 0.0;
            double solidCohesionSum = 0.0;
            double liquidThicknessSum = 0.0;
            double liquidDensitySum = 0.0;
            double liquidBulkSum = 0.0;
            for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
                 ++layerIndex) {
                const auto& thicknesses = crustal.layerThicknessMeters[layerIndex];
                const auto& primaryKeys = crustal.layerPrimarySpeciesKeys[layerIndex];
                if (surfaceCellIndex >= thicknesses.size() || surfaceCellIndex >= primaryKeys.size()) {
                    continue;
                }
                const double layerThickness = static_cast<double>(thicknesses[surfaceCellIndex]);
                const std::uint8_t speciesKey = primaryKeys[surfaceCellIndex];
                if (!(layerThickness > 1.0e-3) || speciesKey == 0U) {
                    continue;
                }
                const auto* equation = simulation::thermodynamics::findMaterialEquationOfState(laws, speciesKey);
                if (equation == nullptr || !(equation->referenceDensityKilogramsPerCubicMeter > 0.0)) {
                    continue;
                }
                const double layerBulk = equation->referenceBulkModulusPascals > 0.0
                                             ? equation->referenceBulkModulusPascals
                                             : fallbackCrustBulkModulusPascals;
                if (isLiquidLayerAtSurface(*equation, surfaceTemperatureKelvin)) {
                    liquidThicknessSum += layerThickness;
                    liquidDensitySum += layerThickness * equation->referenceDensityKilogramsPerCubicMeter;
                    liquidBulkSum += layerThickness * layerBulk;
                } else {
                    solidThicknessSum += layerThickness;
                    solidDensitySum += layerThickness * equation->referenceDensityKilogramsPerCubicMeter;
                    solidBulkSum += layerThickness * layerBulk;
                    solidFrictionSum += layerThickness * (equation->internalFrictionCoefficient > 0.0
                                                              ? equation->internalFrictionCoefficient
                                                              : fallbackCrustInternalFrictionCoefficient);
                    solidCohesionSum +=
                        layerThickness *
                        (equation->cohesionPascals > 0.0 ? equation->cohesionPascals : fallbackCrustCohesionPascals);
                }
            }
            if (solidThicknessSum > 0.0) {
                density = solidDensitySum / solidThicknessSum;
                bulkModulus = solidBulkSum / solidThicknessSum;
                friction = solidFrictionSum / solidThicknessSum;
                cohesion = solidCohesionSum / solidThicknessSum;
                return computeElasticWaveSpeedsFromEquationOfState(density, bulkModulus, friction, cohesion, damage,
                                                                   strainRate, albedo, false);
            }
            if (liquidThicknessSum > 0.0) {
                return computeElasticWaveSpeedsFromEquationOfState(liquidDensitySum / liquidThicknessSum,
                                                                   liquidBulkSum / liquidThicknessSum, 0.0, 0.0, 0.0,
                                                                   strainRate, albedo, true);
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
