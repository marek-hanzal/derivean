// Cohesive local astronomical tidal & Boussinesq baroclinic forcing evaluator (272 lines): resolves live lunar +
// solar degree-2 gravitational potentials, solar irradiance, and open-boundary Flather characteristics per tile.
#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>
#include <numbers>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] double computeInverseCubed(double distanceMeters) noexcept {
    if (!std::isfinite(distanceMeters) || !(distanceMeters > 0.0)) {
        return 0.0;
    }
    const double inverse = 1.0 / distanceMeters;
    return inverse * inverse * inverse;
}

[[nodiscard]] constexpr double legendreSecondDegree(double cosineAngle) noexcept {
    return 0.5 * (3.0 * cosineAngle * cosineAngle - 1.0);
}

struct LocalBoussinesqReference {
    double referenceTemperatureKelvin = 0.0;
    double referenceDepthMeters = 0.0;
};

// Uses spatially uniform patch mean depth h_ref so grad(potential) equals the true Boussinesq baroclinic term
// -0.5 * g * h_ref * grad(alpha * dT) without injecting a spurious +0.5 * g * alpha * dT * grad(h) bed-slope force.
[[nodiscard]] double evaluateBoussinesqBaroclinicPotentialJoulesPerKilogram(
    const LocalSurfaceFlowPatch& patch, std::size_t cellIndex,
    const simulation::surfaceFlow::SurfaceFlowCellState& cell, const LocalBoussinesqReference& reference) noexcept {
    if (cellIndex >= patch.cellThermalExpansivitiesPerKelvin.size() || !(reference.referenceTemperatureKelvin > 0.0) ||
        !(reference.referenceDepthMeters > 0.0) ||
        !(cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters)) {
        return 0.0;
    }
    const double thermalExpansivity = patch.cellThermalExpansivitiesPerKelvin[cellIndex];
    if (!(thermalExpansivity > 0.0)) {
        return 0.0;
    }
    const double temperatureAnomalyKelvin = cell.temperatureKelvin - reference.referenceTemperatureKelvin;
    return -0.5 * cell.gravityMetersPerSecondSquared * reference.referenceDepthMeters * thermalExpansivity *
           temperatureAnomalyKelvin;
}

[[nodiscard]] LocalBoussinesqReference computeLocalBoussinesqReference(const LocalSurfaceFlowPatch& patch) noexcept {
    double minimumTemperature = std::numeric_limits<double>::max();
    double maximumTemperature = 0.0;
    double temperatureSum = 0.0;
    double depthSum = 0.0;
    std::size_t wetCount = 0U;
    for (const auto& cell : patch.state.cells) {
        if (cell.mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters &&
            std::isfinite(cell.temperatureKelvin) && cell.temperatureKelvin > 0.0) {
            minimumTemperature = std::min(minimumTemperature, cell.temperatureKelvin);
            maximumTemperature = std::max(maximumTemperature, cell.temperatureKelvin);
            temperatureSum += cell.temperatureKelvin;
            depthSum += cell.mobileDepthMeters;
            ++wetCount;
        }
    }
    if (wetCount == 0U || minimumTemperature == maximumTemperature) {
        return {};
    }
    const double inverseWetCount = 1.0 / static_cast<double>(wetCount);
    return LocalBoussinesqReference{
        .referenceTemperatureKelvin = temperatureSum * inverseWetCount,
        .referenceDepthMeters = depthSum * inverseWetCount,
    };
}

} // namespace

LocalAstronomicalTidalForcing evaluateLocalAstronomicalTidalForcing(
    const LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& liveClock,
    const simulation::astronomy::PlanetaryOrbitConfiguration* orbitConfigurationOverride) noexcept {
    if (!patch.enableAstronomicalForcing || !(patch.planetRadiusMeters > 0.0)) {
        return {};
    }

    const simulation::astronomy::PlanetaryOrbitConfiguration orbitConfiguration =
        orbitConfigurationOverride != nullptr
            ? *orbitConfigurationOverride
            : (patch.orbitConfiguration.has_value() ? *patch.orbitConfiguration
                                                    : simulation::astronomy::makeInitialOrbitConfiguration());
    const auto sky = simulation::astronomy::evaluatePlanetSkyAstronomy(orbitConfiguration, liveClock);

    const auto& moonPosition = sky.moon.earthCenteredPositionMeters;
    const double moonDistance = std::sqrt(moonPosition.coordinateX * moonPosition.coordinateX +
                                          moonPosition.coordinateY * moonPosition.coordinateY +
                                          moonPosition.coordinateZ * moonPosition.coordinateZ);
    const glm::dvec3 moonUnit = moonDistance > 0.0 ? glm::dvec3{moonPosition.coordinateX / moonDistance,
                                                                moonPosition.coordinateY / moonDistance,
                                                                moonPosition.coordinateZ / moonDistance}
                                                   : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 sunUnit{sky.planet.sunDirectionUnit.coordinateX, sky.planet.sunDirectionUnit.coordinateY,
                             sky.planet.sunDirectionUnit.coordinateZ};

    const double spinAngularVelocity = std::max(0.0, sky.planet.spinAngularVelocityRadiansPerSecond);
    const glm::dvec3 spinAxisVector{0.0, spinAngularVelocity, 0.0};

    const double lunarMeanMotion =
        sky.moon.siderealPeriodSeconds > 0.0 ? (2.0 * std::numbers::pi / sky.moon.siderealPeriodSeconds) : 0.0;
    const glm::dvec3 lunarOrbitNorthUnit{sky.moon.northDirectionUnit.coordinateX,
                                         sky.moon.northDirectionUnit.coordinateY,
                                         sky.moon.northDirectionUnit.coordinateZ};
    const glm::dvec3 lunarRelativeAngularVelocity = lunarOrbitNorthUnit * lunarMeanMotion - spinAxisVector;
    const glm::dvec3 moonDirectionRate = glm::cross(lunarRelativeAngularVelocity, moonUnit);

    const double solarMeanMotion = orbitConfiguration.orbitalPeriodSeconds > 0.0
                                       ? (2.0 * std::numbers::pi / orbitConfiguration.orbitalPeriodSeconds)
                                       : 0.0;
    const double sineObliquity = std::sin(sky.planet.solarOrbit.axialObliquityRadians);
    const double cosineObliquity = std::cos(sky.planet.solarOrbit.axialObliquityRadians);
    const double sineSpin = std::sin(sky.planet.wrappedSpinPhaseRadians);
    const double cosineSpin = std::cos(sky.planet.wrappedSpinPhaseRadians);
    const glm::dvec3 eclipticNorthUnit{-sineSpin * sineObliquity, cosineObliquity, cosineSpin * sineObliquity};
    const glm::dvec3 solarRelativeAngularVelocity = eclipticNorthUnit * solarMeanMotion - spinAxisVector;
    const glm::dvec3 sunDirectionRate = glm::cross(solarRelativeAngularVelocity, sunUnit);

    const double gravitationalConstant =
        simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double lunarParameter = gravitationalConstant * std::max(0.0, orbitConfiguration.moonMassKilograms);
    // IAU 2015 nominal solar gravitational parameter GM_sun [m^3/s^2].
    constexpr double solarParameter = 1.3271244e20;
    const double radiusSquared = patch.planetRadiusMeters * patch.planetRadiusMeters;

    const double lunarPotentialAmplitude = lunarParameter * radiusSquared * computeInverseCubed(moonDistance);
    const double solarPotentialAmplitude =
        solarParameter * radiusSquared * computeInverseCubed(sky.planet.sunDistanceMeters);
    const double equilibriumBulgeMeters =
        patch.surfaceGravityMetersPerSecondSquared > 0.0
            ? ((lunarPotentialAmplitude + solarPotentialAmplitude) / patch.surfaceGravityMetersPerSecondSquared)
            : 0.0;

    const double sunCosine = std::max(0.0, glm::dot(patch.centerDirectionUnit, sunUnit));
    const double distanceRatio = sky.planet.sunDistanceMeters > 0.0
                                     ? (simulation::astronomy::astronomicalUnitMeters / sky.planet.sunDistanceMeters)
                                     : 1.0;
    const double subsolarIrradiance =
        sky.planet.referenceSolarIrradianceWattsPerSquareMeter * (distanceRatio * distanceRatio);
    const double localSolarIrradiance = subsolarIrradiance * sunCosine;

    return LocalAstronomicalTidalForcing{
        .equilibriumTidalBulgeMeters = equilibriumBulgeMeters,
        .lunarTidalPotentialScale = lunarPotentialAmplitude,
        .solarTidalPotentialScale = solarPotentialAmplitude,
        .planetSpinAngularVelocityRadiansPerSecond = spinAngularVelocity,
        .lunarSemidiurnalFrequencyRadiansPerSecond = 2.0 * glm::length(lunarRelativeAngularVelocity),
        .solarSemidiurnalFrequencyRadiansPerSecond = 2.0 * glm::length(solarRelativeAngularVelocity),
        .moonDirectionUnit = moonUnit,
        .moonDirectionRatePerSecond = moonDirectionRate,
        .sunDirectionUnit = sunUnit,
        .sunDirectionRatePerSecond = sunDirectionRate,
        .solarIrradianceWattsPerSquareMeter = localSolarIrradiance,
        .subsolarIrradianceWattsPerSquareMeter = subsolarIrradiance,
    };
}

double evaluateAbsoluteTidalPotentialJoulesPerKilogram(const LocalAstronomicalTidalForcing& forcing,
                                                       glm::dvec3 directionUnit) noexcept {
    const double moonCosine = std::clamp(glm::dot(directionUnit, forcing.moonDirectionUnit), -1.0, 1.0);
    const double sunCosine = std::clamp(glm::dot(directionUnit, forcing.sunDirectionUnit), -1.0, 1.0);
    return -(forcing.lunarTidalPotentialScale * legendreSecondDegree(moonCosine) +
             forcing.solarTidalPotentialScale * legendreSecondDegree(sunCosine));
}

double evaluateRelativeTidalPotentialJoulesPerKilogram(const LocalAstronomicalTidalForcing& forcing,
                                                       glm::dvec3 cellDirectionUnit,
                                                       double centerTidalPotentialJoulesPerKilogram) noexcept {
    return evaluateAbsoluteTidalPotentialJoulesPerKilogram(forcing, cellDirectionUnit) -
           centerTidalPotentialJoulesPerKilogram;
}

void applyPatchAstronomicalForcing(
    LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& clock, core::WorkQueue* workQueue,
    const simulation::astronomy::PlanetaryOrbitConfiguration* orbitConfigurationOverride) {
    const LocalAstronomicalTidalForcing forcing =
        evaluateLocalAstronomicalTidalForcing(patch, clock, orbitConfigurationOverride);
    const std::uint32_t side = patch.gridSideCells;
    const double halfExtent = 0.5 * static_cast<double>(side) * patch.cellSpacingMeters;
    const double tileStrideMeters = static_cast<double>(side) * patch.cellSpacingMeters;
    const bool hasCachedDirections = patch.cellDirectionsUnit.size() == patch.state.cells.size();
    const bool hasOpenFaceLengths = patch.cellBoundaryOpenFaceLengthsMeters.size() == patch.state.cells.size();
    const bool hasGraphAreas =
        patch.sharedGraph && patch.sharedGraph->cellAreasSquareMeters.size() == patch.state.cells.size();
    const double defaultCellArea = patch.cellSpacingMeters * patch.cellSpacingMeters;
    const LocalBoussinesqReference boussinesqReference = computeLocalBoussinesqReference(patch);

    const auto updateRowBand = [&](std::size_t rowBegin, std::size_t rowEnd) noexcept {
        for (std::size_t row = rowBegin; row < rowEnd; ++row) {
            const double localSouth = (static_cast<double>(row) + 0.5) * patch.cellSpacingMeters - halfExtent;
            for (std::uint32_t column = 0U; column < side; ++column) {
                const double localEast = (static_cast<double>(column) + 0.5) * patch.cellSpacingMeters - halfExtent;
                const std::size_t index = row * side + column;
                auto& cell = patch.state.cells[index];

                double astronomicalPotential = 0.0;
                double solarIrradiance = 0.0;
                if (patch.enableAstronomicalForcing) {
                    const glm::dvec3 direction =
                        hasCachedDirections ? patch.cellDirectionsUnit[index]
                        : patch.usesCubeFaceLattice
                            ? computeWorldSurfaceFlowTileCellDirection(patch.tileKey, static_cast<std::uint32_t>(row),
                                                                       column, side, patch.planetRadiusMeters,
                                                                       tileStrideMeters)
                            : glm::normalize(patch.centerDirectionUnit +
                                             patch.eastAxisUnit * (localEast / patch.planetRadiusMeters) +
                                             patch.southAxisUnit * (localSouth / patch.planetRadiusMeters));
                    astronomicalPotential = evaluateAbsoluteTidalPotentialJoulesPerKilogram(forcing, direction);
                    solarIrradiance = forcing.subsolarIrradianceWattsPerSquareMeter *
                                      std::max(0.0, glm::dot(direction, forcing.sunDirectionUnit));
                }

                const double baroclinicPotential =
                    evaluateBoussinesqBaroclinicPotentialJoulesPerKilogram(patch, index, cell, boussinesqReference);
                cell.tidalPotentialJoulesPerKilogram = astronomicalPotential + baroclinicPotential;
                cell.solarIrradianceWattsPerSquareMeter = solarIrradiance;

                if (patch.cellOpenBoundaryMask[index] == 0U) {
                    continue;
                }
                const std::uint8_t allowedSides =
                    static_cast<std::uint8_t>(0x0FU & ~static_cast<unsigned int>(patch.impermeableBorderMask));
                if (allowedSides == 0U) {
                    cell.boundaryRelaxationRatePerSecond = 0.0;
                    cell.boundaryPrescribedHeadMeters = patch.cellBaseElevationsMeters[index];
                    continue;
                }
                const double openFaceLength =
                    patch.impermeableBorderMask == 0U
                        ? (hasOpenFaceLengths ? patch.cellBoundaryOpenFaceLengthsMeters[index] : 0.0)
                        : (patch.sharedGraph
                               ? computeTileRimOpenFaceLengthMeters(*patch.sharedGraph, static_cast<std::uint32_t>(row),
                                                                    column, side, allowedSides)
                               : 0.0);
                const double cellArea =
                    hasGraphAreas ? patch.sharedGraph->cellAreasSquareMeters[index] : defaultCellArea;
                applyCellOpenBoundaryCharacteristic(patch, forcing, static_cast<std::uint32_t>(row), column,
                                                    openFaceLength, cellArea, cell, allowedSides);
            }
        }
    };

    constexpr std::size_t rowChunkSize = 16U;
    const std::size_t chunkCount = (static_cast<std::size_t>(side) + rowChunkSize - 1U) / rowChunkSize;
    if (workQueue == nullptr || chunkCount <= 2U) {
        updateRowBand(0U, side);
    } else {
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::size_t begin = chunkIndex * rowChunkSize;
            const std::size_t end = std::min(begin + rowChunkSize, static_cast<std::size_t>(side));
            updateRowBand(begin, end);
        });
    }
}

} // namespace derivean::engine::surfaceFlowPatch
