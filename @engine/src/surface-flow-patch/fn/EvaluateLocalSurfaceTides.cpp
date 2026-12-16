#include "surface-flow-patch/fn/EvaluateLocalSurfaceTides.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "radial-mechanics/constant/RadialMechanicsConstants.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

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

} // namespace

LocalAstronomicalTidalForcing evaluateLocalAstronomicalTidalForcing(
    const LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& liveClock) noexcept {
    if (!patch.enableAstronomicalForcing || !(patch.planetRadiusMeters > 0.0)) {
        return {};
    }

    static const auto orbitConfiguration = simulation::astronomy::makeInitialOrbitConfiguration();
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

    const double gravitationalConstant =
        simulation::gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double lunarParameter = gravitationalConstant * std::max(0.0, orbitConfiguration.moonMassKilograms);
    const double solarParameter = simulation::radialMechanics::solarGravitationalParameterCubicMetersPerSecondSquared;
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
        .moonDirectionUnit = moonUnit,
        .sunDirectionUnit = sunUnit,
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

void applyPatchAstronomicalForcing(LocalSurfaceFlowPatch& patch, const simulation::time::SimulationClock& clock,
                                   core::WorkQueue* workQueue) {
    const LocalAstronomicalTidalForcing forcing = evaluateLocalAstronomicalTidalForcing(patch, clock);
    const std::uint32_t side = patch.gridSideCells;
    const double halfExtent = 0.5 * static_cast<double>(side) * patch.cellSpacingMeters;
    const double tileStrideMeters = static_cast<double>(side) * patch.cellSpacingMeters;

    const auto updateRowBand = [&](std::size_t rowBegin, std::size_t rowEnd) noexcept {
        for (std::size_t row = rowBegin; row < rowEnd; ++row) {
            const double localSouth = (static_cast<double>(row) + 0.5) * patch.cellSpacingMeters - halfExtent;
            for (std::uint32_t column = 0U; column < side; ++column) {
                const double localEast = (static_cast<double>(column) + 0.5) * patch.cellSpacingMeters - halfExtent;
                const std::size_t index = row * side + column;
                auto& cell = patch.state.cells[index];

                if (!patch.enableAstronomicalForcing) {
                    cell.tidalPotentialJoulesPerKilogram = 0.0;
                    cell.solarIrradianceWattsPerSquareMeter = 0.0;
                    if (patch.cellOpenBoundaryMask[index] != 0U) {
                        cell.boundaryPrescribedHeadMeters = patch.cellBaseElevationsMeters[index];
                    }
                    continue;
                }

                const glm::dvec3 direction =
                    patch.usesCubeFaceLattice
                        ? computeWorldSurfaceFlowTileCellDirection(patch.tileKey, static_cast<std::uint32_t>(row),
                                                                   column, side, patch.planetRadiusMeters,
                                                                   tileStrideMeters)
                        : glm::normalize(patch.centerDirectionUnit +
                                         patch.eastAxisUnit * (localEast / patch.planetRadiusMeters) +
                                         patch.southAxisUnit * (localSouth / patch.planetRadiusMeters));

                // World-canonical absolute tidal potential and per-cell solar cosine guarantee exact
                // continuity across every non-overlapping tile seam with zero tile-center offset jumps.
                cell.tidalPotentialJoulesPerKilogram =
                    evaluateAbsoluteTidalPotentialJoulesPerKilogram(forcing, direction);
                cell.solarIrradianceWattsPerSquareMeter = forcing.subsolarIrradianceWattsPerSquareMeter *
                                                          std::max(0.0, glm::dot(direction, forcing.sunDirectionUnit));

                if (patch.cellOpenBoundaryMask[index] != 0U && cell.gravityMetersPerSecondSquared > 0.0) {
                    cell.boundaryPrescribedHeadMeters =
                        patch.cellBaseElevationsMeters[index] +
                        cell.tidalPotentialJoulesPerKilogram / cell.gravityMetersPerSecondSquared;
                }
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
