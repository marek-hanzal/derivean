// Cohesive material-agnostic L_surface gravity-current solver (~255 lines): explicit conservative finite-volume
// Huppert (1982) + inertial discharge with Einstein-Roscoe crystal lockup and semi-implicit radiative cooling.
#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"

#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;

[[nodiscard]] double computeEffectiveSuspensionViscosity(const SurfaceFluidRheologyParameters& rheology,
                                                         double temperatureKelvin) noexcept {
    if (!(rheology.liquidusTemperatureKelvin > rheology.solidusTemperatureKelvin)) {
        return rheology.liquidViscosityPascalSeconds;
    }
    const double crystalFraction =
        std::clamp((rheology.liquidusTemperatureKelvin - temperatureKelvin) /
                       (rheology.liquidusTemperatureKelvin - rheology.solidusTemperatureKelvin),
                   0.0, rheology.lockupCrystalFraction * 0.99);
    const double mobileLiquidRatio = 1.0 - crystalFraction / rheology.lockupCrystalFraction;
    return rheology.liquidViscosityPascalSeconds /
           (mobileLiquidRatio * mobileLiquidRatio * std::sqrt(mobileLiquidRatio));
}

[[nodiscard]] double computeEdgeGravityCurrentDischarge(const SurfaceFluidRheologyParameters& rheology,
                                                        double thicknessMeters, double effectiveViscosityPascalSeconds,
                                                        double gravityMetersPerSecondSquared, double headDropMeters,
                                                        double centerDistanceMeters, double edgeWidthMeters) noexcept {
    const double viscousMobility = (rheology.fluidDensityKilogramsPerCubicMeter * gravityMetersPerSecondSquared *
                                    thicknessMeters * thicknessMeters * thicknessMeters) /
                                   (3.0 * std::max(effectiveViscosityPascalSeconds, 1.0e-6));
    const double viscousDischarge = viscousMobility * (headDropMeters / centerDistanceMeters) * edgeWidthMeters;
    const double inertialDischarge =
        thicknessMeters * std::sqrt(gravityMetersPerSecondSquared * std::max(thicknessMeters, headDropMeters)) *
        edgeWidthMeters;
    return std::min(viscousDischarge, inertialDischarge);
}

[[nodiscard]] double computeCellOutflowRate(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                            double planetRadiusMeters, std::uint32_t cellIndex,
                                            const SurfaceFluidRheologyParameters& rheology, double thicknessMeters,
                                            double temperatureKelvin, double gravityMetersPerSecondSquared,
                                            const CrustalSurfaceState& state,
                                            std::span<const double> fluidThicknessMeters,
                                            double& effectiveViscosityOut) noexcept {
    effectiveViscosityOut = computeEffectiveSuspensionViscosity(rheology, temperatureKelvin);
    const double freeSurfaceMeters = static_cast<double>(state.surfaceElevationMeters[cellIndex]) + thicknessMeters;

    double totalOutflowRate = 0.0;
    const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
        const auto& edge = surfaceGrid.edges[edgeIndex];
        const std::uint32_t neighborIndex =
            (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
        const double headDropMeters =
            freeSurfaceMeters -
            (static_cast<double>(state.surfaceElevationMeters[neighborIndex]) + fluidThicknessMeters[neighborIndex]);
        if (headDropMeters > 0.0) {
            const double centerDistanceMeters = std::max(planetRadiusMeters * edge.centerArcRadians, 1.0);
            const double edgeWidthMeters = planetRadiusMeters * edge.edgeArcRadians;
            totalOutflowRate += computeEdgeGravityCurrentDischarge(rheology, thicknessMeters, effectiveViscosityOut,
                                                                   gravityMetersPerSecondSquared, headDropMeters,
                                                                   centerDistanceMeters, edgeWidthMeters);
        }
    }
    return totalOutflowRate;
}

} // namespace

double advanceSurfaceFluidGravityCurrent(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                         double planetRadiusMeters, double radiusSquaredSquareMeters,
                                         const SurfaceFluidRheologyParameters& rheology,
                                         std::span<const double> surfaceGravityMetersPerSecondSquared,
                                         double maximumSpreadTimeSeconds,
                                         const CrustalSurfaceConfiguration& configuration,
                                         const CrustalSurfaceState& state, SurfaceFluidTransportWorkspace& workspace) {
    const std::uint32_t maximumSubsteps =
        std::max<std::uint32_t>(configuration.maximumSurfaceFluidTransportSubsteps, 1U);
    double elapsedSpreadSeconds = 0.0;
    const double meltingBandKelvin =
        std::max(rheology.liquidusTemperatureKelvin - rheology.solidusTemperatureKelvin, 20.0);

    std::vector<std::uint32_t> mobileCells;
    mobileCells.reserve(workspace.activeCells.size());
    for (const std::uint32_t cellIndex : workspace.activeCells) {
        if (workspace.thicknessMeters[cellIndex] > 1.0e-6 &&
            workspace.temperatureKelvin[cellIndex] > rheology.lockupTemperatureKelvin) {
            mobileCells.push_back(cellIndex);
        }
    }
    std::vector<std::uint32_t> updatedCells;
    std::vector<std::uint32_t> nextMobileCells;
    std::vector<std::uint32_t> updatedStamp(surfaceGrid.totalCellCount, 0U);
    std::uint32_t substepStampCounter = 0U;

    for (std::uint32_t substep = 0U;
         substep < maximumSubsteps && elapsedSpreadSeconds < maximumSpreadTimeSeconds && !mobileCells.empty();
         ++substep) {
        const double remainingDurationSeconds = maximumSpreadTimeSeconds - elapsedSpreadSeconds;
        double minimumSubstepSeconds = remainingDurationSeconds;
        double maximumMobileThicknessMeters = 0.0;
        for (const std::uint32_t cellIndex : mobileCells) {
            maximumMobileThicknessMeters = std::max(maximumMobileThicknessMeters, workspace.thicknessMeters[cellIndex]);
        }
        const double significantCoolingThicknessFloor = std::max(0.05 * maximumMobileThicknessMeters, 0.25);

        ++substepStampCounter;
        updatedCells.clear();
        for (const std::uint32_t cellIndex : mobileCells) {
            updatedStamp[cellIndex] = substepStampCounter;
            updatedCells.push_back(cellIndex);
            const double thicknessMeters = workspace.thicknessMeters[cellIndex];
            const double temperatureKelvin = workspace.temperatureKelvin[cellIndex];
            const double gravity = std::max(surfaceGravityMetersPerSecondSquared[cellIndex], 0.1);
            const double totalRate = computeCellOutflowRate(
                surfaceGrid, planetRadiusMeters, cellIndex, rheology, thicknessMeters, temperatureKelvin, gravity,
                state, workspace.thicknessMeters, workspace.effectiveViscosityPascalSeconds[cellIndex]);
            workspace.outflowRateCubicMetersPerSecond[cellIndex] = totalRate;
            const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            if (totalRate > 0.0) {
                minimumSubstepSeconds =
                    std::min(minimumSubstepSeconds, (0.25 * cellArea * thicknessMeters) / totalRate);
            }
            // Thin fringe films cool unconditionally stably via semi-implicit coolSurfaceFluidRadiatively; only
            // cells carrying substantial flow thickness constrain the transport cooling substep so thin leading
            // edges never stall the main gravity current.
            if (thicknessMeters >= significantCoolingThicknessFloor) {
                const double ambientSkin =
                    std::max(static_cast<double>(state.surfaceSkinTemperatureKelvin[cellIndex]), 1.0);
                const double radiativeFlux =
                    rheology.thermalEmissivity * configuration.surfaceFluidRadiativeExposedCrustFraction *
                    stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
                    std::max(0.0, computeFourthPowerValue(temperatureKelvin) - computeFourthPowerValue(ambientSkin));
                const double coolingRate =
                    radiativeFlux /
                    std::max(rheology.fluidDensityKilogramsPerCubicMeter *
                                 rheology.effectiveHeatCapacityJoulesPerKilogramKelvin * thicknessMeters,
                             1.0);
                if (coolingRate > 0.0) {
                    minimumSubstepSeconds = std::min(minimumSubstepSeconds, (0.20 * meltingBandKelvin) / coolingRate);
                }
            }
        }
        if (!(minimumSubstepSeconds > 0.0)) {
            break;
        }

        const double substepSeconds = std::min(remainingDurationSeconds, std::max(minimumSubstepSeconds, 1.0));
        workspace.newlyWettedCells.clear();
        for (const std::uint32_t cellIndex : mobileCells) {
            const double totalRate = workspace.outflowRateCubicMetersPerSecond[cellIndex];
            if (!(totalRate > 0.0)) {
                continue;
            }
            const double thicknessMeters = workspace.thicknessMeters[cellIndex];
            const double temperatureKelvin = workspace.temperatureKelvin[cellIndex];
            const double cellVolume =
                radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex] * thicknessMeters;
            const double outflowScale = (totalRate * substepSeconds > 0.45 * cellVolume)
                                            ? ((0.45 * cellVolume) / (totalRate * substepSeconds))
                                            : 1.0;
            const double gravity = std::max(surfaceGravityMetersPerSecondSquared[cellIndex], 0.1);
            const double freeSurfaceMeters =
                static_cast<double>(state.surfaceElevationMeters[cellIndex]) + thicknessMeters;

            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t neighborIndex =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                const double headDropMeters =
                    freeSurfaceMeters - (static_cast<double>(state.surfaceElevationMeters[neighborIndex]) +
                                         workspace.thicknessMeters[neighborIndex]);
                if (!(headDropMeters > 0.0)) {
                    continue;
                }
                const double centerDistanceMeters = std::max(planetRadiusMeters * edge.centerArcRadians, 1.0);
                const double edgeWidthMeters = planetRadiusMeters * edge.edgeArcRadians;
                const double transferredVolume =
                    outflowScale * substepSeconds *
                    computeEdgeGravityCurrentDischarge(rheology, thicknessMeters,
                                                       workspace.effectiveViscosityPascalSeconds[cellIndex], gravity,
                                                       headDropMeters, centerDistanceMeters, edgeWidthMeters);
                workspace.outflowVolumeCubicMeters[cellIndex] += transferredVolume;
                workspace.inflowVolumeCubicMeters[neighborIndex] += transferredVolume;
                workspace.incomingEnthalpy[neighborIndex] += transferredVolume * temperatureKelvin;
                workspace.incomingSourceEnthalpy[neighborIndex] +=
                    transferredVolume * workspace.sourceTemperatureKelvin[cellIndex];
                if (updatedStamp[neighborIndex] != substepStampCounter) {
                    updatedStamp[neighborIndex] = substepStampCounter;
                    updatedCells.push_back(neighborIndex);
                }
                if (workspace.activeStamp[neighborIndex] != workspace.stampCounter) {
                    workspace.activeStamp[neighborIndex] = workspace.stampCounter;
                    workspace.newlyWettedCells.push_back(neighborIndex);
                }
            }
        }

        workspace.activeCells.insert(workspace.activeCells.end(), workspace.newlyWettedCells.begin(),
                                     workspace.newlyWettedCells.end());
        nextMobileCells.clear();
        for (const std::uint32_t cellIndex : updatedCells) {
            const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            const double outflow = workspace.outflowVolumeCubicMeters[cellIndex];
            const double inflow = workspace.inflowVolumeCubicMeters[cellIndex];
            const double incomingEnthalpy = workspace.incomingEnthalpy[cellIndex];
            const double incomingSourceEnthalpy = workspace.incomingSourceEnthalpy[cellIndex];
            workspace.outflowVolumeCubicMeters[cellIndex] = 0.0;
            workspace.inflowVolumeCubicMeters[cellIndex] = 0.0;
            workspace.incomingEnthalpy[cellIndex] = 0.0;
            workspace.incomingSourceEnthalpy[cellIndex] = 0.0;
            workspace.outflowRateCubicMetersPerSecond[cellIndex] = 0.0;
            if (!(cellArea > 0.0)) {
                continue;
            }
            const double oldVolume = workspace.thicknessMeters[cellIndex] * cellArea;
            const double retainedVolume = std::max(0.0, oldVolume - outflow);
            const double newVolume = retainedVolume + inflow;
            const double mixedTemperature =
                newVolume > 0.0
                    ? ((retainedVolume * workspace.temperatureKelvin[cellIndex] + incomingEnthalpy) / newVolume)
                    : workspace.temperatureKelvin[cellIndex];
            const double mixedSourceTemperature =
                newVolume > 0.0
                    ? ((retainedVolume * workspace.sourceTemperatureKelvin[cellIndex] + incomingSourceEnthalpy) /
                       newVolume)
                    : workspace.sourceTemperatureKelvin[cellIndex];
            workspace.thicknessMeters[cellIndex] = newVolume / cellArea;
            workspace.sourceTemperatureKelvin[cellIndex] = mixedSourceTemperature;
            const double ambientSkin =
                std::max(static_cast<double>(state.surfaceSkinTemperatureKelvin[cellIndex]), 1.0);
            workspace.temperatureKelvin[cellIndex] = coolSurfaceFluidRadiatively(
                mixedTemperature, ambientSkin, workspace.thicknessMeters[cellIndex],
                rheology.fluidDensityKilogramsPerCubicMeter, rheology.effectiveHeatCapacityJoulesPerKilogramKelvin,
                rheology.thermalEmissivity, configuration.surfaceFluidRadiativeExposedCrustFraction, substepSeconds);
            if (workspace.thicknessMeters[cellIndex] > 1.0e-6 &&
                workspace.temperatureKelvin[cellIndex] > rheology.lockupTemperatureKelvin) {
                nextMobileCells.push_back(cellIndex);
            }
        }
        mobileCells.swap(nextMobileCells);
        elapsedSpreadSeconds += substepSeconds;
    }
    return elapsedSpreadSeconds;
}

} // namespace derivean::simulation::crustalSurface
