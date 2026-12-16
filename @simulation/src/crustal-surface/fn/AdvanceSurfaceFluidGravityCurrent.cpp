// Cohesive material-agnostic multi-species L_surface gravity-current solver (~340 lines): explicit conservative
// finite-volume Huppert (1982) + inertial discharge with per-species advection, crystal lockup, and CFL substeps.
#include "crustal-surface/fn/AdvanceSurfaceFluidGravityCurrent.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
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
                                            const CrustalSurfaceState& preCommitState,
                                            std::span<const double> fluidThicknessMeters,
                                            double& effectiveViscosityOut) noexcept {
    effectiveViscosityOut = computeEffectiveSuspensionViscosity(rheology, temperatureKelvin);
    const double freeSurfaceMeters =
        static_cast<double>(preCommitState.surfaceElevationMeters[cellIndex]) + thicknessMeters;

    double totalOutflowRate = 0.0;
    const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
        const auto& edge = surfaceGrid.edges[edgeIndex];
        const std::uint32_t neighborIndex =
            (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
        const double headDropMeters =
            freeSurfaceMeters - (static_cast<double>(preCommitState.surfaceElevationMeters[neighborIndex]) +
                                 fluidThicknessMeters[neighborIndex]);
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
                                         std::span<const SurfaceFluidScheduledInjection> injections,
                                         std::span<const double> surfaceGravityMetersPerSecondSquared,
                                         double maximumSpreadTimeSeconds,
                                         const CrustalSurfaceConfiguration& configuration,
                                         const CrustalSurfaceState& preCommitState,
                                         SurfaceFluidTransportWorkspace& workspace) {
    const std::uint32_t maximumSubsteps =
        std::max<std::uint32_t>(configuration.maximumSurfaceFluidTransportSubsteps, 1U);
    const std::size_t activeSpeciesCount = workspace.speciesThicknessMeters.size();
    const double safeMaximumSpreadTimeSeconds = std::max(maximumSpreadTimeSeconds, 0.0);
    const double scheduleToleranceSeconds = 1.0e-12 * std::max(safeMaximumSpreadTimeSeconds, 1.0);

    std::vector<std::uint32_t> mobileCells;
    std::vector<std::uint32_t> nextMobileCells;
    std::vector<std::uint32_t> updatedCells;
    std::vector<std::uint32_t> updatedStamp(surfaceGrid.totalCellCount, 0U);
    std::vector<std::uint32_t> mobileStamp(surfaceGrid.totalCellCount, 0U);
    std::uint32_t substepStampCounter = 0U;
    std::uint32_t mobileStampCounter = 1U;

    std::size_t nextInjectionIndex = 0U;
    const auto injectDueSources = [&](double currentElapsedSeconds) {
        while (nextInjectionIndex < injections.size() &&
               injections[nextInjectionIndex].injectTimeSeconds <= currentElapsedSeconds + scheduleToleranceSeconds) {
            injectScheduledSurfaceFluidSource(surfaceGrid, radiusSquaredSquareMeters, injections[nextInjectionIndex],
                                              workspace, mobileCells, mobileStamp, mobileStampCounter);
            ++nextInjectionIndex;
        }
    };

    double elapsedSpreadSeconds = 0.0;
    injectDueSources(elapsedSpreadSeconds);

    // Explicit 0.0 s remaining spread duration emplaces directly in place with zero gravity-current transport.
    for (std::uint32_t substep = 0U; substep < maximumSubsteps && elapsedSpreadSeconds < safeMaximumSpreadTimeSeconds;
         ++substep) {
        if (mobileCells.empty()) {
            if (nextInjectionIndex < injections.size() &&
                injections[nextInjectionIndex].injectTimeSeconds < safeMaximumSpreadTimeSeconds) {
                elapsedSpreadSeconds = injections[nextInjectionIndex].injectTimeSeconds;
                injectDueSources(elapsedSpreadSeconds);
                if (mobileCells.empty()) {
                    continue;
                }
            } else {
                break;
            }
        }

        double segmentEndSeconds = safeMaximumSpreadTimeSeconds;
        if (nextInjectionIndex < injections.size()) {
            segmentEndSeconds = std::min(segmentEndSeconds, injections[nextInjectionIndex].injectTimeSeconds);
        }
        const double remainingDurationSeconds = segmentEndSeconds - elapsedSpreadSeconds;
        if (!(remainingDurationSeconds > 0.0)) {
            injectDueSources(segmentEndSeconds);
            continue;
        }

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
            const auto& rheology = workspace.cellRheology[cellIndex];
            const double thicknessMeters = workspace.thicknessMeters[cellIndex];
            const double temperatureKelvin = workspace.temperatureKelvin[cellIndex];
            const double gravity = std::max(surfaceGravityMetersPerSecondSquared[cellIndex], 0.1);
            const double totalRate = computeCellOutflowRate(
                surfaceGrid, planetRadiusMeters, cellIndex, rheology, thicknessMeters, temperatureKelvin, gravity,
                preCommitState, workspace.thicknessMeters, workspace.effectiveViscosityPascalSeconds[cellIndex]);
            workspace.outflowRateCubicMetersPerSecond[cellIndex] = totalRate;
            const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            if (totalRate > 0.0) {
                minimumSubstepSeconds =
                    std::min(minimumSubstepSeconds, (0.25 * cellArea * thicknessMeters) / totalRate);
            }
            if (thicknessMeters >= significantCoolingThicknessFloor) {
                const double meltingBandKelvin =
                    std::max(rheology.liquidusTemperatureKelvin - rheology.solidusTemperatureKelvin, 20.0);
                const double ambientSkin =
                    std::max(static_cast<double>(preCommitState.surfaceSkinTemperatureKelvin[cellIndex]), 1.0);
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

        // Match CFL down to arbitrary sub-second intervals with zero artificial 1.0 s floor, strictly <= remaining.
        const double minimumProgressSeconds =
            std::numeric_limits<double>::epsilon() * std::max(safeMaximumSpreadTimeSeconds, 1.0);
        const double substepSeconds =
            std::min(remainingDurationSeconds, std::max(minimumSubstepSeconds, minimumProgressSeconds));

        workspace.newlyWettedCells.clear();
        for (const std::uint32_t cellIndex : mobileCells) {
            const double totalRate = workspace.outflowRateCubicMetersPerSecond[cellIndex];
            if (!(totalRate > 0.0)) {
                continue;
            }
            const auto& rheology = workspace.cellRheology[cellIndex];
            const double thicknessMeters = workspace.thicknessMeters[cellIndex];
            const double temperatureKelvin = workspace.temperatureKelvin[cellIndex];
            const double cellVolume =
                radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex] * thicknessMeters;
            const double outflowScale = (totalRate * substepSeconds > 0.45 * cellVolume)
                                            ? ((0.45 * cellVolume) / (totalRate * substepSeconds))
                                            : 1.0;
            const double gravity = std::max(surfaceGravityMetersPerSecondSquared[cellIndex], 0.1);
            const double freeSurfaceMeters =
                static_cast<double>(preCommitState.surfaceElevationMeters[cellIndex]) + thicknessMeters;
            const double inverseThickness = 1.0 / thicknessMeters;

            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cellIndex];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cellIndex][slot];
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t neighborIndex =
                    (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
                const double headDropMeters =
                    freeSurfaceMeters - (static_cast<double>(preCommitState.surfaceElevationMeters[neighborIndex]) +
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
                accumulateWeightedSurfaceFluidRheology(workspace.incomingRheology[neighborIndex], rheology,
                                                       transferredVolume);
                for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
                    const double speciesFraction =
                        workspace.speciesThicknessMeters[activeSlot][cellIndex] * inverseThickness;
                    if (speciesFraction > 0.0) {
                        workspace.incomingSpeciesVolumeCubicMeters[activeSlot][neighborIndex] +=
                            transferredVolume * speciesFraction;
                    }
                }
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
        ++mobileStampCounter;
        for (const std::uint32_t cellIndex : updatedCells) {
            const double cellArea = radiusSquaredSquareMeters * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            const double outflow = workspace.outflowVolumeCubicMeters[cellIndex];
            const double inflow = workspace.inflowVolumeCubicMeters[cellIndex];
            const double incomingEnthalpy = workspace.incomingEnthalpy[cellIndex];
            const double incomingSourceEnthalpy = workspace.incomingSourceEnthalpy[cellIndex];
            const WeightedSurfaceFluidRheologyAccumulator incomingRheology = workspace.incomingRheology[cellIndex];
            workspace.outflowVolumeCubicMeters[cellIndex] = 0.0;
            workspace.inflowVolumeCubicMeters[cellIndex] = 0.0;
            workspace.incomingEnthalpy[cellIndex] = 0.0;
            workspace.incomingSourceEnthalpy[cellIndex] = 0.0;
            workspace.incomingRheology[cellIndex] = {};
            workspace.outflowRateCubicMetersPerSecond[cellIndex] = 0.0;
            if (!(cellArea > 0.0)) {
                for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
                    workspace.incomingSpeciesVolumeCubicMeters[activeSlot][cellIndex] = 0.0;
                }
                continue;
            }
            const double oldVolume = workspace.thicknessMeters[cellIndex] * cellArea;
            const double retainedVolume = std::max(0.0, oldVolume - outflow);
            const double retainScale = oldVolume > 0.0 ? (retainedVolume / oldVolume) : 0.0;
            const double newVolume = retainedVolume + inflow;

            double updatedThicknessMeters = 0.0;
            for (std::size_t activeSlot = 0U; activeSlot < activeSpeciesCount; ++activeSlot) {
                const double oldSpeciesVolume = workspace.speciesThicknessMeters[activeSlot][cellIndex] * cellArea;
                const double incomingSpeciesVolume = workspace.incomingSpeciesVolumeCubicMeters[activeSlot][cellIndex];
                workspace.incomingSpeciesVolumeCubicMeters[activeSlot][cellIndex] = 0.0;
                const double nextSpeciesThickness =
                    std::max(0.0, (oldSpeciesVolume * retainScale + incomingSpeciesVolume) / cellArea);
                workspace.speciesThicknessMeters[activeSlot][cellIndex] = nextSpeciesThickness;
                updatedThicknessMeters += nextSpeciesThickness;
            }

            if (inflow > 0.0 && newVolume > 0.0) {
                blendSurfaceFluidCellRheology(workspace.cellRheology[cellIndex], retainedVolume, incomingRheology,
                                              newVolume);
            }
            const double mixedTemperature =
                newVolume > 0.0
                    ? ((retainedVolume * workspace.temperatureKelvin[cellIndex] + incomingEnthalpy) / newVolume)
                    : workspace.temperatureKelvin[cellIndex];
            const double mixedSourceTemperature =
                newVolume > 0.0
                    ? ((retainedVolume * workspace.sourceTemperatureKelvin[cellIndex] + incomingSourceEnthalpy) /
                       newVolume)
                    : workspace.sourceTemperatureKelvin[cellIndex];
            workspace.thicknessMeters[cellIndex] = updatedThicknessMeters;
            workspace.sourceTemperatureKelvin[cellIndex] = mixedSourceTemperature;

            const auto& cellRheology = workspace.cellRheology[cellIndex];
            const double ambientSkin =
                std::max(static_cast<double>(preCommitState.surfaceSkinTemperatureKelvin[cellIndex]), 1.0);
            workspace.temperatureKelvin[cellIndex] = coolSurfaceFluidRadiatively(
                mixedTemperature, ambientSkin, workspace.thicknessMeters[cellIndex],
                cellRheology.fluidDensityKilogramsPerCubicMeter,
                cellRheology.effectiveHeatCapacityJoulesPerKilogramKelvin, cellRheology.thermalEmissivity,
                configuration.surfaceFluidRadiativeExposedCrustFraction, substepSeconds);
            if (workspace.thicknessMeters[cellIndex] > 1.0e-6 &&
                workspace.temperatureKelvin[cellIndex] > cellRheology.lockupTemperatureKelvin) {
                mobileStamp[cellIndex] = mobileStampCounter;
                nextMobileCells.push_back(cellIndex);
            }
        }
        mobileCells.swap(nextMobileCells);
        elapsedSpreadSeconds += substepSeconds;
        injectDueSources(elapsedSpreadSeconds);
    }

    // Emplace any remaining un-injected sources (including explicit 0.0 s records at the step end) without spreading.
    while (nextInjectionIndex < injections.size()) {
        injectScheduledSurfaceFluidSource(surfaceGrid, radiusSquaredSquareMeters, injections[nextInjectionIndex],
                                          workspace, mobileCells, mobileStamp, mobileStampCounter);
        ++nextInjectionIndex;
    }
    return elapsedSpreadSeconds;
}

} // namespace derivean::simulation::crustalSurface
