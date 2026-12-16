#include "crustal-surface/fn/SpreadViscousLavaFlow.hpp"

#include "crustal-surface/fn/SelectVolcanicVentCells.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr double stefanBoltzmannConstant = 5.670374419e-8;

[[nodiscard]] double computeHuppertOutflowRate(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                               double planetRadiusMeters, std::uint32_t cell,
                                               const LavaRheologyParameters& rheology, double thickness,
                                               double temperature, double gravity, const CrustalSurfaceState& state,
                                               std::span<const double> lavaThickness,
                                               double& effectiveViscosityOut) noexcept {
    const double crystalFraction = std::clamp((rheology.liquidusKelvin - temperature) /
                                                  std::max(rheology.liquidusKelvin - rheology.solidusKelvin, 1.0),
                                              0.0, rheology.lockupCrystalFraction * 0.99);
    effectiveViscosityOut =
        rheology.liquidViscosityPascalSeconds * std::pow(1.0 - crystalFraction / rheology.lockupCrystalFraction, -2.5);
    const double freeSurface = static_cast<double>(state.surfaceElevationMeters[cell]) + thickness;
    const double mobility = (rheology.lavaDensityKilogramsPerCubicMeter * gravity * thickness * thickness * thickness) /
                            (3.0 * effectiveViscosityOut);

    double totalOutflowRate = 0.0;
    const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cell];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cell][slot];
        const auto& edge = surfaceGrid.edges[edgeIndex];
        const std::uint32_t neighbor = (edge.firstCellIndex == cell) ? edge.secondCellIndex : edge.firstCellIndex;
        const double headDrop =
            freeSurface - (static_cast<double>(state.surfaceElevationMeters[neighbor]) + lavaThickness[neighbor]);
        if (headDrop > 0.0) {
            totalOutflowRate += mobility * (headDrop / std::max(planetRadiusMeters * edge.centerArcRadians, 1.0)) *
                                (planetRadiusMeters * edge.edgeArcRadians);
        }
    }
    return totalOutflowRate;
}

} // namespace

double runHuppertLavaSpreading(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
                               double radiusSquared, const LavaRheologyParameters& rheology,
                               std::span<const double> surfaceGravity, double maximumSpreadTimeSeconds,
                               const CrustalSurfaceConfiguration& configuration, const CrustalSurfaceState& state,
                               LavaSpreadingWorkspace& workspace) {
    const std::uint32_t maximumSubsteps = std::max<std::uint32_t>(configuration.maximumLavaSpreadingSubsteps, 1U);
    double elapsedSpreadSeconds = 0.0;

    for (std::uint32_t substep = 0U; substep < maximumSubsteps && elapsedSpreadSeconds < maximumSpreadTimeSeconds;
         ++substep) {
        bool anyMobileLava = false;
        double minimumSubstepSeconds = maximumSpreadTimeSeconds - elapsedSpreadSeconds;

        for (std::uint32_t cell : workspace.activeCells) {
            workspace.outflowVolumeCubicMeters[cell] = 0.0;
            workspace.inflowVolumeCubicMeters[cell] = 0.0;
            workspace.incomingEnthalpy[cell] = 0.0;
            workspace.outflowRateCubicMetersPerSecond[cell] = 0.0;
            const double thickness = workspace.thicknessMeters[cell];
            const double temperature = workspace.temperatureKelvin[cell];
            if (!(thickness > 1.0e-6) || temperature <= rheology.lockupTemperatureKelvin) {
                continue;
            }
            anyMobileLava = true;
            const double gravity = std::max(surfaceGravity[cell], 0.1);
            const double totalRate = computeHuppertOutflowRate(
                surfaceGrid, planetRadiusMeters, cell, rheology, thickness, temperature, gravity, state,
                workspace.thicknessMeters, workspace.viscosityPascalSeconds[cell]);
            workspace.outflowRateCubicMetersPerSecond[cell] = totalRate;
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
            if (totalRate > 0.0) {
                minimumSubstepSeconds = std::min(minimumSubstepSeconds, (0.25 * cellArea * thickness) / totalRate);
            }
            const double ambientSkin = std::max(static_cast<double>(state.surfaceSkinTemperatureKelvin[cell]), 100.0);
            const double radiativeFlux =
                rheology.emissivity * configuration.lavaRadiativeExposedCrustFraction * stefanBoltzmannConstant *
                std::max(0.0, computeFourthPowerValue(temperature) - computeFourthPowerValue(ambientSkin));
            const double coolingRate =
                radiativeFlux / std::max(rheology.lavaDensityKilogramsPerCubicMeter *
                                             rheology.effectiveHeatCapacityJoulesPerKilogramKelvin * thickness,
                                         1.0);
            if (coolingRate > 0.0) {
                minimumSubstepSeconds = std::min(
                    minimumSubstepSeconds, (0.20 * (rheology.liquidusKelvin - rheology.solidusKelvin)) / coolingRate);
            }
        }
        if (!anyMobileLava || !(minimumSubstepSeconds > 0.0)) {
            break;
        }

        const double substepSeconds = std::max(minimumSubstepSeconds, 1.0);
        workspace.newlyWettedCells.clear();
        for (std::uint32_t cell : workspace.activeCells) {
            const double totalRate = workspace.outflowRateCubicMetersPerSecond[cell];
            if (!(totalRate > 0.0)) {
                continue;
            }
            const double thickness = workspace.thicknessMeters[cell];
            const double temperature = workspace.temperatureKelvin[cell];
            const double cellVolume = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell] * thickness;
            const double outflowScale = (totalRate * substepSeconds > 0.45 * cellVolume)
                                            ? ((0.45 * cellVolume) / (totalRate * substepSeconds))
                                            : 1.0;
            const double gravity = std::max(surfaceGravity[cell], 0.1);
            const double freeSurface = static_cast<double>(state.surfaceElevationMeters[cell]) + thickness;
            const double mobility =
                outflowScale * substepSeconds *
                (rheology.lavaDensityKilogramsPerCubicMeter * gravity * thickness * thickness * thickness) /
                (3.0 * workspace.viscosityPascalSeconds[cell]);

            const std::uint8_t neighborCount = surfaceGrid.cellPolygonVertexCounts[cell];
            for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                const std::uint32_t edgeIndex = surfaceGrid.cellIncidentEdgeIndices[cell][slot];
                const auto& edge = surfaceGrid.edges[edgeIndex];
                const std::uint32_t neighbor =
                    (edge.firstCellIndex == cell) ? edge.secondCellIndex : edge.firstCellIndex;
                const double headDrop = freeSurface - (static_cast<double>(state.surfaceElevationMeters[neighbor]) +
                                                       workspace.thicknessMeters[neighbor]);
                if (!(headDrop > 0.0)) {
                    continue;
                }
                const double transferred = mobility *
                                           (headDrop / std::max(planetRadiusMeters * edge.centerArcRadians, 1.0)) *
                                           (planetRadiusMeters * edge.edgeArcRadians);
                workspace.outflowVolumeCubicMeters[cell] += transferred;
                workspace.inflowVolumeCubicMeters[neighbor] += transferred;
                workspace.incomingEnthalpy[neighbor] += transferred * temperature;
                if (workspace.activeStamp[neighbor] != workspace.stampCounter) {
                    workspace.activeStamp[neighbor] = workspace.stampCounter;
                    workspace.newlyWettedCells.push_back(neighbor);
                }
            }
        }

        workspace.activeCells.insert(workspace.activeCells.end(), workspace.newlyWettedCells.begin(),
                                     workspace.newlyWettedCells.end());
        for (std::uint32_t cell : workspace.activeCells) {
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
            if (!(cellArea > 0.0)) {
                continue;
            }
            const double oldVolume = workspace.thicknessMeters[cell] * cellArea;
            const double retainedVolume = std::max(0.0, oldVolume - workspace.outflowVolumeCubicMeters[cell]);
            const double newVolume = retainedVolume + workspace.inflowVolumeCubicMeters[cell];
            const double mixedTemperature =
                newVolume > 0.0
                    ? ((retainedVolume * workspace.temperatureKelvin[cell] + workspace.incomingEnthalpy[cell]) /
                       newVolume)
                    : workspace.temperatureKelvin[cell];
            workspace.thicknessMeters[cell] = newVolume / cellArea;
            const double ambientSkin = std::max(static_cast<double>(state.surfaceSkinTemperatureKelvin[cell]), 100.0);
            workspace.temperatureKelvin[cell] = coolLavaTemperatureRadiatively(
                mixedTemperature, ambientSkin, std::max(workspace.thicknessMeters[cell], 0.25),
                rheology.lavaDensityKilogramsPerCubicMeter, rheology.effectiveHeatCapacityJoulesPerKilogramKelvin,
                rheology.emissivity, configuration.lavaRadiativeExposedCrustFraction, substepSeconds);
        }
        elapsedSpreadSeconds += substepSeconds;
    }
    return elapsedSpreadSeconds;
}

} // namespace derivean::simulation::crustalSurface
