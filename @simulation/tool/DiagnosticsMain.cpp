#include "material/fn/MaterialCatalog.hpp"
#include "planet/fn/AdvancePlanetContinuum.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string_view>

int main(int argumentCount, char** argumentValues) {
    using namespace derivean::simulation;

    planet::PlanetConfiguration configuration{};
    std::uint64_t stepCount = 200ULL;
    double stepDeltaSeconds = 60.0;
    std::uint32_t maximumSubstepBudget = 64U;
    double probeLatitudeDegrees = 12.0;
    double probeLongitudeDegrees = 25.0;

    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        const std::string_view argument(argumentValues[argumentIndex]);
        if (argument == "--steps" && argumentIndex + 1 < argumentCount) {
            stepCount = std::strtoull(argumentValues[++argumentIndex], nullptr, 10);
        } else if (argument == "--step-seconds" && argumentIndex + 1 < argumentCount) {
            stepDeltaSeconds = std::strtod(argumentValues[++argumentIndex], nullptr);
        } else if (argument == "--max-substeps" && argumentIndex + 1 < argumentCount) {
            maximumSubstepBudget = static_cast<std::uint32_t>(std::strtoul(argumentValues[++argumentIndex], nullptr, 10));
        } else if (argument == "--spacing-km" && argumentIndex + 1 < argumentCount) {
            configuration.targetCellSpacingKilometers = std::strtod(argumentValues[++argumentIndex], nullptr);
        } else if (argument == "--lloyd" && argumentIndex + 1 < argumentCount) {
            configuration.lloydRelaxationIterations = static_cast<std::uint32_t>(std::strtoul(argumentValues[++argumentIndex], nullptr, 10));
        } else if (argument == "--seed" && argumentIndex + 1 < argumentCount) {
            configuration.randomSeed = std::strtoull(argumentValues[++argumentIndex], nullptr, 10);
        } else if (argument == "--latitude" && argumentIndex + 1 < argumentCount) {
            probeLatitudeDegrees = std::strtod(argumentValues[++argumentIndex], nullptr);
        } else if (argument == "--longitude" && argumentIndex + 1 < argumentCount) {
            probeLongitudeDegrees = std::strtod(argumentValues[++argumentIndex], nullptr);
        }
    }

    const auto gridBuildStart = std::chrono::steady_clock::now();
    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers,
        configuration.planetRadiusMeters,
        configuration.lloydRelaxationIterations
    );
    const auto gridBuildEnd = std::chrono::steady_clock::now();
    const double gridBuildMilliseconds =
        std::chrono::duration<double, std::milli>(gridBuildEnd - gridBuildStart).count();

    planet::PlanetState state = planet::initializePlanetState(grid, configuration);
    const planet::PlanetDiagnostics initialDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, state);

    const auto startTime = std::chrono::steady_clock::now();
    std::uint64_t totalSubsteps = 0ULL;
    double totalRemainingSeconds = 0.0;
    std::uint64_t budgetExhaustedStepCount = 0ULL;
    for (std::uint64_t stepIndex = 0; stepIndex < stepCount; ++stepIndex) {
        const planet::PlanetStepMetrics metrics =
            planet::advancePlanetContinuum(grid, configuration, state, stepDeltaSeconds, maximumSubstepBudget);
        totalSubsteps += metrics.executedSubstepCount;
        totalRemainingSeconds += metrics.remainingDeltaSeconds;
        if (metrics.substepBudgetExhausted) {
            budgetExhaustedStepCount += 1ULL;
        }
    }
    const auto endTime = std::chrono::steady_clock::now();
    const double totalMilliseconds =
        std::chrono::duration<double, std::milli>(endTime - startTime).count();
    const double microsecondsPerSubstep =
        totalSubsteps > 0ULL ? (totalMilliseconds * 1000.0) / static_cast<double>(totalSubsteps) : 0.0;

    const planet::PlanetDiagnostics finalDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, state);
    const math::Vector3Double probeDirection =
        sphere::computeDirectionFromGeographicDegrees(probeLatitudeDegrees, probeLongitudeDegrees);
    const planet::PlanetCellSample probeSample =
        planet::samplePlanetAtDirection(grid, configuration, state, probeDirection);

    const auto activeMaterialProperties = material::getMaterialProperties(state.primaryFluidMaterial);
    std::printf("=== DeRivean Slice 0: Global Continuum Diagnostics (%.*s on SCVT Voronoi) ===\n",
                static_cast<int>(activeMaterialProperties.displayName.size()),
                activeMaterialProperties.displayName.data());
    std::printf("Grid: SCVT %.1f km mean spacing (%u Lloyd iters, built in %.2f ms) = %u cells (%zu orthogonal edges), area max/min = %.4f, max centroid err = %.3f%%, min spacing = %.1f km\n",
                grid.meanCellSpacingKilometers,
                grid.lloydRelaxationIterations,
                gridBuildMilliseconds,
                grid.totalCellCount,
                grid.edges.size(),
                grid.maximumToMinimumAreaRatio,
                grid.maximumCentroidOffsetFraction * 100.0,
                grid.minimumCellWidthMeters * 1.0e-3);
    std::printf("Run: requested %llu x %.1f s = %.1f s | executed %.1f s (%.2f h) | remaining %.1f s (%llu budget-capped calls), %llu substeps in %.2f ms (%.1f us/substep)\n",
                static_cast<unsigned long long>(stepCount),
                stepDeltaSeconds,
                static_cast<double>(stepCount) * stepDeltaSeconds,
                finalDiagnostics.elapsedTimeSeconds,
                finalDiagnostics.elapsedTimeSeconds / 3600.0,
                totalRemainingSeconds,
                static_cast<unsigned long long>(budgetExhaustedStepCount),
                static_cast<unsigned long long>(totalSubsteps),
                totalMilliseconds,
                microsecondsPerSubstep);
    std::printf("Mass Conservation:    M = %.6e kg | dM/M0 = %+.3e\n",
                finalDiagnostics.totalFluidMassKilograms,
                finalDiagnostics.relativeMassDrift);
    std::printf("Thermal Energy:       E = %.6e J  | Radiated = %.6e J (%.3e W) | Budget Drift = %+.3e\n",
                finalDiagnostics.totalThermalEnergyJoules,
                finalDiagnostics.totalRadiatedEnergyJoules,
                finalDiagnostics.instantaneousRadiatedPowerWatts,
                finalDiagnostics.relativeEnergyBudgetDrift);
    std::printf("Deep Interior:        T_mantle = %.1f..%.1f K (mean %.2f K) | Radiogenic = %.2f TW (%.3e J) | Crust = %.2f..%.2f m (mean %.2f m) | q_geo = %.4f W/m^2\n",
                finalDiagnostics.minimumMantleTemperatureKelvin,
                finalDiagnostics.maximumMantleTemperatureKelvin,
                finalDiagnostics.meanMantleTemperatureKelvin,
                finalDiagnostics.instantaneousRadiogenicPowerWatts * 1.0e-12,
                finalDiagnostics.totalRadiogenicEnergyJoules,
                finalDiagnostics.minimumCrustThicknessMeters,
                finalDiagnostics.maximumCrustThicknessMeters,
                finalDiagnostics.meanCrustThicknessMeters,
                finalDiagnostics.meanBasalGeothermalFluxWattsPerSquareMeter);
    std::printf("Mechanical Energy:    E_init = %.6e J -> E_final = %.6e J (ratio = %.6f)\n",
                initialDiagnostics.totalMechanicalEnergyJoules,
                finalDiagnostics.totalMechanicalEnergyJoules,
                initialDiagnostics.totalMechanicalEnergyJoules > 0.0
                    ? finalDiagnostics.totalMechanicalEnergyJoules / initialDiagnostics.totalMechanicalEnergyJoules
                    : 1.0);
    std::printf("Depth [m]:            min = %.3f | mean = %.3f | max = %.3f\n",
                finalDiagnostics.minimumDepthMeters,
                finalDiagnostics.meanDepthMeters,
                finalDiagnostics.maximumDepthMeters);
    std::printf("Temperature [K]:      min = %.2f | mean = %.2f | max = %.2f\n",
                finalDiagnostics.minimumTemperatureKelvin,
                finalDiagnostics.meanTemperatureKelvin,
                finalDiagnostics.maximumTemperatureKelvin);
    std::printf("Flow & Stability:     max speed = %.4f m/s | Courant = %.4f\n",
                finalDiagnostics.maximumFlowSpeedMetersPerSecond,
                finalDiagnostics.courantFriedrichsLewyNumber);
    std::printf("\nProbe (lat %.2f deg, lon %.2f deg) -> Voronoi cell %u (%u-gon):\n",
                probeSample.latitudeDegrees,
                probeSample.longitudeDegrees,
                probeSample.cellIndex,
                static_cast<unsigned int>(probeSample.polygonVertexCount));
    std::printf("  Depth = %.3f m (offset %+.3f m, dh/dt = %+.4e m/s)\n",
                probeSample.fluidDepthMeters,
                probeSample.surfaceElevationOffsetMeters,
                probeSample.depthRateMetersPerSecond);
    std::printf("  Temperature = %.2f K (dT/dt = %+.4e K/s) | Density = %.1f kg/m^3 | Viscosity = %.4f Pa*s\n",
                probeSample.temperatureKelvin,
                probeSample.temperatureRateKelvinPerSecond,
                probeSample.densityKilogramsPerCubicMeter,
                probeSample.viscosityPascalSeconds);
    std::printf("  Velocity = %.4f m/s (East %+.4f, North %+.4f)\n",
                probeSample.flowSpeedMetersPerSecond,
                probeSample.flowEastMetersPerSecond,
                probeSample.flowNorthMetersPerSecond);
    return 0;
}
