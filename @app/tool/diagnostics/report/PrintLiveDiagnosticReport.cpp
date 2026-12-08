#include "diagnostics/report/PrintLiveDiagnosticReport.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "planet/inspection/fn/SamplePlanetCell.hpp"
#include "math/type/Vector3Double.hpp"
#include "planet/type/PlanetCellSample.hpp"
#include "planet/type/PlanetDiagnostics.hpp"
#include "geography/fn/GeographicCoordinates.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::tool {

bool printLiveDiagnosticReport(
    const render::device::GraphicsDevice& graphicsDevice,
    const engine::world::SimulationWorldState& worldState,
    const DiagnosticsOptions& options,
    const LiveDiagnosticsStats& timing
) {
    const simulation::planet::PlanetDiagnostics finalDiagnostics = worldState.latestPlanetDiagnostics;
    double liveCourantNumber = timing.liveCourantNumber;
    if (options.jumpDurationSeconds <= 0.0) {
        liveCourantNumber = finalDiagnostics.courantFriedrichsLewyNumber;
    }
    const simulation::math::Vector3Double probeDirection =
        simulation::sphere::computeDirectionFromGeographicDegrees(options.probeLatitudeDegrees, options.probeLongitudeDegrees);
    const simulation::planet::PlanetCellSample probeSample = simulation::planet::samplePlanetAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        probeDirection
    );

    const char* backendDriverName = SDL_GetGPUDeviceDriver(graphicsDevice.deviceHandle());
    const auto activeMaterialProperties =
        simulation::material::getMaterialProperties(worldState.currentPlanetState.primaryFluidMaterial);
    const double millisecondsPerLiveSubstep =
        (timing.totalLiveSubsteps > 0ULL) ? (timing.liveRunMilliseconds / static_cast<double>(timing.totalLiveSubsteps)) : 0.0;

    std::printf("=== DeRivean GPU Production Simulation Diagnostics (%.*s on %s) ===\n",
                static_cast<int>(activeMaterialProperties.displayName.size()),
                activeMaterialProperties.displayName.data(),
                backendDriverName != nullptr ? backendDriverName : "unknown");
    std::printf("Grid: SCVT %.1f km mean spacing (%u Lloyd iters) = %u cells (%zu orthogonal edges), area max/min = %.4f, max centroid err = %.3f%%, min spacing = %.1f km\n",
                worldState.planetGrid.meanCellSpacingKilometers,
                worldState.planetGrid.lloydRelaxationIterations,
                worldState.planetGrid.totalCellCount,
                worldState.planetGrid.edges.size(),
                worldState.planetGrid.maximumToMinimumAreaRatio,
                worldState.planetGrid.maximumCentroidOffsetFraction * 100.0,
                worldState.planetGrid.minimumCellWidthMeters * 1.0e-3);
    std::printf("Timing: init = %.2f ms | live = %llu x %.4f s (%llu substeps x %.4f s) in %.2f ms (%.3f ms/substep)",
                timing.initializationMilliseconds,
                static_cast<unsigned long long>(options.liveStepCount),
                options.stepDeltaSeconds,
                static_cast<unsigned long long>(timing.totalLiveSubsteps),
                timing.executedSubstepDeltaSeconds,
                timing.liveRunMilliseconds,
                millisecondsPerLiveSubstep);
    if (options.jumpDurationDays > 0.0) {
        std::printf(" | jump +%.2f d in %.2f ms", options.jumpDurationDays, timing.jumpRunMilliseconds);
    }
    std::printf(" | elapsed = %.2f s (%.4f d)\n",
                finalDiagnostics.elapsedTimeSeconds,
                finalDiagnostics.elapsedTimeSeconds / 86400.0);
    std::printf("Mass Conservation:    M = %.6e kg | dM/M0 = %+.3e | Crust+Mantle Drift = %+.3e\n",
                finalDiagnostics.totalFluidMassKilograms,
                finalDiagnostics.relativeMassDrift,
                finalDiagnostics.relativeCrustMantleMassDrift);
    std::printf("Thermal Energy:       E = %.6e J  | Radiated = %.6e J (%.3e W) | Solar = %.6e J | Budget Drift = %+.3e\n",
                finalDiagnostics.totalThermalEnergyJoules,
                finalDiagnostics.totalRadiatedEnergyJoules,
                finalDiagnostics.instantaneousRadiatedPowerWatts,
                finalDiagnostics.totalAbsorbedSolarEnergyJoules,
                finalDiagnostics.relativeEnergyBudgetDrift);
    std::printf("Deep Interior:        Upper mantle = %.1f..%.1f K | Whole mantle mean = %.2f K"
                " | Radiogenic = %.2f TW (%.3e J) | Lid = %.2f..%.2f m"
                " | ChemCrust = %.2f m (max %.2f m, f_max = %.3f) | Relief = %.1f..%.1f m\n",
                finalDiagnostics.minimumUpperMantleTemperatureKelvin,
                finalDiagnostics.maximumUpperMantleTemperatureKelvin,
                finalDiagnostics.meanWholeMantleTemperatureKelvin,
                finalDiagnostics.instantaneousRadiogenicPowerWatts * 1.0e-12,
                finalDiagnostics.totalRadiogenicEnergyJoules,
                finalDiagnostics.minimumCrustThicknessMeters,
                finalDiagnostics.maximumCrustThicknessMeters,
                finalDiagnostics.meanChemicalCrustThicknessMeters,
                finalDiagnostics.maximumChemicalCrustThicknessMeters,
                finalDiagnostics.maximumCrustFelsicFraction,
                finalDiagnostics.minimumBedrockElevationMeters,
                finalDiagnostics.maximumBedrockElevationMeters);
    std::printf("Mechanical Energy:    E = %.6e J (KE + APE, ref z = %.1f m)\n",
                finalDiagnostics.totalMechanicalEnergyJoules,
                worldState.planetConfiguration.referenceFluidDepthMeters);
    std::printf("Depth [m]:            min = %.3f | mean = %.3f | max = %.3f\n",
                finalDiagnostics.minimumDepthMeters,
                finalDiagnostics.meanDepthMeters,
                finalDiagnostics.maximumDepthMeters);
    std::printf("Temperature [K]:      min = %.2f | mean = %.2f | max = %.2f\n",
                finalDiagnostics.minimumTemperatureKelvin,
                finalDiagnostics.meanTemperatureKelvin,
                finalDiagnostics.maximumTemperatureKelvin);
    std::printf("Flow & Stability:     final max speed = %.4f m/s | live Courant = %.4f\n",
                finalDiagnostics.maximumFlowSpeedMetersPerSecond,
                liveCourantNumber);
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

    const bool stabilityOk =
        std::isfinite(liveCourantNumber) &&
        liveCourantNumber <= worldState.planetConfiguration.maximumCourantNumber &&
        std::isfinite(finalDiagnostics.relativeMassDrift) &&
        std::isfinite(finalDiagnostics.relativeEnergyBudgetDrift);
    if (!stabilityOk) {
        std::fprintf(
            stderr,
            "[diagnostics] FAILED stability gate: Courant = %.4f (limit %.4f), dM/M0 = %+.3e, energy drift = %+.3e\n",
            liveCourantNumber,
            worldState.planetConfiguration.maximumCourantNumber,
            finalDiagnostics.relativeMassDrift,
            finalDiagnostics.relativeEnergyBudgetDrift
        );
    }
    return stabilityOk;
}

} // namespace derivean::application::tool
