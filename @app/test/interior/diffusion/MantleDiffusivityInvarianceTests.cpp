// The same thermal perturbation across mesh sizes and timestep choices checks physical diffusivity and heat conservation (422 lines).
#include "interior/diffusion/DiffusionChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::diffusion {

// 11. Regression (#140): Physical mantle diffusivity must remain invariant across geological step lengths
//     (1x1000y vs 10x100y vs monthly), configured diffusivity values (160 vs 80 m^2/s), and SCVT grid
//     resolutions (440 km / 220 km / 110 km), conserving area-weighted heat and preserving coupled
//     screened-Helmholtz broad lateral inhibition without artificial diffusivity capping.
bool verifyMantleDiffusivityInvariance(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    constexpr double kJulianYearSeconds = 365.25 * 86400.0;
    constexpr double kDeepEpochStartSeconds = 10000.0 * kJulianYearSeconds;
    constexpr double kMillenniumSeconds = 1000.0 * kJulianYearSeconds;
    constexpr double kCenturySeconds = 100.0 * kJulianYearSeconds;

    auto configurePureMantleDiffusionWorld = [&](
        double targetSpacingKilometers,
        double upperDiffusivitySquareMetersPerSecond,
        double lowerDiffusivitySquareMetersPerSecond,
        double broadDiffusivitySquareMetersPerSecond
    ) -> engine::world::SimulationWorldState {
        engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(42ULL);
        if (std::abs(targetSpacingKilometers - world.planetGrid.targetCellSpacingKilometers) > 1.0) {
            world.planetConfiguration.targetCellSpacingKilometers = targetSpacingKilometers;
            world.planetGrid = sphere::buildVoronoiSphereGrid(
                targetSpacingKilometers,
                world.planetConfiguration.planetRadiusMeters,
                world.planetConfiguration.lloydRelaxationIterations
            );
            world.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
                world.planetGrid, world.surfaceAnchor.anchorDirection
            );
        }
        world.planetConfiguration.surfaceGravityMetersPerSecondSquared = 0.0;
        world.planetConfiguration.enableRadiativeCoolingToSpace = false;
        world.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;

        auto& interiorConfiguration = world.planetConfiguration.interiorConfiguration;
        interiorConfiguration.enableInteriorGeothermalHeat = true;
        interiorConfiguration.enableRadiogenicDecay = false;
        interiorConfiguration.enableCrustalGrowth = false;
        interiorConfiguration.enableMantleConvectionAndPlumes = true;
        interiorConfiguration.enableDifferentiationAndIsostasy = false;
        interiorConfiguration.crustThermalConductivityWattsPerMeterKelvin = 0.0;
        interiorConfiguration.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin = 0.0;
        interiorConfiguration.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 0.0;
        interiorConfiguration.upperMantleInitialTemperatureOffsetKelvin = 0.0;
        interiorConfiguration.initialMantlePerturbationRmsKelvin = 0.0;
        interiorConfiguration.upperMantleLateralDiffusivitySquareMetersPerSecond =
            upperDiffusivitySquareMetersPerSecond;
        interiorConfiguration.lowerMantleLateralDiffusivitySquareMetersPerSecond =
            lowerDiffusivitySquareMetersPerSecond;
        interiorConfiguration.broadInhibitionDiffusivitySquareMetersPerSecond =
            broadDiffusivitySquareMetersPerSecond;

        world.initialPlanetState = planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
        std::fill(
            world.initialPlanetState.mantleTemperatureDeltaKelvin.begin(),
            world.initialPlanetState.mantleTemperatureDeltaKelvin.end(),
            0.0
        );
        std::fill(
            world.initialPlanetState.lowerMantleTemperatureDeltaKelvin.begin(),
            world.initialPlanetState.lowerMantleTemperatureDeltaKelvin.end(),
            0.0
        );
        std::fill(
            world.initialPlanetState.broadUpperMantleDeltaKelvin.begin(),
            world.initialPlanetState.broadUpperMantleDeltaKelvin.end(),
            0.0
        );
        world.currentPlanetState = world.initialPlanetState;
        world.isSimulationPaused = true;
        engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
        return world;
    };

    auto computeAreaWeightedIntegral = [](
        const sphere::VoronoiSphereGrid& grid,
        const std::vector<double>& fieldValues
    ) -> double {
        double integralSum = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            integralSum += grid.cellAreasSquareMeters[cellIndex] * fieldValues[cellIndex];
        }
        return integralSum;
    };

    auto runPlanetOnlyWarpSequence = [&](
        engine::world::SimulationWorldState& world,
        double startSeconds,
        double totalDurationYears
    ) -> bool {
        world.elapsedSimulationSeconds = startSeconds;
        world.initialPlanetState.elapsedTimeSeconds = startSeconds;
        world.currentPlanetState = world.initialPlanetState;
        render::simulation::GpuSimulationEngine diffusionEngine;
        if (!diffusionEngine.initialize(graphicsDevice, world)) {
            return false;
        }
        advancePlanetOnlyWarpYears(graphicsDevice, diffusionEngine, world, totalDurationYears);
        const bool synced = diffusionEngine.syncCurrentPlanetStateBlocking(world);
        diffusionEngine.shutdown();
        return synced;
    };

    auto runJumpSequence = [&](
        engine::world::SimulationWorldState& world,
        double startSeconds,
        std::uint32_t jumpCount,
        double singleJumpDurationSeconds
    ) -> bool {
        world.elapsedSimulationSeconds = startSeconds;
        world.initialPlanetState.elapsedTimeSeconds = startSeconds;
        world.currentPlanetState = world.initialPlanetState;
        render::simulation::GpuSimulationEngine diffusionEngine;
        if (!diffusionEngine.initialize(graphicsDevice, world)) {
            return false;
        }
        for (std::uint32_t jumpIndex = 0U; jumpIndex < jumpCount; ++jumpIndex) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            diffusionEngine.dispatchRadiativeTimeJump(commandBuffer, world, singleJumpDurationSeconds);
            SDL_SubmitGPUCommandBuffer(commandBuffer);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const bool synced = diffusionEngine.syncCurrentPlanetStateBlocking(world);
        diffusionEngine.shutdown();
        return synced;
    };

    // 11a. Exact #140 reproduction on default 110 km SCVT grid: +100 K lower-mantle single-cell anomaly,
    //      t = 10,000 -> 11,000 y, 1x1000y vs 10x100y at 160 m^2/s and diffusivity scaling 160 -> 80 m^2/s.
    constexpr std::uint32_t kAnomalyCellIndex = 0U;
    constexpr double kInitialAnomalyKelvin = 100.0;

    engine::world::SimulationWorldState singleMillenniumWorld =
        configurePureMantleDiffusionWorld(110.0, 0.0, 160.0, 0.0);
    singleMillenniumWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin[kAnomalyCellIndex] =
        kInitialAnomalyKelvin;
    const double initialHeatIntegral = computeAreaWeightedIntegral(
        singleMillenniumWorld.planetGrid,
        singleMillenniumWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin
    );

    engine::world::SimulationWorldState tenCenturiesWorld =
        configurePureMantleDiffusionWorld(110.0, 0.0, 160.0, 0.0);
    tenCenturiesWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin[kAnomalyCellIndex] =
        kInitialAnomalyKelvin;
    engine::world::SimulationWorldState halfDiffusivityWorld =
        configurePureMantleDiffusionWorld(110.0, 0.0, 80.0, 0.0);
    halfDiffusivityWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin[kAnomalyCellIndex] =
        kInitialAnomalyKelvin;

    if (!runJumpSequence(singleMillenniumWorld, kDeepEpochStartSeconds, 1U, kMillenniumSeconds) ||
        !runJumpSequence(tenCenturiesWorld, kDeepEpochStartSeconds, 10U, kCenturySeconds) ||
        !runJumpSequence(halfDiffusivityWorld, kDeepEpochStartSeconds, 1U, kMillenniumSeconds)) {
        return false;
    }

    const double singleMillenniumPeakKelvin =
        singleMillenniumWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin[kAnomalyCellIndex];
    const double tenCenturiesPeakKelvin =
        tenCenturiesWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin[kAnomalyCellIndex];
    const double halfDiffusivityPeakKelvin =
        halfDiffusivityWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin[kAnomalyCellIndex];

    double maximumPointwiseStepDifferenceKelvin = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < singleMillenniumWorld.planetGrid.totalCellCount; ++cellIndex) {
        maximumPointwiseStepDifferenceKelvin = std::max(
            maximumPointwiseStepDifferenceKelvin,
            std::abs(
                singleMillenniumWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin[cellIndex] -
                tenCenturiesWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin[cellIndex]
            )
        );
    }

    const double singleMillenniumConservationDrift =
        std::abs(
            computeAreaWeightedIntegral(
                singleMillenniumWorld.planetGrid,
                singleMillenniumWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
            ) - initialHeatIntegral
        ) / std::max(std::abs(initialHeatIntegral), 1.0);
    const double tenCenturiesConservationDrift =
        std::abs(
            computeAreaWeightedIntegral(
                tenCenturiesWorld.planetGrid,
                tenCenturiesWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
            ) - initialHeatIntegral
        ) / std::max(std::abs(initialHeatIntegral), 1.0);
    const double halfDiffusivityConservationDrift =
        std::abs(
            computeAreaWeightedIntegral(
                halfDiffusivityWorld.planetGrid,
                halfDiffusivityWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
            ) - initialHeatIntegral
        ) / std::max(std::abs(initialHeatIntegral), 1.0);

    const double peakStepRelativeDifference =
        std::abs(singleMillenniumPeakKelvin - tenCenturiesPeakKelvin) /
        std::max(std::abs(tenCenturiesPeakKelvin), 1.0e-12);
    const double halfToFullDiffusivityPeakRatio =
        halfDiffusivityPeakKelvin / std::max(singleMillenniumPeakKelvin, 1.0e-12);

    // Analytic spherical-harmonic Dirac-delta peak on S^2: (A_0 * dT_0 / (4*pi*R^2)) * sum_{l>=0} (2l+1) exp(-kappa*l*(l+1)*t/R^2).
    const double planetRadiusMeters = singleMillenniumWorld.planetConfiguration.planetRadiusMeters;
    double analyticSphericalSum160 = 0.0;
    double analyticSphericalSum80 = 0.0;
    for (int degree = 0; degree <= 40; ++degree) {
        const double eigenvalue =
            static_cast<double>(degree * (degree + 1)) / (planetRadiusMeters * planetRadiusMeters);
        const double multiplicity = static_cast<double>(2 * degree + 1);
        analyticSphericalSum160 += multiplicity * std::exp(-160.0 * eigenvalue * kMillenniumSeconds);
        analyticSphericalSum80 += multiplicity * std::exp(-80.0 * eigenvalue * kMillenniumSeconds);
    }
    const double initialCellAreaFraction =
        singleMillenniumWorld.planetGrid.cellAreasSquareMeters[kAnomalyCellIndex] /
        singleMillenniumWorld.planetGrid.totalSurfaceAreaSquareMeters;
    const double analyticPeak160Kelvin = kInitialAnomalyKelvin * initialCellAreaFraction * analyticSphericalSum160;
    const double analyticPeak80Kelvin = kInitialAnomalyKelvin * initialCellAreaFraction * analyticSphericalSum80;
    const double analyticPeak160RelativeError =
        std::abs(singleMillenniumPeakKelvin - analyticPeak160Kelvin) / std::max(analyticPeak160Kelvin, 1.0e-12);
    const double analyticPeak80RelativeError =
        std::abs(halfDiffusivityPeakKelvin - analyticPeak80Kelvin) / std::max(analyticPeak80Kelvin, 1.0e-12);

    // 11b. Multi-resolution (440 km / 220 km / 110 km) and multi-step-length (1x1000y vs 10x100y vs 1200x1mo)
    //      verification against exact spherical harmonic Y_2^0 decay exp(-6 * kappa * t / R^2).
    const double resolutionSpacingsKilometers[3] = {440.0, 220.0, 110.0};
    double maximumResolutionAnalyticError = 0.0;
    double maximumResolutionStepDifference = 0.0;
    double maximumResolutionConservationDrift = 0.0;
    const double expectedMillenniumModeDecay =
        std::exp(-6.0 * 160.0 * kMillenniumSeconds / (planetRadiusMeters * planetRadiusMeters));
    const double expectedCenturyModeDecay =
        std::exp(-6.0 * 160.0 * kCenturySeconds / (planetRadiusMeters * planetRadiusMeters));

    auto measureLegendreTwoAmplitude = [](
        const sphere::VoronoiSphereGrid& grid,
        const std::vector<double>& fieldValues
    ) -> double {
        double numerator = 0.0;
        double denominator = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const double coordinateY = grid.cellDirections[cellIndex].coordinateY;
            const double modeValue = 0.5 * (3.0 * coordinateY * coordinateY - 1.0);
            const double area = grid.cellAreasSquareMeters[cellIndex];
            numerator += area * fieldValues[cellIndex] * modeValue;
            denominator += area * modeValue * modeValue;
        }
        return (denominator > 0.0) ? (numerator / denominator) : 0.0;
    };

    for (double spacingKilometers : resolutionSpacingsKilometers) {
        engine::world::SimulationWorldState resolutionSingleWorld =
            configurePureMantleDiffusionWorld(spacingKilometers, 0.0, 160.0, 0.0);
        const auto& grid = resolutionSingleWorld.planetGrid;
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const double coordinateY = grid.cellDirections[cellIndex].coordinateY;
            resolutionSingleWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin[cellIndex] =
                50.0 * 0.5 * (3.0 * coordinateY * coordinateY - 1.0);
        }
        const double initialModeAmplitude = measureLegendreTwoAmplitude(
            grid, resolutionSingleWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin
        );
        const double initialModeHeatIntegral = computeAreaWeightedIntegral(
            grid, resolutionSingleWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin
        );
        engine::world::SimulationWorldState resolutionChunkedWorld =
            configurePureMantleDiffusionWorld(spacingKilometers, 0.0, 160.0, 0.0);
        engine::world::SimulationWorldState resolutionMonthlyWorld =
            configurePureMantleDiffusionWorld(spacingKilometers, 0.0, 160.0, 0.0);
        resolutionChunkedWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin =
            resolutionSingleWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin;
        resolutionMonthlyWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin =
            resolutionSingleWorld.initialPlanetState.lowerMantleTemperatureDeltaKelvin;

        if (!runJumpSequence(resolutionSingleWorld, kDeepEpochStartSeconds, 1U, kMillenniumSeconds) ||
            !runJumpSequence(resolutionChunkedWorld, kDeepEpochStartSeconds, 10U, kCenturySeconds) ||
            !runPlanetOnlyWarpSequence(resolutionMonthlyWorld, 0.0, 100.0)) {
            return false;
        }

        const double singleAmplitude = measureLegendreTwoAmplitude(
            grid, resolutionSingleWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
        );
        const double chunkedAmplitude = measureLegendreTwoAmplitude(
            grid, resolutionChunkedWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
        );
        const double monthlyAmplitude = measureLegendreTwoAmplitude(
            grid, resolutionMonthlyWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
        );

        const double expectedSingleAmplitude = initialModeAmplitude * expectedMillenniumModeDecay;
        const double expectedMonthlyAmplitude = initialModeAmplitude * expectedCenturyModeDecay;
        maximumResolutionAnalyticError = std::max(
            maximumResolutionAnalyticError,
            std::abs(singleAmplitude - expectedSingleAmplitude) / std::max(std::abs(expectedSingleAmplitude), 1.0e-12)
        );
        maximumResolutionAnalyticError = std::max(
            maximumResolutionAnalyticError,
            std::abs(monthlyAmplitude - expectedMonthlyAmplitude) / std::max(std::abs(expectedMonthlyAmplitude), 1.0e-12)
        );
        maximumResolutionStepDifference = std::max(
            maximumResolutionStepDifference,
            std::abs(singleAmplitude - chunkedAmplitude) / std::max(std::abs(chunkedAmplitude), 1.0e-12)
        );
        const double finalHeatIntegral = computeAreaWeightedIntegral(
            grid, resolutionSingleWorld.currentPlanetState.lowerMantleTemperatureDeltaKelvin
        );
        const double normalizedDrift =
            std::abs(finalHeatIntegral - initialModeHeatIntegral) /
            (grid.totalSurfaceAreaSquareMeters * 50.0);
        maximumResolutionConservationDrift = std::max(maximumResolutionConservationDrift, normalizedDrift);
    }

    // 11c. Coupled Turing broad-inhibition lateral diffusion + Helmholtz relaxation step invariance
    //      (1x1000y vs 10x100y at default kappa_u=0.25, kappa_b=220, L_broad=1000 km on Y_2^0 mode).
    engine::world::SimulationWorldState broadSingleWorld =
        configurePureMantleDiffusionWorld(220.0, 0.25, 0.0, 220.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < broadSingleWorld.planetGrid.totalCellCount; ++cellIndex) {
        const double coordinateY = broadSingleWorld.planetGrid.cellDirections[cellIndex].coordinateY;
        broadSingleWorld.initialPlanetState.mantleTemperatureDeltaKelvin[cellIndex] =
            40.0 * 0.5 * (3.0 * coordinateY * coordinateY - 1.0);
        broadSingleWorld.initialPlanetState.broadUpperMantleDeltaKelvin[cellIndex] = 0.0;
    }
    engine::world::SimulationWorldState broadChunkedWorld =
        configurePureMantleDiffusionWorld(220.0, 0.25, 0.0, 220.0);
    broadChunkedWorld.initialPlanetState.mantleTemperatureDeltaKelvin =
        broadSingleWorld.initialPlanetState.mantleTemperatureDeltaKelvin;
    broadChunkedWorld.initialPlanetState.broadUpperMantleDeltaKelvin =
        broadSingleWorld.initialPlanetState.broadUpperMantleDeltaKelvin;
    if (!runJumpSequence(broadSingleWorld, kDeepEpochStartSeconds, 1U, kMillenniumSeconds) ||
        !runJumpSequence(broadChunkedWorld, kDeepEpochStartSeconds, 10U, kCenturySeconds)) {
        return false;
    }
    const double broadSingleAmplitude = measureLegendreTwoAmplitude(
        broadSingleWorld.planetGrid, broadSingleWorld.currentPlanetState.broadUpperMantleDeltaKelvin
    );
    const double broadChunkedAmplitude = measureLegendreTwoAmplitude(
        broadChunkedWorld.planetGrid, broadChunkedWorld.currentPlanetState.broadUpperMantleDeltaKelvin
    );
    const double upperSingleAmplitude = measureLegendreTwoAmplitude(
        broadSingleWorld.planetGrid, broadSingleWorld.currentPlanetState.mantleTemperatureDeltaKelvin
    );
    const double broadToUpperRatio = broadSingleAmplitude / std::max(std::abs(upperSingleAmplitude), 1.0e-12);
    const double expectedScreenedHelmholtzRatio =
        1.0 / (1.0 + 6.0 * std::pow(1.0e6 / planetRadiusMeters, 2.0));
    const double broadStepRelativeDifference =
        std::abs(broadSingleAmplitude - broadChunkedAmplitude) /
        std::max(std::abs(broadChunkedAmplitude), 1.0e-12);

    const bool issue140Passed =
        (singleMillenniumPeakKelvin > 0.015 && singleMillenniumPeakKelvin < 0.030) &&
        (peakStepRelativeDifference < 1.0e-2) &&
        (maximumPointwiseStepDifferenceKelvin < 5.0e-4) &&
        (analyticPeak160RelativeError < 5.0e-2) &&
        (analyticPeak80RelativeError < 5.0e-2) &&
        (halfToFullDiffusivityPeakRatio > 1.85 && halfToFullDiffusivityPeakRatio < 2.15) &&
        (singleMillenniumConservationDrift < 1.0e-9) &&
        (tenCenturiesConservationDrift < 1.0e-9) &&
        (halfDiffusivityConservationDrift < 1.0e-9) &&
        (maximumResolutionAnalyticError < 1.0e-2) &&
        (maximumResolutionStepDifference < 5.0e-4) &&
        (maximumResolutionConservationDrift < 1.0e-9) &&
        (broadStepRelativeDifference < 1.0e-3) &&
        (std::abs(broadToUpperRatio - expectedScreenedHelmholtzRatio) < 2.0e-2);

    std::printf(
        "[test-gpu] #140 mantle diffusivity invariance: spike160(1x1ky=%.5fK vs 10x100y=%.5fK analytic=%.5fK rel=%.2e maxDiff=%.2eK) | "
        "spike80=%.5fK(analytic=%.5fK ratio=%.3f) | consDrift=%.2e/%.2e/%.2e | "
        "multiRes(440/220/110km analyticErr=%.2e stepDiff=%.2e cons=%.2e) | "
        "broadHelmholtz(ratio=%.4f exp=%.4f stepDiff=%.2e)\n",
        singleMillenniumPeakKelvin,
        tenCenturiesPeakKelvin,
        analyticPeak160Kelvin,
        peakStepRelativeDifference,
        maximumPointwiseStepDifferenceKelvin,
        halfDiffusivityPeakKelvin,
        analyticPeak80Kelvin,
        halfToFullDiffusivityPeakRatio,
        singleMillenniumConservationDrift,
        tenCenturiesConservationDrift,
        halfDiffusivityConservationDrift,
        maximumResolutionAnalyticError,
        maximumResolutionStepDifference,
        maximumResolutionConservationDrift,
        broadToUpperRatio,
        expectedScreenedHelmholtzRatio,
        broadStepRelativeDifference
    );
    if (!issue140Passed) {
        std::fprintf(stderr, "[test-gpu] FAILED (#140 mantle diffusivity invariance)\n");
        return false;
    }
    return true;
}

} // namespace derivean::application::test::interior::diffusion
