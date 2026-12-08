// The phased thermal exchange fixture shares a budget and independently calculated heat transfer across thermal regimes (608 lines).
#include "interior/conduction/ConductionChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::conduction {

// 12. Regression (#141): Piecewise enthalpy-regime geothermal exchange across isothermal melting/freezing
//     plateaus (Water/Ice), finite-width silicate melting intervals (Peridotite), multi-regime phase crossings
//     in both heating and cooling directions, finite mantle heat capacity, surface-domain parity, and exact
//     two-way energy conservation (Voller, Cross & Markatos 1987).
bool verifyPiecewiseGeothermalExchange(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    constexpr double kJulianMonthSeconds = (365.25 * 86400.0) / 12.0;

    auto configureIsolatedGeothermalWorld = [&](
        material::MaterialIdentifier primaryFluidMaterial,
        double columnDepthMeters,
        double initialSpecificEnthalpyEquivalentKelvin,
        double initialMantleTemperatureKelvin,
        double minimumMantleTemperatureKelvin,
        double conductanceWattsPerSquareMeterKelvin,
        double mantleEffectiveThermalThicknessMeters
    ) -> engine::world::SimulationWorldState {
        engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(141ULL);
        worldState.planetConfiguration.targetCellSpacingKilometers = 440.0;
        worldState.planetConfiguration.lloydRelaxationIterations = 8U;
        worldState.planetConfiguration.primaryFluidMaterial = primaryFluidMaterial;
        worldState.planetConfiguration.referenceFluidDepthMeters = columnDepthMeters;
        worldState.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        worldState.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        worldState.planetConfiguration.minimumTemperatureKelvin = 100.0;
        worldState.planetConfiguration.maximumTemperatureKelvin = 3500.0;
        worldState.planetConfiguration.enableRadiativeCoolingToSpace = false;
        worldState.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;

        auto& interiorConfiguration = worldState.planetConfiguration.interiorConfiguration;
        interiorConfiguration.enableInteriorGeothermalHeat = true;
        interiorConfiguration.enableRadiogenicDecay = false;
        interiorConfiguration.enableCrustalGrowth = false;
        interiorConfiguration.enableMantleConvectionAndPlumes = false;
        interiorConfiguration.enableDifferentiationAndIsostasy = false;
        interiorConfiguration.crustThermalConductivityWattsPerMeterKelvin = conductanceWattsPerSquareMeterKelvin;
        interiorConfiguration.convectiveBoundaryLayerMinimumThicknessMeters = 1.0;
        interiorConfiguration.initialCrustThicknessMeters = 0.0;
        interiorConfiguration.initialMantlePotentialTemperatureKelvin = initialMantleTemperatureKelvin;
        interiorConfiguration.minimumMantleTemperatureKelvin = minimumMantleTemperatureKelvin;
        if (mantleEffectiveThermalThicknessMeters > 0.0) {
            interiorConfiguration.mantleEffectiveThermalThicknessMeters = mantleEffectiveThermalThicknessMeters;
        }

        worldState.planetGrid = sphere::buildVoronoiSphereGrid(
            worldState.planetConfiguration.targetCellSpacingKilometers,
            worldState.planetConfiguration.planetRadiusMeters,
            worldState.planetConfiguration.lloydRelaxationIterations
        );
        worldState.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
            worldState.planetGrid, worldState.surfaceAnchor.anchorDirection
        );
        worldState.initialPlanetState =
            planet::initializePlanetState(worldState.planetGrid, worldState.planetConfiguration);

        const material::MaterialIdentifier thermodynamicMaterial =
            material::resolveThermodynamicMaterialIdentifier(primaryFluidMaterial);
        const auto thermodynamicProperties = material::getMaterialProperties(thermodynamicMaterial);
        const auto equilibriumState = material::equilibratePhaseFromEnthalpy(
            initialSpecificEnthalpyEquivalentKelvin, thermodynamicMaterial
        );
        const double volumetricHeatCapacity =
            thermodynamicProperties.referenceDensityKilogramsPerCubicMeter *
            thermodynamicProperties.specificHeatCapacityJoulesPerKilogramKelvin;
        double totalDepthEnthalpyVolume = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < worldState.planetGrid.totalCellCount; ++cellIndex) {
            worldState.initialPlanetState.fluidDepthMeters[cellIndex] = columnDepthMeters;
            worldState.initialPlanetState.depthTemperatureProduct[cellIndex] =
                columnDepthMeters * initialSpecificEnthalpyEquivalentKelvin;
            worldState.initialPlanetState.temperatureKelvin[cellIndex] = equilibriumState.temperatureKelvin;
            worldState.initialPlanetState.solidFraction[cellIndex] = equilibriumState.solidFraction;
            worldState.initialPlanetState.cellMaterialIdentifiers[cellIndex] =
                equilibriumState.effectiveMaterialIdentifier;
            worldState.initialPlanetState.crustThicknessMeters[cellIndex] = 0.0;
            worldState.initialPlanetState.mantleTemperatureDeltaKelvin[cellIndex] = 0.0;
            totalDepthEnthalpyVolume +=
                worldState.planetGrid.cellAreasSquareMeters[cellIndex] *
                columnDepthMeters * initialSpecificEnthalpyEquivalentKelvin;
        }
        worldState.initialPlanetState.initialTotalThermalEnergyJoules =
            totalDepthEnthalpyVolume * volumetricHeatCapacity;
        worldState.currentPlanetState = worldState.initialPlanetState;
        worldState.isSimulationPaused = true;
        engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);
        return worldState;
    };

    auto runGeothermalJumpSteps = [&](
        engine::world::SimulationWorldState& worldState,
        std::uint32_t jumpStepCount,
        double singleStepDurationSeconds
    ) -> bool {
        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }
        for (std::uint32_t stepIndex = 0U; stepIndex < jumpStepCount; ++stepIndex) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            simulationEngine.dispatchRadiativeTimeJump(commandBuffer, worldState, singleStepDurationSeconds);
            SDL_SubmitGPUCommandBuffer(commandBuffer);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const bool synced = simulationEngine.syncCurrentPlanetStateBlocking(worldState);
        simulationEngine.shutdown();
        return synced;
    };

    // 12a. Exact #141 Water isothermal plateau reproduction:
    //      1 m Water, 50% ice at 273.15 K, mantle 274 K, conductance 3 W/(m^2*K), 1 Julian month.
    //      Analytic: 6.706 MJ/m^2 transferred, 47.985% ice remaining, 273.15 K unchanged.
    const auto waterProperties = material::getMaterialProperties(material::MaterialIdentifier::Water);
    const double waterSolidusEnthalpy =
        material::computeSolidusSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Water);
    const double waterLiquidusEnthalpy =
        material::computeLiquidusSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Water);
    const double waterHalfIceEnthalpy = 0.5 * (waterSolidusEnthalpy + waterLiquidusEnthalpy);
    const double waterVolumetricHeatCapacity =
        waterProperties.referenceDensityKilogramsPerCubicMeter *
        waterProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const double waterTotalLatentJoulesPerSquareMeter =
        1.0 * waterProperties.referenceDensityKilogramsPerCubicMeter *
        waterProperties.latentHeatFusionJoulesPerKilogram;

    engine::world::SimulationWorldState waterSingleStepWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Water, 1.0, waterHalfIceEnthalpy, 274.0, 200.0, 3.0, -1.0
    );
    engine::world::SimulationWorldState waterTwoHalfMonthWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Water, 1.0, waterHalfIceEnthalpy, 274.0, 200.0, 3.0, -1.0
    );
    engine::world::SimulationWorldState waterThirtyTwoStepWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Water, 1.0, waterHalfIceEnthalpy, 274.0, 200.0, 3.0, -1.0
    );
    if (!runGeothermalJumpSteps(waterSingleStepWorld, 1U, kJulianMonthSeconds) ||
        !runGeothermalJumpSteps(waterTwoHalfMonthWorld, 2U, 0.5 * kJulianMonthSeconds) ||
        !runGeothermalJumpSteps(waterThirtyTwoStepWorld, 32U, kJulianMonthSeconds / 32.0)) {
        return false;
    }

    // Also verify landed SurfaceVoxels D0 parity on the exact #141 Water plateau fixture.
    engine::world::SimulationWorldState waterSurfaceWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Water, 1.0, waterHalfIceEnthalpy, 274.0, 200.0, 3.0, -1.0
    );
    engine::world::switchActiveViewMode(waterSurfaceWorld, engine::camera::ViewMode::SurfaceVoxels);
    double surfaceCenterTransferredMegajoulesPerSquareMeter = 0.0;
    double surfaceCenterSolidFraction = 0.0;
    double surfaceCenterTemperatureKelvin = 0.0;
    {
        render::simulation::GpuSimulationEngine surfaceSimulationEngine;
        if (!surfaceSimulationEngine.initialize(graphicsDevice, waterSurfaceWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            surfaceSimulationEngine.dispatchRadiativeTimeJump(commandBuffer, waterSurfaceWorld, kJulianMonthSeconds);
            SDL_SubmitGPUCommandBuffer(commandBuffer);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates;
        const bool downloaded = surfaceSimulationEngine.downloadActiveSurfaceStates(surfaceStates);
        surfaceSimulationEngine.shutdown();
        if (!downloaded) {
            return false;
        }
        const auto& centerCell = surfaceStates[flatSurfaceIndex(0U, 256U, 256U)];
        const double centerSpecificEnthalpy =
            (static_cast<double>(centerCell.depthTemperatureProduct) +
             static_cast<double>(centerCell.depthTemperatureProductLow)) /
            std::max(static_cast<double>(centerCell.fluidDepthMeters), 1.0e-3);
        surfaceCenterTransferredMegajoulesPerSquareMeter =
            ((centerSpecificEnthalpy - waterHalfIceEnthalpy) * waterVolumetricHeatCapacity) * 1.0e-6;
        surfaceCenterSolidFraction = static_cast<double>(centerCell.solidFraction);
        surfaceCenterTemperatureKelvin = static_cast<double>(centerCell.temperatureKelvin);
    }

    const double defaultMantleArealHeatCapacity =
        simulation::interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(
            waterSingleStepWorld.planetConfiguration.interiorConfiguration
        );
    const double analyticWaterExchangeJoulesPerSquareMeter =
        defaultMantleArealHeatCapacity * (274.0 - 273.15) *
        (-std::expm1((-3.0 * kJulianMonthSeconds) / defaultMantleArealHeatCapacity));
    const double analyticWaterExchangeMegajoulesPerSquareMeter =
        analyticWaterExchangeJoulesPerSquareMeter * 1.0e-6;
    const double analyticWaterRemainingIceFraction =
        0.5 - (analyticWaterExchangeJoulesPerSquareMeter / waterTotalLatentJoulesPerSquareMeter);

    auto measureMeanTransferredMegajoulesPerSquareMeter = [](
        const engine::world::SimulationWorldState& worldState
    ) -> double {
        return (worldState.latestPlanetDiagnostics.totalThermalEnergyJoules -
                worldState.initialPlanetState.initialTotalThermalEnergyJoules) /
               (worldState.planetGrid.totalSurfaceAreaSquareMeters * 1.0e6);
    };

    const double waterSingleMegajoules = measureMeanTransferredMegajoulesPerSquareMeter(waterSingleStepWorld);
    const double waterTwoHalfMegajoules = measureMeanTransferredMegajoulesPerSquareMeter(waterTwoHalfMonthWorld);
    const double waterThirtyTwoMegajoules = measureMeanTransferredMegajoulesPerSquareMeter(waterThirtyTwoStepWorld);
    const double waterSingleIceFraction = waterSingleStepWorld.latestPlanetDiagnostics.meanSolidFraction;
    const double waterThirtyTwoIceFraction = waterThirtyTwoStepWorld.latestPlanetDiagnostics.meanSolidFraction;
    const double waterSingleBudgetDrift =
        std::abs(waterSingleStepWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift);
    const double waterSingleSurfaceNormalizedDrift =
        std::abs(computeSurfaceNormalizedBudgetResidual(waterSingleStepWorld));
    const double waterThirtyTwoSurfaceNormalizedDrift =
        std::abs(computeSurfaceNormalizedBudgetResidual(waterThirtyTwoStepWorld));

    const bool waterPlateauPassed =
        std::abs(waterSingleMegajoules - analyticWaterExchangeMegajoulesPerSquareMeter) /
            analyticWaterExchangeMegajoulesPerSquareMeter < 1.0e-4 &&
        std::abs(waterTwoHalfMegajoules - analyticWaterExchangeMegajoulesPerSquareMeter) /
            analyticWaterExchangeMegajoulesPerSquareMeter < 1.0e-4 &&
        std::abs(waterThirtyTwoMegajoules - analyticWaterExchangeMegajoulesPerSquareMeter) /
            analyticWaterExchangeMegajoulesPerSquareMeter < 1.0e-4 &&
        std::abs(surfaceCenterTransferredMegajoulesPerSquareMeter - analyticWaterExchangeMegajoulesPerSquareMeter) /
            analyticWaterExchangeMegajoulesPerSquareMeter < 1.0e-4 &&
        std::abs(waterSingleMegajoules - waterThirtyTwoMegajoules) /
            analyticWaterExchangeMegajoulesPerSquareMeter < 1.0e-4 &&
        std::abs(waterSingleIceFraction - analyticWaterRemainingIceFraction) < 1.0e-4 &&
        std::abs(waterThirtyTwoIceFraction - analyticWaterRemainingIceFraction) < 1.0e-4 &&
        std::abs(surfaceCenterSolidFraction - analyticWaterRemainingIceFraction) < 1.0e-4 &&
        std::abs(waterSingleStepWorld.latestPlanetDiagnostics.meanTemperatureKelvin - 273.15) < 1.0e-3 &&
        std::abs(surfaceCenterTemperatureKelvin - 273.15) < 1.0e-3 &&
        waterSingleBudgetDrift < 1.0e-10 &&
        waterSingleSurfaceNormalizedDrift < 1.0e-7 &&
        waterThirtyTwoSurfaceNormalizedDrift < 1.0e-7;

    // 12b. Finite mantle capacity on isothermal plateau (mantle cools significantly with C_mantle alone,
    //      and lacks sufficient energy to melt all ice, staying strictly on the 273.15 K plateau).
    constexpr double kSmallMantleThicknessMeters = 10.0;
    constexpr double kFiniteMantleDurationSeconds = 10.0 * 86400.0;
    engine::world::SimulationWorldState finiteMantleSingleWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Water, 1.0, waterHalfIceEnthalpy, 276.0, 200.0, 30.0,
        kSmallMantleThicknessMeters
    );
    engine::world::SimulationWorldState finiteMantleChunkedWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Water, 1.0, waterHalfIceEnthalpy, 276.0, 200.0, 30.0,
        kSmallMantleThicknessMeters
    );
    if (!runGeothermalJumpSteps(finiteMantleSingleWorld, 1U, kFiniteMantleDurationSeconds) ||
        !runGeothermalJumpSteps(finiteMantleChunkedWorld, 20U, kFiniteMantleDurationSeconds / 20.0)) {
        return false;
    }
    const double smallMantleArealHeatCapacity =
        simulation::interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(
            finiteMantleSingleWorld.planetConfiguration.interiorConfiguration
        );
    const double analyticFiniteMantleExchangeJoules =
        smallMantleArealHeatCapacity * (276.0 - 273.15) *
        (-std::expm1((-30.0 * kFiniteMantleDurationSeconds) / smallMantleArealHeatCapacity));
    const double analyticFiniteMantleTemperatureKelvin =
        276.0 - (analyticFiniteMantleExchangeJoules / smallMantleArealHeatCapacity);
    const double finiteMantleSingleMegajoules =
        measureMeanTransferredMegajoulesPerSquareMeter(finiteMantleSingleWorld);
    const double finiteMantleChunkedMegajoules =
        measureMeanTransferredMegajoulesPerSquareMeter(finiteMantleChunkedWorld);
    const auto& finiteMantleDiagnostics = finiteMantleSingleWorld.latestPlanetDiagnostics;
    // The one-layer fixture starts uniform and every column exchanges the same heat.
    constexpr double finiteMantleTemperatureToleranceKelvin = 1.0e-3;
    const bool singleLayerTemperaturePassed =
        std::abs(finiteMantleDiagnostics.minimumUpperMantleTemperatureKelvin -
                 analyticFiniteMantleTemperatureKelvin) < finiteMantleTemperatureToleranceKelvin &&
        std::abs(finiteMantleDiagnostics.maximumUpperMantleTemperatureKelvin -
                 analyticFiniteMantleTemperatureKelvin) < finiteMantleTemperatureToleranceKelvin &&
        std::abs(finiteMantleDiagnostics.meanWholeMantleTemperatureKelvin -
                 analyticFiniteMantleTemperatureKelvin) < finiteMantleTemperatureToleranceKelvin;
    const bool finiteMantlePassed =
        std::abs(finiteMantleSingleMegajoules - analyticFiniteMantleExchangeJoules * 1.0e-6) /
            (analyticFiniteMantleExchangeJoules * 1.0e-6) < 1.0e-4 &&
        std::abs(finiteMantleSingleMegajoules - finiteMantleChunkedMegajoules) /
            (analyticFiniteMantleExchangeJoules * 1.0e-6) < 1.0e-4 &&
        singleLayerTemperaturePassed &&
        std::abs(finiteMantleSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin - 273.15) < 1.0e-3 &&
        std::abs(finiteMantleSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
        std::abs(computeSurfaceNormalizedBudgetResidual(finiteMantleSingleWorld)) < 1.0e-7;

    // 12c. Multi-regime phase-boundary crossings on sharp Water/Ice transition in BOTH directions:
    //      Heating: Solid Ice (268.15 K) -> Isothermal Plateau -> Liquid Water (mantle 300 K, G=30, 7 days).
    //      Cooling: Liquid Water (280.15 K) -> Isothermal Plateau -> Solid Ice (mantle 240 K, G=30, 6 days).
    const double waterSolidHeatCapacityRatio =
        material::computeSolidSpecificHeatCapacityRatio(material::MaterialIdentifier::Water);
    const double waterSolidArealHeatCapacity = waterVolumetricHeatCapacity * waterSolidHeatCapacityRatio;
    const double waterLiquidArealHeatCapacity = waterVolumetricHeatCapacity;
    const double waterSolidReducedHeatCapacity =
        waterSolidArealHeatCapacity / (1.0 + waterSolidArealHeatCapacity / defaultMantleArealHeatCapacity);
    const double waterLiquidReducedHeatCapacity =
        waterLiquidArealHeatCapacity / (1.0 + waterLiquidArealHeatCapacity / defaultMantleArealHeatCapacity);

    // Heating crossing: Solid 268.15 K -> Plateau -> Liquid.
    constexpr double kHeatingCrossDurationSeconds = 7.0 * 86400.0;
    const double initialColdIceEnthalpy =
        material::computeSpecificEnthalpyEquivalentKelvin(268.15, material::MaterialIdentifier::Ice);
    engine::world::SimulationWorldState heatCrossSingleWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Ice, 1.0, initialColdIceEnthalpy, 300.0, 200.0, 30.0, -1.0
    );
    engine::world::SimulationWorldState heatCrossChunkedWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Ice, 1.0, initialColdIceEnthalpy, 300.0, 200.0, 30.0, -1.0
    );
    if (!runGeothermalJumpSteps(heatCrossSingleWorld, 1U, kHeatingCrossDurationSeconds) ||
        !runGeothermalJumpSteps(heatCrossChunkedWorld, 28U, kHeatingCrossDurationSeconds / 28.0)) {
        return false;
    }
    const double heatSolidStageEnergy = waterSolidArealHeatCapacity * (273.15 - 268.15);
    const double heatSolidFraction = heatSolidStageEnergy / (waterSolidReducedHeatCapacity * (300.0 - 268.15));
    const double heatSolidDuration =
        -(waterSolidReducedHeatCapacity / 30.0) * std::log1p(-heatSolidFraction);
    const double heatContrastAfterSolid = (300.0 - 268.15) * (1.0 - heatSolidFraction);
    const double heatPlateauFraction =
        waterTotalLatentJoulesPerSquareMeter / (defaultMantleArealHeatCapacity * heatContrastAfterSolid);
    const double heatPlateauDuration =
        -(defaultMantleArealHeatCapacity / 30.0) * std::log1p(-heatPlateauFraction);
    const double heatContrastAfterPlateau = heatContrastAfterSolid * (1.0 - heatPlateauFraction);
    const double heatRemainingLiquidDuration =
        kHeatingCrossDurationSeconds - heatSolidDuration - heatPlateauDuration;
    const double heatLiquidStageEnergy =
        waterLiquidReducedHeatCapacity * heatContrastAfterPlateau *
        (-std::expm1((-30.0 * heatRemainingLiquidDuration) / waterLiquidReducedHeatCapacity));
    const double analyticHeatCrossFinalTemperatureKelvin =
        273.15 + (heatLiquidStageEnergy / waterLiquidArealHeatCapacity);

    // Cooling crossing: Liquid 280.15 K -> Plateau -> Solid.
    constexpr double kCoolingCrossDurationSeconds = 6.0 * 86400.0;
    const double initialWarmWaterEnthalpy =
        material::computeSpecificEnthalpyEquivalentKelvin(280.15, material::MaterialIdentifier::Water);
    engine::world::SimulationWorldState coolCrossSingleWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Water, 1.0, initialWarmWaterEnthalpy, 240.0, 200.0, 30.0, -1.0
    );
    engine::world::SimulationWorldState coolCrossChunkedWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Water, 1.0, initialWarmWaterEnthalpy, 240.0, 200.0, 30.0, -1.0
    );
    if (!runGeothermalJumpSteps(coolCrossSingleWorld, 1U, kCoolingCrossDurationSeconds) ||
        !runGeothermalJumpSteps(coolCrossChunkedWorld, 24U, kCoolingCrossDurationSeconds / 24.0)) {
        return false;
    }
    const double coolLiquidStageEnergy = waterLiquidArealHeatCapacity * (280.15 - 273.15);
    const double coolLiquidFraction = coolLiquidStageEnergy / (waterLiquidReducedHeatCapacity * (280.15 - 240.0));
    const double coolLiquidDuration =
        -(waterLiquidReducedHeatCapacity / 30.0) * std::log1p(-coolLiquidFraction);
    const double coolContrastAfterLiquid = (280.15 - 240.0) * (1.0 - coolLiquidFraction);
    const double coolPlateauFraction =
        waterTotalLatentJoulesPerSquareMeter / (defaultMantleArealHeatCapacity * coolContrastAfterLiquid);
    const double coolPlateauDuration =
        -(defaultMantleArealHeatCapacity / 30.0) * std::log1p(-coolPlateauFraction);
    const double coolContrastAfterPlateau = coolContrastAfterLiquid * (1.0 - coolPlateauFraction);
    const double coolRemainingSolidDuration =
        kCoolingCrossDurationSeconds - coolLiquidDuration - coolPlateauDuration;
    const double coolSolidStageEnergy =
        waterSolidReducedHeatCapacity * coolContrastAfterPlateau *
        (-std::expm1((-30.0 * coolRemainingSolidDuration) / waterSolidReducedHeatCapacity));
    const double analyticCoolCrossFinalTemperatureKelvin =
        273.15 - (coolSolidStageEnergy / waterSolidArealHeatCapacity);

    const double heatCrossSingleTemperatureKelvin = heatCrossSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
    const double heatCrossChunkedTemperatureKelvin = heatCrossChunkedWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
    const double coolCrossSingleTemperatureKelvin = coolCrossSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
    const double coolCrossChunkedTemperatureKelvin = coolCrossChunkedWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
    const bool waterCrossingsPassed =
        heatCrossSingleTemperatureKelvin > 274.0 &&
        heatCrossSingleWorld.latestPlanetDiagnostics.meanSolidFraction < 1.0e-5 &&
        heatCrossSingleWorld.currentPlanetState.cellMaterialIdentifiers[0U] == material::MaterialIdentifier::Water &&
        std::abs(heatCrossSingleTemperatureKelvin - analyticHeatCrossFinalTemperatureKelvin) < 5.0e-3 &&
        std::abs(heatCrossSingleTemperatureKelvin - heatCrossChunkedTemperatureKelvin) < 5.0e-3 &&
        std::abs(heatCrossSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
        std::abs(computeSurfaceNormalizedBudgetResidual(heatCrossSingleWorld)) < 1.0e-7 &&
        coolCrossSingleTemperatureKelvin < 272.0 &&
        coolCrossSingleWorld.latestPlanetDiagnostics.meanSolidFraction > 0.9999 &&
        coolCrossSingleWorld.currentPlanetState.cellMaterialIdentifiers[0U] == material::MaterialIdentifier::Ice &&
        coolCrossSingleWorld.latestPlanetDiagnostics.totalMantleEnergyDeltaJoules > 0.0 &&
        std::abs(coolCrossSingleTemperatureKelvin - analyticCoolCrossFinalTemperatureKelvin) < 5.0e-3 &&
        std::abs(coolCrossSingleTemperatureKelvin - coolCrossChunkedTemperatureKelvin) < 5.0e-3 &&
        std::abs(coolCrossSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
        std::abs(computeSurfaceNormalizedBudgetResidual(coolCrossSingleWorld)) < 1.0e-7;

    // 12d. Finite-width silicate melting interval (Peridotite, 1400..2000 K):
    //      (i) Inside mushy zone (1700 K, mantle 1950 K, G=30, 30h) verifying effective mush heat capacity;
    //      (ii) Full 3-regime heating crossing (1300 K -> mush -> liquid > 2000 K) and cooling crossing
    //           (2100 K -> mush -> solid < 1400 K) with two-way energy conservation and step invariance.
    const material::MaterialIdentifier moltenPeridotiteIdentifier =
        material::resolveThermodynamicMaterialIdentifier(material::MaterialIdentifier::Peridotite);
    const auto peridotiteProperties = material::getMaterialProperties(moltenPeridotiteIdentifier);
    const double peridotiteSolidHeatCapacityRatio =
        material::computeSolidSpecificHeatCapacityRatio(material::MaterialIdentifier::Peridotite);
    const double peridotiteSolidusTemperatureKelvin = peridotiteProperties.solidusTemperatureKelvin;
    const double peridotiteLiquidusTemperatureKelvin = peridotiteProperties.liquidusTemperatureKelvin;
    const double peridotiteSolidusEnthalpy =
        material::computeSolidusSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Peridotite);
    const double peridotiteLiquidusEnthalpy =
        material::computeLiquidusSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Peridotite);
    const double peridotiteVolumetricHeatCapacity =
        peridotiteProperties.referenceDensityKilogramsPerCubicMeter *
        peridotiteProperties.specificHeatCapacityJoulesPerKilogramKelvin;
    const double peridotiteMushEffectiveRatio =
        (peridotiteLiquidusEnthalpy - peridotiteSolidusEnthalpy) /
        (peridotiteLiquidusTemperatureKelvin - peridotiteSolidusTemperatureKelvin);
    const double peridotiteSolidArealHeatCapacity =
        peridotiteVolumetricHeatCapacity * peridotiteSolidHeatCapacityRatio;
    const double peridotiteMushArealHeatCapacity =
        peridotiteVolumetricHeatCapacity * peridotiteMushEffectiveRatio;
    const double peridotiteLiquidArealHeatCapacity = peridotiteVolumetricHeatCapacity;
    const double peridotiteSolidReducedHeatCapacity =
        peridotiteSolidArealHeatCapacity / (1.0 + peridotiteSolidArealHeatCapacity / defaultMantleArealHeatCapacity);
    const double peridotiteMushReducedHeatCapacity =
        peridotiteMushArealHeatCapacity / (1.0 + peridotiteMushArealHeatCapacity / defaultMantleArealHeatCapacity);
    const double peridotiteLiquidReducedHeatCapacity =
        peridotiteLiquidArealHeatCapacity / (1.0 + peridotiteLiquidArealHeatCapacity / defaultMantleArealHeatCapacity);

    // (i) Inside Peridotite mush (50% solid at 1700 K, mantle 1950 K, G=30, 30h).
    constexpr double kPeridotiteMushDurationSeconds = 30.0 * 3600.0;
    const double peridotiteHalfMushEnthalpy = 0.5 * (peridotiteSolidusEnthalpy + peridotiteLiquidusEnthalpy);
    engine::world::SimulationWorldState peridotiteMushSingleWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Peridotite, 1.0, peridotiteHalfMushEnthalpy, 1950.0, 200.0, 30.0, -1.0
    );
    engine::world::SimulationWorldState peridotiteMushChunkedWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Peridotite, 1.0, peridotiteHalfMushEnthalpy, 1950.0, 200.0, 30.0, -1.0
    );
    if (!runGeothermalJumpSteps(peridotiteMushSingleWorld, 1U, kPeridotiteMushDurationSeconds) ||
        !runGeothermalJumpSteps(peridotiteMushChunkedWorld, 16U, kPeridotiteMushDurationSeconds / 16.0)) {
        return false;
    }
    const double peridotiteMidpointTemperatureKelvin =
        0.5 * (peridotiteSolidusTemperatureKelvin + peridotiteLiquidusTemperatureKelvin);
    const double analyticPeridotiteMushEnergyJoules =
        peridotiteMushReducedHeatCapacity * (1950.0 - peridotiteMidpointTemperatureKelvin) *
        (-std::expm1((-30.0 * kPeridotiteMushDurationSeconds) / peridotiteMushReducedHeatCapacity));
    const double analyticPeridotiteMushTemperatureKelvin =
        peridotiteMidpointTemperatureKelvin + (analyticPeridotiteMushEnergyJoules / peridotiteMushArealHeatCapacity);

    // (ii) Peridotite 3-regime crossings: heating (1300 K -> >2000 K) and cooling (2100 K -> <1400 K).
    constexpr double kPeridotiteCrossDurationSeconds = 3.0 * 86400.0;
    const double peridotiteColdSolidEnthalpy =
        material::computeSpecificEnthalpyEquivalentKelvin(1300.0, material::MaterialIdentifier::Peridotite);
    const double peridotiteHotLiquidEnthalpy =
        material::computeSpecificEnthalpyEquivalentKelvin(2100.0, material::MaterialIdentifier::Peridotite);
    engine::world::SimulationWorldState peridotiteHeatSingleWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Peridotite, 1.0, peridotiteColdSolidEnthalpy, 2350.0, 200.0, 60.0, -1.0
    );
    engine::world::SimulationWorldState peridotiteHeatChunkedWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Peridotite, 1.0, peridotiteColdSolidEnthalpy, 2350.0, 200.0, 60.0, -1.0
    );
    engine::world::SimulationWorldState peridotiteCoolSingleWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Peridotite, 1.0, peridotiteHotLiquidEnthalpy, 1100.0, 200.0, 60.0, -1.0
    );
    engine::world::SimulationWorldState peridotiteCoolChunkedWorld = configureIsolatedGeothermalWorld(
        material::MaterialIdentifier::Peridotite, 1.0, peridotiteHotLiquidEnthalpy, 1100.0, 200.0, 60.0, -1.0
    );
    if (!runGeothermalJumpSteps(peridotiteHeatSingleWorld, 1U, kPeridotiteCrossDurationSeconds) ||
        !runGeothermalJumpSteps(peridotiteHeatChunkedWorld, 24U, kPeridotiteCrossDurationSeconds / 24.0) ||
        !runGeothermalJumpSteps(peridotiteCoolSingleWorld, 1U, kPeridotiteCrossDurationSeconds) ||
        !runGeothermalJumpSteps(peridotiteCoolChunkedWorld, 24U, kPeridotiteCrossDurationSeconds / 24.0)) {
        return false;
    }
    const double peridotiteTotalMushEnergy =
        (peridotiteLiquidusEnthalpy - peridotiteSolidusEnthalpy) * peridotiteVolumetricHeatCapacity;
    const double peridotiteHeatSolidEnergy =
        peridotiteSolidArealHeatCapacity * (peridotiteSolidusTemperatureKelvin - 1300.0);
    const double peridotiteHeatSolidFraction =
        peridotiteHeatSolidEnergy / (peridotiteSolidReducedHeatCapacity * (2350.0 - 1300.0));
    const double peridotiteHeatSolidDuration =
        -(peridotiteSolidReducedHeatCapacity / 60.0) * std::log1p(-peridotiteHeatSolidFraction);
    const double peridotiteHeatContrastAfterSolid = (2350.0 - 1300.0) * (1.0 - peridotiteHeatSolidFraction);
    const double peridotiteHeatMushFraction =
        peridotiteTotalMushEnergy / (peridotiteMushReducedHeatCapacity * peridotiteHeatContrastAfterSolid);
    const double peridotiteHeatMushDuration =
        -(peridotiteMushReducedHeatCapacity / 60.0) * std::log1p(-peridotiteHeatMushFraction);
    const double peridotiteHeatContrastAfterMush =
        peridotiteHeatContrastAfterSolid * (1.0 - peridotiteHeatMushFraction);
    const double peridotiteHeatLiquidDuration =
        kPeridotiteCrossDurationSeconds - peridotiteHeatSolidDuration - peridotiteHeatMushDuration;
    const double peridotiteHeatLiquidEnergy =
        peridotiteLiquidReducedHeatCapacity * peridotiteHeatContrastAfterMush *
        (-std::expm1((-60.0 * peridotiteHeatLiquidDuration) / peridotiteLiquidReducedHeatCapacity));
    const double analyticPeridotiteHeatTemperatureKelvin =
        peridotiteLiquidusTemperatureKelvin + (peridotiteHeatLiquidEnergy / peridotiteLiquidArealHeatCapacity);

    const double peridotiteCoolLiquidEnergy =
        peridotiteLiquidArealHeatCapacity * (2100.0 - peridotiteLiquidusTemperatureKelvin);
    const double peridotiteCoolLiquidFraction =
        peridotiteCoolLiquidEnergy / (peridotiteLiquidReducedHeatCapacity * (2100.0 - 1100.0));
    const double peridotiteCoolLiquidDuration =
        -(peridotiteLiquidReducedHeatCapacity / 60.0) * std::log1p(-peridotiteCoolLiquidFraction);
    const double peridotiteCoolContrastAfterLiquid = (2100.0 - 1100.0) * (1.0 - peridotiteCoolLiquidFraction);
    const double peridotiteCoolMushFraction =
        peridotiteTotalMushEnergy / (peridotiteMushReducedHeatCapacity * peridotiteCoolContrastAfterLiquid);
    const double peridotiteCoolMushDuration =
        -(peridotiteMushReducedHeatCapacity / 60.0) * std::log1p(-peridotiteCoolMushFraction);
    const double peridotiteCoolContrastAfterMush =
        peridotiteCoolContrastAfterLiquid * (1.0 - peridotiteCoolMushFraction);
    const double peridotiteCoolSolidDuration =
        kPeridotiteCrossDurationSeconds - peridotiteCoolLiquidDuration - peridotiteCoolMushDuration;
    const double peridotiteCoolSolidEnergy =
        peridotiteSolidReducedHeatCapacity * peridotiteCoolContrastAfterMush *
        (-std::expm1((-60.0 * peridotiteCoolSolidDuration) / peridotiteSolidReducedHeatCapacity));
    const double analyticPeridotiteCoolTemperatureKelvin =
        peridotiteSolidusTemperatureKelvin - (peridotiteCoolSolidEnergy / peridotiteSolidArealHeatCapacity);

    const double peridotiteMushSingleTemperatureKelvin =
        peridotiteMushSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
    const double peridotiteMushChunkedTemperatureKelvin =
        peridotiteMushChunkedWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
    const double peridotiteHeatSingleTemperatureKelvin =
        peridotiteHeatSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
    const double peridotiteHeatChunkedTemperatureKelvin =
        peridotiteHeatChunkedWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
    const double peridotiteCoolSingleTemperatureKelvin =
        peridotiteCoolSingleWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
    const double peridotiteCoolChunkedTemperatureKelvin =
        peridotiteCoolChunkedWorld.latestPlanetDiagnostics.meanTemperatureKelvin;

    const bool peridotiteMushPassed =
        std::abs(peridotiteMushSingleTemperatureKelvin - analyticPeridotiteMushTemperatureKelvin) < 5.0e-3 &&
        std::abs(peridotiteMushSingleTemperatureKelvin - peridotiteMushChunkedTemperatureKelvin) < 5.0e-3 &&
        std::abs(peridotiteMushSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
        std::abs(computeSurfaceNormalizedBudgetResidual(peridotiteMushSingleWorld)) < 1.0e-7 &&
        peridotiteHeatSingleTemperatureKelvin > 2005.0 &&
        peridotiteHeatSingleWorld.latestPlanetDiagnostics.meanSolidFraction < 1.0e-5 &&
        std::abs(peridotiteHeatSingleTemperatureKelvin - analyticPeridotiteHeatTemperatureKelvin) < 5.0e-2 &&
        std::abs(peridotiteHeatSingleTemperatureKelvin - peridotiteHeatChunkedTemperatureKelvin) < 5.0e-2 &&
        std::abs(peridotiteHeatSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
        std::abs(computeSurfaceNormalizedBudgetResidual(peridotiteHeatSingleWorld)) < 1.0e-7 &&
        peridotiteCoolSingleTemperatureKelvin < 1395.0 &&
        peridotiteCoolSingleWorld.latestPlanetDiagnostics.meanSolidFraction > 0.9999 &&
        peridotiteCoolSingleWorld.latestPlanetDiagnostics.totalMantleEnergyDeltaJoules > 0.0 &&
        std::abs(peridotiteCoolSingleTemperatureKelvin - analyticPeridotiteCoolTemperatureKelvin) < 5.0e-2 &&
        std::abs(peridotiteCoolSingleTemperatureKelvin - peridotiteCoolChunkedTemperatureKelvin) < 5.0e-2 &&
        std::abs(peridotiteCoolSingleWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) < 1.0e-10 &&
        std::abs(computeSurfaceNormalizedBudgetResidual(peridotiteCoolSingleWorld)) < 1.0e-7;

    const bool issue141Passed =
        waterPlateauPassed && finiteMantlePassed && waterCrossingsPassed && peridotiteMushPassed;

    std::printf(
        "[test-gpu] #141 piecewise geothermal exchange: waterPlateau(1x=%.4f 2x=%.4f 32x=%.4f surf=%.4f analytic=%.4f MJ/m^2 ice=%.3f%% exp=%.3f%% drift=%.2e) | "
        "finiteMantle(1x=%.4f 20x=%.4f exp=%.4f MJ/m^2 upper=%.4f..%.4f K mean=%.4f K exp=%.4f K) | "
        "waterCross(heat=%.4f/%.4f exp=%.4fK | cool=%.4f/%.4f exp=%.4fK) | "
        "peridotite(mush=%.4f/%.4f exp=%.4fK | heat=%.3f/%.3f exp=%.3fK | cool=%.3f/%.3f exp=%.3fK)\n",
        waterSingleMegajoules,
        waterTwoHalfMegajoules,
        waterThirtyTwoMegajoules,
        surfaceCenterTransferredMegajoulesPerSquareMeter,
        analyticWaterExchangeMegajoulesPerSquareMeter,
        waterSingleIceFraction * 100.0,
        analyticWaterRemainingIceFraction * 100.0,
        waterSingleBudgetDrift,
        finiteMantleSingleMegajoules,
        finiteMantleChunkedMegajoules,
        analyticFiniteMantleExchangeJoules * 1.0e-6,
        finiteMantleDiagnostics.minimumUpperMantleTemperatureKelvin,
        finiteMantleDiagnostics.maximumUpperMantleTemperatureKelvin,
        finiteMantleDiagnostics.meanWholeMantleTemperatureKelvin,
        analyticFiniteMantleTemperatureKelvin,
        heatCrossSingleTemperatureKelvin,
        heatCrossChunkedTemperatureKelvin,
        analyticHeatCrossFinalTemperatureKelvin,
        coolCrossSingleTemperatureKelvin,
        coolCrossChunkedTemperatureKelvin,
        analyticCoolCrossFinalTemperatureKelvin,
        peridotiteMushSingleTemperatureKelvin,
        peridotiteMushChunkedTemperatureKelvin,
        analyticPeridotiteMushTemperatureKelvin,
        peridotiteHeatSingleTemperatureKelvin,
        peridotiteHeatChunkedTemperatureKelvin,
        analyticPeridotiteHeatTemperatureKelvin,
        peridotiteCoolSingleTemperatureKelvin,
        peridotiteCoolChunkedTemperatureKelvin,
        analyticPeridotiteCoolTemperatureKelvin
    );
    if (!issue141Passed) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#141 piecewise geothermal exchange: plateau=%s finiteMantle=%s waterCross=%s peridotite=%s)\n",
            waterPlateauPassed ? "PASS" : "FAIL",
            finiteMantlePassed ? "PASS" : "FAIL",
            waterCrossingsPassed ? "PASS" : "FAIL",
            peridotiteMushPassed ? "PASS" : "FAIL"
        );
        return false;
    }
    return true;
}

} // namespace derivean::application::test::interior::conduction
