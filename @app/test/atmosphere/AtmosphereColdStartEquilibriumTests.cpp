#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "planet/atmosphere/fn/TwoLayerGreyRadiationContract.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test::atmosphere {

namespace {

struct EquatorialEquilibriumSummary {
    double meanSurfaceKelvin = 0.0;
    double meanLowerKelvin = 0.0;
    double meanUpperKelvin = 0.0;
    double meanAnalyticSurfaceKelvin = 0.0;
    double meanAnalyticLowerKelvin = 0.0;
    double meanAnalyticUpperKelvin = 0.0;
    double maximumSurfaceErrorKelvin = 0.0;
    double maximumLowerErrorKelvin = 0.0;
    double maximumUpperErrorKelvin = 0.0;
    double maximumOutgoingFluxRelativeError = 0.0;
    double relativeEnergyBudgetDrift = 0.0;
    double surfaceAtmosphereResidual = 0.0;
    std::uint64_t completedSteps = 0ULL;
    std::uint32_t equatorialCellCount = 0U;
};

bool runEquatorialMacroStepCase(
    const render::device::GraphicsDevice& graphicsDevice,
    const AtmosphereWorldOptions& options,
    int jumpCount,
    double totalDurationYears,
    simulation::material::MaterialIdentifier equilibriumOpticalMaterial,
    EquatorialEquilibriumSummary& summaryOut
) {
    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    const double solarConstant = worldState.latestPlanetDiagnostics.solarConstantWattsPerSquareMeter;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const double perJumpSeconds = (totalDurationYears / static_cast<double>(jumpCount)) * julianYearSeconds;
    const bool evolved = advanceRadiativeTimeJumpsAndSync(
        graphicsDevice, simulationEngine, worldState, jumpCount, perJumpSeconds
    );
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto opticalMaterial = simulation::material::getMaterialProperties(equilibriumOpticalMaterial);
    const double surfaceThermalEmissivity = opticalMaterial.thermalEmissivity;
    const double surfaceSolarAlbedo = simulation::material::computeSurfaceSolarAlbedo(opticalMaterial);
    const auto& state = worldState.currentPlanetState;
    const auto& grid = worldState.planetGrid;

    EquatorialEquilibriumSummary summary{};
    summary.completedSteps = worldState.completedSimulationSteps;
    summary.relativeEnergyBudgetDrift = std::abs(worldState.latestPlanetDiagnostics.relativeEnergyBudgetDrift);
    summary.surfaceAtmosphereResidual = std::abs(computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState));

    double surfaceSum = 0.0;
    double lowerSum = 0.0;
    double upperSum = 0.0;
    double analyticSurfaceSum = 0.0;
    double analyticLowerSum = 0.0;
    double analyticUpperSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double sineLatitude = std::clamp(grid.cellDirections[cellIndex].coordinateY, -1.0, 1.0);
        const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - sineLatitude * sineLatitude));
        if (cosineLatitude < 0.98) {
            continue;
        }
        const double dailyMeanIncidentSolar = (solarConstant / std::numbers::pi) * cosineLatitude;
        const auto opticalProperties = simulation::planet::evaluateTwoLayerOpticalProperties(
            options.atmosphereConfiguration,
            state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex],
            state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex],
            worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared
        );
        const auto analyticEquilibrium = simulation::planet::computeAnalyticTwoLayerRadiativeEquilibrium(
            opticalProperties, surfaceThermalEmissivity, surfaceSolarAlbedo,
            dailyMeanIncidentSolar, options.spaceBackgroundTemperatureKelvin
        );
        const double absorbedShortwave = (1.0 - surfaceSolarAlbedo) * dailyMeanIncidentSolar;

        summary.maximumSurfaceErrorKelvin = std::max(summary.maximumSurfaceErrorKelvin,
            std::abs(state.temperatureKelvin[cellIndex] - analyticEquilibrium.surfaceTemperatureKelvin));
        summary.maximumLowerErrorKelvin = std::max(summary.maximumLowerErrorKelvin,
            std::abs(state.atmosphereLowerLayerTemperatureKelvin[cellIndex] - analyticEquilibrium.lowerLayerTemperatureKelvin));
        summary.maximumUpperErrorKelvin = std::max(summary.maximumUpperErrorKelvin,
            std::abs(state.atmosphereUpperLayerTemperatureKelvin[cellIndex] - analyticEquilibrium.upperLayerTemperatureKelvin));
        summary.maximumOutgoingFluxRelativeError = std::max(summary.maximumOutgoingFluxRelativeError,
            std::abs(state.atmosphereTopOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter[cellIndex] - absorbedShortwave) /
                std::max(absorbedShortwave, 1.0));
        surfaceSum += state.temperatureKelvin[cellIndex];
        lowerSum += state.atmosphereLowerLayerTemperatureKelvin[cellIndex];
        upperSum += state.atmosphereUpperLayerTemperatureKelvin[cellIndex];
        analyticSurfaceSum += analyticEquilibrium.surfaceTemperatureKelvin;
        analyticLowerSum += analyticEquilibrium.lowerLayerTemperatureKelvin;
        analyticUpperSum += analyticEquilibrium.upperLayerTemperatureKelvin;
        ++summary.equatorialCellCount;
    }

    const double denominator = std::max<double>(1.0, static_cast<double>(summary.equatorialCellCount));
    summary.meanSurfaceKelvin = surfaceSum / denominator;
    summary.meanLowerKelvin = lowerSum / denominator;
    summary.meanUpperKelvin = upperSum / denominator;
    summary.meanAnalyticSurfaceKelvin = analyticSurfaceSum / denominator;
    summary.meanAnalyticLowerKelvin = analyticLowerSum / denominator;
    summary.meanAnalyticUpperKelvin = analyticUpperSum / denominator;
    summaryOut = summary;
    return summary.equatorialCellCount > 0U;
}

double computeMeanLayerDifferenceKelvin(
    const EquatorialEquilibriumSummary& first,
    const EquatorialEquilibriumSummary& second
) noexcept {
    return std::max({
        std::abs(first.meanSurfaceKelvin - second.meanSurfaceKelvin),
        std::abs(first.meanLowerKelvin - second.meanLowerKelvin),
        std::abs(first.meanUpperKelvin - second.meanUpperKelvin),
    });
}

bool checkEquatorialSummary(
    const char* caseLabel,
    const EquatorialEquilibriumSummary& summary,
    std::uint64_t expectedSteps,
    double perCellToleranceKelvin,
    double fluxRelativeTolerance
) {
    const double meanAnalyticErrorKelvin = std::max({
        std::abs(summary.meanSurfaceKelvin - summary.meanAnalyticSurfaceKelvin),
        std::abs(summary.meanLowerKelvin - summary.meanAnalyticLowerKelvin),
        std::abs(summary.meanUpperKelvin - summary.meanAnalyticUpperKelvin),
    });
    const bool passed = (expectedSteps == 0ULL || summary.completedSteps == expectedSteps) &&
        meanAnalyticErrorKelvin < 0.02 && summary.maximumSurfaceErrorKelvin < perCellToleranceKelvin &&
        summary.maximumLowerErrorKelvin < perCellToleranceKelvin &&
        summary.maximumUpperErrorKelvin < perCellToleranceKelvin &&
        summary.maximumOutgoingFluxRelativeError < fluxRelativeTolerance &&
        summary.relativeEnergyBudgetDrift < 1.0e-9 && summary.surfaceAtmosphereResidual < 1.0e-7;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere] FAILED (%s): steps=%llu mean=%.3f/%.3f/%.3f K meanError=%.4f K "
            "maximumError=%.4f/%.4f/%.4f K fluxError=%.3e drift=%.3e residual=%.3e\n",
            caseLabel, static_cast<unsigned long long>(summary.completedSteps),
            summary.meanSurfaceKelvin, summary.meanLowerKelvin, summary.meanUpperKelvin, meanAnalyticErrorKelvin,
            summary.maximumSurfaceErrorKelvin, summary.maximumLowerErrorKelvin, summary.maximumUpperErrorKelvin,
            summary.maximumOutgoingFluxRelativeError, summary.relativeEnergyBudgetDrift, summary.surfaceAtmosphereResidual
        );
        return false;
    }
    return true;
}

} // namespace

bool verifyAtmosphereColdStartEquilibrium(const render::device::GraphicsDevice& graphicsDevice) {
    // 1. Cold-start sunlit column (2.7255 K all 3 layers, 25 m column, epoch 10,000 y, 1 x +1000 y macro-step)
    // matches 128 x +(1000/128) y, warm control 320/280/240 K, and closed-form Pierrehumbert equilibrium.
    AtmosphereWorldOptions coldOptions{};
    coldOptions.randomSeed = 383ULL;
    coldOptions.enablePlanetaryAtmosphere = true;
    coldOptions.enableRadiativeCoolingToSpace = true;
    coldOptions.enableSolarInsolation = true;
    coldOptions.initialEpochYears = 10000.0;
    coldOptions.initialMeanTemperatureKelvin = 2.7255;
    coldOptions.referenceFluidDepthMeters = 25.0;
    coldOptions.atmosphereConfiguration.longwaveOpticalDepth = 2.5;
    coldOptions.atmosphereConfiguration.shortwaveOpticalDepth = 0.0;
    coldOptions.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    coldOptions.atmosphereConfiguration.enableDryConvectiveAdjustment = false;
    coldOptions.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 2.7255;
    coldOptions.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 2.7255;

    AtmosphereWorldOptions warmOptions = coldOptions;
    warmOptions.initialMeanTemperatureKelvin = 320.0;
    warmOptions.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 280.0;
    warmOptions.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 240.0;

    EquatorialEquilibriumSummary coldSingleJump{};
    EquatorialEquilibriumSummary coldSplitJump{};
    EquatorialEquilibriumSummary warmControlJump{};
    const auto solidPeridotite = simulation::material::MaterialIdentifier::Peridotite;
    if (!runEquatorialMacroStepCase(graphicsDevice, coldOptions, 1, 1000.0, solidPeridotite, coldSingleJump) ||
        !runEquatorialMacroStepCase(graphicsDevice, coldOptions, 128, 1000.0, solidPeridotite, coldSplitJump) ||
        !runEquatorialMacroStepCase(graphicsDevice, warmOptions, 1, 1000.0, solidPeridotite, warmControlJump)) {
        return false;
    }

    const double coldSingleVsSplitKelvin = computeMeanLayerDifferenceKelvin(coldSingleJump, coldSplitJump);
    const double coldSingleVsWarmKelvin = computeMeanLayerDifferenceKelvin(coldSingleJump, warmControlJump);
    if (!checkEquatorialSummary("cold sunlit 1x+1000y", coldSingleJump, 1ULL, 0.02, 2.0e-4) ||
        !checkEquatorialSummary("cold sunlit 128x", coldSplitJump, 0ULL, 0.25, 2.0e-3) ||
        !checkEquatorialSummary("warm control 1x+1000y", warmControlJump, 1ULL, 0.02, 2.0e-4) ||
        coldSingleVsSplitKelvin >= 0.02 || coldSingleVsWarmKelvin >= 0.02) {
        return false;
    }

    // 2. Isothermal phase plateau radiative crossing (Water/Ice at 273.15 K where dT/dtheta == 0):
    // 200 K frozen ice forced past the Budyko threshold crosses the isothermal melting plateau to liquid equilibrium.
    AtmosphereWorldOptions iceToWaterOptions = coldOptions;
    iceToWaterOptions.randomSeed = 38301ULL;
    iceToWaterOptions.primaryFluidMaterial = simulation::material::MaterialIdentifier::Water;
    iceToWaterOptions.referenceFluidDepthMeters = 1.0;
    iceToWaterOptions.presentSolarConstantWattsPerSquareMeter = 3200.0;
    iceToWaterOptions.initialMeanTemperatureKelvin = 200.0;
    iceToWaterOptions.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 200.0;
    iceToWaterOptions.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 200.0;

    EquatorialEquilibriumSummary plateauSingleJump{};
    EquatorialEquilibriumSummary plateauSplitJump{};
    const auto liquidWater = simulation::material::MaterialIdentifier::Water;
    if (!runEquatorialMacroStepCase(graphicsDevice, iceToWaterOptions, 1, 1000.0, liquidWater, plateauSingleJump) ||
        !runEquatorialMacroStepCase(graphicsDevice, iceToWaterOptions, 10, 1000.0, liquidWater, plateauSplitJump) ||
        !checkEquatorialSummary("isothermal plateau 1x+1000y", plateauSingleJump, 1ULL, 0.02, 2.0e-4) ||
        !checkEquatorialSummary("isothermal plateau 10x+100y", plateauSplitJump, 10ULL, 0.02, 2.0e-4) ||
        plateauSingleJump.meanSurfaceKelvin <= 320.0 ||
        computeMeanLayerDifferenceKelvin(plateauSingleJump, plateauSplitJump) >= 0.02) {
        return false;
    }

    std::printf(
        "[test-atmosphere] cold-start & isothermal plateau (+1000y): cold=%.2f/%.2f/%.2f K "
        "(error=%.4f K, splitDifference=%.4f K) ice->water=%.2f K (error=%.4f K)\n",
        coldSingleJump.meanSurfaceKelvin, coldSingleJump.meanLowerKelvin, coldSingleJump.meanUpperKelvin,
        coldSingleJump.maximumSurfaceErrorKelvin, coldSingleVsSplitKelvin,
        plateauSingleJump.meanSurfaceKelvin, plateauSingleJump.maximumSurfaceErrorKelvin
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
