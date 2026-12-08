#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "planet/atmosphere/fn/TwoLayerGreyRadiationContract.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test::atmosphere {

namespace {

struct IndependentPierrehumbertEquilibrium {
    double surfaceTemperatureKelvin = 0.0;
    double lowerLayerTemperatureKelvin = 0.0;
    double upperLayerTemperatureKelvin = 0.0;
    double absorbedSolarFluxWattsPerSquareMeter = 0.0;
};

// Independent closed-form 2-layer grey atmosphere radiative equilibrium (Pierrehumbert 2010 Ch. 3-4)
// with Kirchhoff surface reflection and transparent shortwave (shortwaveOpticalDepth == 0).
IndependentPierrehumbertEquilibrium solveIndependentPierrehumbertEquilibrium(
    double lowerLayerLongwaveOpticalDepth,
    double upperLayerLongwaveOpticalDepth,
    double surfaceThermalEmissivity,
    double surfaceSolarAlbedo,
    double incidentSolarFluxWattsPerSquareMeter,
    double spaceBackgroundTemperatureKelvin
) noexcept {
    constexpr double stefanBoltzmannConstant =
        simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    const double lowerEmissivity = -std::expm1(-lowerLayerLongwaveOpticalDepth);
    const double upperEmissivity = -std::expm1(-upperLayerLongwaveOpticalDepth);
    const double spaceEmission =
        stefanBoltzmannConstant * std::pow(spaceBackgroundTemperatureKelvin, 4.0);
    const double absorbedSolar = (1.0 - surfaceSolarAlbedo) * incidentSolarFluxWattsPerSquareMeter;

    const double upperEmission = spaceEmission + absorbedSolar / (2.0 - upperEmissivity);
    const double downwardInterfaceFlux =
        spaceEmission + (upperEmissivity * absorbedSolar) / (2.0 - upperEmissivity);
    const double lowerEmission = downwardInterfaceFlux + absorbedSolar / (2.0 - lowerEmissivity);
    const double surfaceEmission =
        downwardInterfaceFlux +
        (lowerEmissivity * absorbedSolar) / (2.0 - lowerEmissivity) +
        absorbedSolar / surfaceThermalEmissivity;

    return IndependentPierrehumbertEquilibrium{
        std::pow(surfaceEmission / stefanBoltzmannConstant, 0.25),
        std::pow(lowerEmission / stefanBoltzmannConstant, 0.25),
        std::pow(upperEmission / stefanBoltzmannConstant, 0.25),
        absorbedSolar,
    };
}

} // namespace

bool verifyAtmosphereGreenhouseEquilibrium(const render::device::GraphicsDevice& graphicsDevice) {
    const auto solidPeridotiteProperties =
        simulation::material::getMaterialProperties(simulation::material::MaterialIdentifier::Peridotite);
    const double solidSurfaceEmissivity = solidPeridotiteProperties.thermalEmissivity;
    const double solidSurfaceAlbedo = simulation::material::computeSurfaceSolarAlbedo(solidPeridotiteProperties);

    constexpr std::array<double, 4> opticalDepthSweep = {0.0, 1.0, 2.5, 5.0};
    std::array<double, 4> measuredEquatorialSurfaceTemperatures{};

    for (std::size_t caseIndex = 0U; caseIndex < opticalDepthSweep.size(); ++caseIndex) {
        const double longwaveOpticalDepth = opticalDepthSweep[caseIndex];
        AtmosphereWorldOptions options{};
        options.randomSeed = 3833ULL + caseIndex;
        options.enablePlanetaryAtmosphere = true;
        options.enableRadiativeCoolingToSpace = true;
        options.enableSolarInsolation = true;
        options.initialMeanTemperatureKelvin = 320.0;
        options.referenceFluidDepthMeters = 25.0;
        options.atmosphereConfiguration.longwaveOpticalDepth = longwaveOpticalDepth;
        options.atmosphereConfiguration.shortwaveOpticalDepth = 0.0;
        options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
        options.atmosphereConfiguration.enableDryConvectiveAdjustment = false;
        options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 280.0;
        options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 240.0;

        engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
        const double solarConstant = worldState.latestPlanetDiagnostics.solarConstantWattsPerSquareMeter;

        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }
        // 25 y (~15+ radiative timescales even at opticalDepth = 5.0 on 25 m solid peridotite,
        // keeping monthly 0.4375-day diurnal phase ripple < 0.1 K while running 4x faster than 200 y).
        const bool evolved =
            advanceOrbitalWarpYearsAndSync(graphicsDevice, simulationEngine, worldState, 25.0, 512U);
        simulationEngine.shutdown();
        if (!evolved) {
            return false;
        }

        const auto& state = worldState.currentPlanetState;
        const auto& grid = worldState.planetGrid;
        double maximumSurfaceErrorKelvin = 0.0;
        double maximumLowerErrorKelvin = 0.0;
        double maximumUpperErrorKelvin = 0.0;
        double maximumOutgoingFluxRelativeError = 0.0;
        double equatorialSurfaceTemperatureSum = 0.0;
        std::uint32_t equatorialCellCount = 0U;

        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const double sineLatitude = std::clamp(grid.cellDirections[cellIndex].coordinateY, -1.0, 1.0);
            const double cosineLatitude = std::sqrt(std::max(0.0, 1.0 - sineLatitude * sineLatitude));
            if (cosineLatitude < 0.98) {
                continue;
            }
            const double dailyMeanIncidentSolar = (solarConstant / std::numbers::pi) * cosineLatitude;
            const double lowerMass = state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
            const double upperMass = state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
            const auto opticalProperties = simulation::planet::evaluateTwoLayerOpticalProperties(
                options.atmosphereConfiguration,
                lowerMass,
                upperMass,
                worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared
            );
            const auto independentEquilibrium = solveIndependentPierrehumbertEquilibrium(
                opticalProperties.lowerLayerLongwaveOpticalDepth,
                opticalProperties.upperLayerLongwaveOpticalDepth,
                solidSurfaceEmissivity,
                solidSurfaceAlbedo,
                dailyMeanIncidentSolar,
                options.spaceBackgroundTemperatureKelvin
            );
            const auto contractEquilibrium = simulation::planet::computeAnalyticTwoLayerRadiativeEquilibrium(
                opticalProperties,
                solidSurfaceEmissivity,
                solidSurfaceAlbedo,
                dailyMeanIncidentSolar,
                options.spaceBackgroundTemperatureKelvin
            );
            if (longwaveOpticalDepth > 0.0 &&
                (std::abs(independentEquilibrium.surfaceTemperatureKelvin - contractEquilibrium.surfaceTemperatureKelvin) > 1.0e-9 ||
                 std::abs(independentEquilibrium.lowerLayerTemperatureKelvin - contractEquilibrium.lowerLayerTemperatureKelvin) > 1.0e-9 ||
                 std::abs(independentEquilibrium.upperLayerTemperatureKelvin - contractEquilibrium.upperLayerTemperatureKelvin) > 1.0e-9)) {
                return false;
            }

            maximumSurfaceErrorKelvin = std::max(
                maximumSurfaceErrorKelvin,
                std::abs(state.temperatureKelvin[cellIndex] - independentEquilibrium.surfaceTemperatureKelvin)
            );
            if (longwaveOpticalDepth > 0.0) {
                maximumLowerErrorKelvin = std::max(
                    maximumLowerErrorKelvin,
                    std::abs(
                        state.atmosphereLowerLayerTemperatureKelvin[cellIndex] -
                        independentEquilibrium.lowerLayerTemperatureKelvin
                    )
                );
                maximumUpperErrorKelvin = std::max(
                    maximumUpperErrorKelvin,
                    std::abs(
                        state.atmosphereUpperLayerTemperatureKelvin[cellIndex] -
                        independentEquilibrium.upperLayerTemperatureKelvin
                    )
                );
            }
            const double outgoingFluxRelativeError =
                std::abs(
                    state.atmosphereTopOfAtmosphereOutgoingLongwaveFluxWattsPerSquareMeter[cellIndex] -
                    independentEquilibrium.absorbedSolarFluxWattsPerSquareMeter
                ) /
                std::max(independentEquilibrium.absorbedSolarFluxWattsPerSquareMeter, 1.0);
            maximumOutgoingFluxRelativeError = std::max(maximumOutgoingFluxRelativeError, outgoingFluxRelativeError);
            equatorialSurfaceTemperatureSum += state.temperatureKelvin[cellIndex];
            ++equatorialCellCount;
        }

        const double meanEquatorialSurfaceTemperature =
            equatorialSurfaceTemperatureSum / std::max<double>(1.0, static_cast<double>(equatorialCellCount));
        measuredEquatorialSurfaceTemperatures[caseIndex] = meanEquatorialSurfaceTemperature;
        const double energyDrift = std::abs(worldState.latestPlanetDiagnostics.relativeEnergyBudgetDrift);
        if (equatorialCellCount == 0U ||
            maximumSurfaceErrorKelvin > 0.25 ||
            maximumLowerErrorKelvin > 0.25 ||
            maximumUpperErrorKelvin > 0.25 ||
            maximumOutgoingFluxRelativeError > 2.0e-3 ||
            energyDrift > 1.0e-9) {
            std::fprintf(
                stderr,
                "[test-atmosphere] FAILED (Pierrehumbert opticalDepth=%.1f): maximumError(surface/lower/upper)=%.3f/%.3f/%.3f K "
                "fluxError=%.3e drift=%.3e\n",
                longwaveOpticalDepth,
                maximumSurfaceErrorKelvin,
                maximumLowerErrorKelvin,
                maximumUpperErrorKelvin,
                maximumOutgoingFluxRelativeError,
                energyDrift
            );
            return false;
        }
    }

    const bool monotonicGreenhouse =
        measuredEquatorialSurfaceTemperatures[0] + 15.0 < measuredEquatorialSurfaceTemperatures[1] &&
        measuredEquatorialSurfaceTemperatures[1] + 15.0 < measuredEquatorialSurfaceTemperatures[2] &&
        measuredEquatorialSurfaceTemperatures[2] + 10.0 < measuredEquatorialSurfaceTemperatures[3];
    if (!monotonicGreenhouse) {
        std::fprintf(
            stderr,
            "[test-atmosphere] FAILED (greenhouse monotonicity): surface(0/1/2.5/5)=%.2f/%.2f/%.2f/%.2f K\n",
            measuredEquatorialSurfaceTemperatures[0],
            measuredEquatorialSurfaceTemperatures[1],
            measuredEquatorialSurfaceTemperatures[2],
            measuredEquatorialSurfaceTemperatures[3]
        );
        return false;
    }

    std::printf(
        "[test-atmosphere] Pierrehumbert equilibrium: equatorialSurface(0/1/2.5/5)=%.2f/%.2f/%.2f/%.2f K\n",
        measuredEquatorialSurfaceTemperatures[0],
        measuredEquatorialSurfaceTemperatures[1],
        measuredEquatorialSurfaceTemperatures[2],
        measuredEquatorialSurfaceTemperatures[3]
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
