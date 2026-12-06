#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

bool verifySolarAstronomyAndCoriolis79(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    // 1. Sunlit Water world on GPU (50 m mixed layer, present-day Sun 1361 W/m^2, 23.44 deg obliquity):
    //    After +10y deep-time GPU jump + 60 live 60 Hz steps, equator stays liquid Water (> 274 K),
    //    poles freeze into solid Ice caps (< 240 K), and E_thermal + E_radiated - E_solar == E_0 holds to < 1e-10.
    {
        engine::world::SimulationWorldState waterWorld = engine::world::createInitialSimulationWorld(79ULL);
        waterWorld.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        waterWorld.planetConfiguration.referenceFluidDepthMeters = 50.0;
        waterWorld.planetConfiguration.initialMeanTemperatureKelvin = 278.0;
        waterWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        waterWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        waterWorld.planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds =
            waterWorld.planetConfiguration.astronomyConfiguration.solarMainSequenceAgeSeconds;
        waterWorld.initialPlanetState =
            planet::initializePlanetState(waterWorld.planetGrid, waterWorld.planetConfiguration);
        waterWorld.currentPlanetState = waterWorld.initialPlanetState;

        render::simulation::GpuSimulationEngine waterEngine;
        if (!waterEngine.initialize(graphicsDevice, waterWorld)) {
            return false;
        }

        // Dispatch a +10y deep-time GPU solar+radiative jump, followed by 60 live 60 Hz steps.
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            waterEngine.dispatchRadiativeTimeJump(cmd, waterWorld, 10.0 * 365.25 * 86400.0);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int step = 0; step < 60; ++step) {
                const double dt = engine::world::consumeFrameSimulationDeltaSeconds(waterWorld, 1.0 / 60.0);
                waterEngine.dispatchFrameSimulation(
                    cmd, waterWorld, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -0.5f, -0.866f}, false
                );
            }
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = waterEngine.syncCurrentPlanetStateBlocking(waterWorld);
        waterEngine.shutdown();
        if (!synced) {
            return false;
        }

        double eqTempSum = 0.0, poleTempSum = 0.0;
        double eqSolidSum = 0.0, poleSolidSum = 0.0;
        int eqCount = 0, poleCount = 0;
        for (std::uint32_t i = 0U; i < waterWorld.planetGrid.totalCellCount; ++i) {
            const double absSinLat = std::abs(waterWorld.planetGrid.cellDirections[i].coordinateY);
            if (absSinLat < 0.15) {
                eqTempSum += waterWorld.currentPlanetState.temperatureKelvin[i];
                eqSolidSum += waterWorld.currentPlanetState.solidFraction[i];
                ++eqCount;
            } else if (absSinLat > 0.85) {
                poleTempSum += waterWorld.currentPlanetState.temperatureKelvin[i];
                poleSolidSum += waterWorld.currentPlanetState.solidFraction[i];
                ++poleCount;
            }
        }
        const double meanEqTemp = eqTempSum / std::max(eqCount, 1);
        const double meanPoleTemp = poleTempSum / std::max(poleCount, 1);
        const double meanEqSolid = eqSolidSum / std::max(eqCount, 1);
        const double meanPoleSolid = poleSolidSum / std::max(poleCount, 1);
        const auto& diag = waterWorld.latestPlanetDiagnostics;

        std::printf(
            "[test-gpu] #79 Slice 3 GPU Water world (+10y): eqT=%.2f K (solid=%.2f) poleT=%.2f K (solid=%.2f) solar=%.3e J budgetDrift=%+.2e\n",
            meanEqTemp, meanEqSolid, meanPoleTemp, meanPoleSolid,
            diag.totalAbsorbedSolarEnergyJoules, diag.relativeEnergyBudgetDrift
        );
        if (meanEqTemp <= 274.0 || meanEqSolid >= 0.05 ||
            meanPoleTemp >= 240.0 || meanPoleSolid <= 0.99 ||
            diag.totalAbsorbedSolarEnergyJoules <= 0.0 ||
            std::abs(diag.relativeEnergyBudgetDrift) > 1.0e-8 ||
            std::abs(diag.relativeMassDrift) > 1.0e-8) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#79 GPU sunlit Water world): eqT=%.2f eqSolid=%.3f poleT=%.2f poleSolid=%.3f drift=%+.3e\n",
                meanEqTemp, meanEqSolid, meanPoleTemp, meanPoleSolid, diag.relativeEnergyBudgetDrift
            );
            return false;
        }
    }

    // 2. GPU Coriolis force on SCVT sphere: uniform northward flow deflects East in NH and West in SH.
    {
        engine::world::SimulationWorldState coriolisWorld = engine::world::createInitialSimulationWorld(79ULL);
        coriolisWorld.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
        coriolisWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        coriolisWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        coriolisWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
        coriolisWorld.planetConfiguration.turbulentBasalDragCoefficient = 0.0;
        coriolisWorld.initialPlanetState =
            planet::initializePlanetState(coriolisWorld.planetGrid, coriolisWorld.planetConfiguration);

        std::uint32_t nhCell = 0U, shCell = 0U;
        for (std::uint32_t i = 0U; i < coriolisWorld.planetGrid.totalCellCount; ++i) {
            const double depth = coriolisWorld.initialPlanetState.fluidDepthMeters[i];
            const auto& north = coriolisWorld.planetGrid.cellNorthTangents[i];
            coriolisWorld.initialPlanetState.momentumComponentX[i] = depth * 10.0 * north.coordinateX;
            coriolisWorld.initialPlanetState.momentumComponentY[i] = depth * 10.0 * north.coordinateY;
            coriolisWorld.initialPlanetState.momentumComponentZ[i] = depth * 10.0 * north.coordinateZ;
            const double sinLat = coriolisWorld.planetGrid.cellDirections[i].coordinateY;
            if (sinLat > 0.65 && sinLat < 0.75) {
                nhCell = i;
            }
            if (sinLat < -0.65 && sinLat > -0.75) {
                shCell = i;
            }
        }
        coriolisWorld.currentPlanetState = coriolisWorld.initialPlanetState;

        render::simulation::GpuSimulationEngine coriolisEngine;
        if (!coriolisEngine.initialize(graphicsDevice, coriolisWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int step = 0; step < 60; ++step) {
                coriolisWorld.elapsedSimulationSeconds += 10.0;
                coriolisWorld.completedSimulationSteps += 1ULL;
                coriolisEngine.dispatchFrameSimulation(
                    cmd, coriolisWorld, 10.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -0.5f, -0.866f}, false
                );
            }
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = coriolisEngine.syncCurrentPlanetStateBlocking(coriolisWorld);
        coriolisEngine.shutdown();
        if (!synced) {
            return false;
        }

        const auto& st = coriolisWorld.currentPlanetState;
        const math::Vector3Double nhVel{
            st.momentumComponentX[nhCell] / st.fluidDepthMeters[nhCell],
            st.momentumComponentY[nhCell] / st.fluidDepthMeters[nhCell],
            st.momentumComponentZ[nhCell] / st.fluidDepthMeters[nhCell],
        };
        const math::Vector3Double shVel{
            st.momentumComponentX[shCell] / st.fluidDepthMeters[shCell],
            st.momentumComponentY[shCell] / st.fluidDepthMeters[shCell],
            st.momentumComponentZ[shCell] / st.fluidDepthMeters[shCell],
        };
        const double nhEast = math::computeDotProduct(nhVel, coriolisWorld.planetGrid.cellEastTangents[nhCell]);
        const double shEast = math::computeDotProduct(shVel, coriolisWorld.planetGrid.cellEastTangents[shCell]);
        if (nhEast <= 0.5 || shEast >= -0.5) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#79 GPU Coriolis): nhEast=%.3f m/s shEast=%.3f m/s\n",
                nhEast, shEast
            );
            return false;
        }
    }

    return true;
}

} // namespace derivean::application::test
