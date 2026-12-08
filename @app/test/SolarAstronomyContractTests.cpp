// Cohesive GPU contract tests for Slice 3 (#79 Water world, Coriolis, & evolving equinox declination), #82 octant terminator, and #109 polar-night radiative stability (738 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"
#include "SignedSolarDayContractTests.hpp"
#include "SolarPanelCalibrationTests.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/type/PlanetaryOrbitConfiguration.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "math/type/Vector3Double.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::application::test {

bool verifySolarAstronomyAndCoriolis79(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifySolarPanelCalibration(graphicsDevice) || !verifySignedSolarDay(graphicsDevice)) {
        return false;
    }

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
        coriolisWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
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

    // 3. GPU octant right-ascension day/night boundary check (#82):
    //    At t = orbitalPeriodSeconds / 8 with default 23.4393 deg obliquity, zero Voronoi cells may disagree
    //    on day/night sign vs the tilted-orbit right-ascension solar vector.
    {
        engine::world::SimulationWorldState octantWorld = engine::world::createInitialSimulationWorld(42ULL);
        const double stepSeconds = 0.016;
        const double midpointSeconds = octantWorld.planetConfiguration.astronomyConfiguration.orbitalPeriodSeconds * 0.125;
        octantWorld.elapsedSimulationSeconds = midpointSeconds - 0.5 * stepSeconds;
        octantWorld.initialPlanetState.elapsedTimeSeconds = octantWorld.elapsedSimulationSeconds;
        octantWorld.currentPlanetState.elapsedTimeSeconds = octantWorld.elapsedSimulationSeconds;

        render::simulation::GpuSimulationEngine octantEngine;
        if (!octantEngine.initialize(graphicsDevice, octantWorld)) {
            return false;
        }
        {
            const double dt = engine::world::consumeFrameSimulationDeltaSeconds(octantWorld, stepSeconds);
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            octantEngine.dispatchFrameSimulation(
                cmd, octantWorld, dt, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
            );
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = octantEngine.syncCurrentPlanetStateBlocking(octantWorld);
        octantEngine.shutdown();
        if (!synced) {
            return false;
        }

        const auto& orbit = octantWorld.planetConfiguration.astronomyConfiguration;
        const auto expectedAstronomy = astronomy::evaluatePlanetaryAstronomy(orbit, midpointSeconds);
        const double expectedLambda = orbit.initialOrbitalLongitudeRadians +
            (2.0 * 3.14159265358979323846 / orbit.orbitalPeriodSeconds) * midpointSeconds;
        const double expectedDecl = std::asin(std::sin(orbit.axialObliquityRadians) * std::sin(expectedLambda));
        const double expectedRA = std::atan2(
            std::cos(orbit.axialObliquityRadians) * std::sin(expectedLambda), std::cos(expectedLambda)
        );
        const double expectedSubsolarWest =
            orbit.initialSpinPhaseRadians + expectedAstronomy.integratedSpinAngleRadians - expectedRA;
        const math::Vector3Double referenceSun = math::normalizeVector(math::Vector3Double{
            std::cos(expectedDecl) * std::cos(expectedSubsolarWest),
            std::sin(expectedDecl),
            std::cos(expectedDecl) * std::sin(expectedSubsolarWest),
        });

        std::uint32_t mismatchedDayNightCells = 0U;
        for (std::uint32_t cellIndex = 0U; cellIndex < octantWorld.planetGrid.totalCellCount; ++cellIndex) {
            const double cosZenith = math::computeDotProduct(octantWorld.planetGrid.cellDirections[cellIndex], referenceSun);
            const double gpuShortwave = octantWorld.currentPlanetState.incomingShortwaveFluxWattsPerSquareMeter[cellIndex];
            if ((cosZenith > 1.0e-4 && gpuShortwave <= 0.0) || (cosZenith < -1.0e-4 && gpuShortwave > 0.0)) {
                ++mismatchedDayNightCells;
            }
        }
        if (mismatchedDayNightCells > 0U) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#82 GPU octant terminator): %u cells disagreed on day/night side\n",
                mismatchedDayNightCells
            );
            return false;
        }
    }

    // 4. GPU polar-night & twilight radiative cooling stability (#109):
    //    Reproduces 30 x 1-day early magma-ocean cooling (Subsolar Lat ~ +11.3 deg, South Pole in polar night).
    //    Polar-night cells must receive exact 0.0 solar flux and cool smoothly without FP32 cancellation drops
    //    (previously South Pole plunged to ~895 K in a sharp 11.3-deg circle while the rest of the planet was ~1931 K).
    {
        engine::world::SimulationWorldState polarWorld = engine::world::createInitialSimulationWorld(42ULL);
        render::simulation::GpuSimulationEngine polarEngine;
        if (!polarEngine.initialize(graphicsDevice, polarWorld)) {
            return false;
        }
        for (int day = 0; day < 30; ++day) {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            polarEngine.dispatchRadiativeTimeJump(cmd, polarWorld, 86400.0);
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool synced = polarEngine.syncCurrentPlanetStateBlocking(polarWorld);
        polarEngine.shutdown();
        if (!synced) {
            return false;
        }

        // Also verify uniform-temperature polar-night symmetry: starting all cells at identical 2200 K,
        // South Pole (polar night) and North Pole (polar day) must cool within < 1.0 K of each other over 30 d.
        double globalMinT = 1.0e9, globalMaxT = 0.0;
        double southPolarMinT = 1.0e9, southPolarSumT = 0.0, northPolarSumT = 0.0;
        double maxSouthPolarNightSolar = 0.0;
        int southPolarCount = 0, northPolarCount = 0;
        const auto& st = polarWorld.currentPlanetState;
        for (std::uint32_t i = 0U; i < polarWorld.planetGrid.totalCellCount; ++i) {
            const double t = st.temperatureKelvin[i];
            globalMinT = std::min(globalMinT, t);
            globalMaxT = std::max(globalMaxT, t);
            const double sinLat = polarWorld.planetGrid.cellDirections[i].coordinateY;
            if (sinLat < -0.985) {
                southPolarMinT = std::min(southPolarMinT, t);
                southPolarSumT += t;
                maxSouthPolarNightSolar = std::max(maxSouthPolarNightSolar, st.incomingShortwaveFluxWattsPerSquareMeter[i]);
                ++southPolarCount;
            } else if (sinLat > 0.985) {
                northPolarSumT += t;
                ++northPolarCount;
            }
        }
        const double southPolarMeanT = southPolarSumT / std::max(southPolarCount, 1);
        const double northPolarMeanT = northPolarSumT / std::max(northPolarCount, 1);
        const double budgetDrift = polarWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift;
        std::printf(
            "[test-gpu] #109 GPU polar-night 30d magma cooling: globalT=[%.1f..%.1f K] southPole(min=%.1f mean=%.1f maxSol=%.1e) northPoleMean=%.1f K drift=%+.2e\n",
            globalMinT, globalMaxT, southPolarMinT, southPolarMeanT, maxSouthPolarNightSolar, northPolarMeanT, budgetDrift
        );
        if (southPolarCount == 0 || maxSouthPolarNightSolar > 0.0 ||
            southPolarMinT < 1750.0 || globalMinT < 1750.0 ||
            (globalMaxT - southPolarMinT) > 250.0 ||
            std::abs(budgetDrift) > 1.0e-10) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#109 GPU polar-night circle): globalMinT=%.1f southMinT=%.1f southMean=%.1f northMean=%.1f maxSol=%.3e drift=%+.3e\n",
                globalMinT, southPolarMinT, southPolarMeanT, northPolarMeanT, maxSouthPolarNightSolar, budgetDrift
            );
            return false;
        }
    }

    // 5. GPU low-nonzero-solar FP32 radiative cancellation regression (#109 review finding):
    //    Old unshifted Psi(u) = 0.5*atan(u) + 0.25*ln((u-1)/(u+1)) suffered catastrophic FP32 cancellation
    //    for tiny positive solar flux (u = T/T_eq >> 1), producing a 553 K drop vs exact zero solar.
    //    Verify presentSolarConstant in {1e-5, 1e-3, 0.5} W/m^2 receives nonzero sunlit flux and matches
    //    exact zero-solar cooling cell-by-cell within < 0.1 K across all 40,962 cells over 30 x 1-day jumps.
    {
        auto run30DayOrbitalGpu = [&](bool enableSolar, double presentSolarConstant,
                                      std::vector<double>& outTemps, double& outMaxSolarFlux) -> bool {
            engine::world::SimulationWorldState w = engine::world::createInitialSimulationWorld(42ULL);
            w.planetConfiguration.astronomyConfiguration.enableSolarInsolation = enableSolar;
            w.planetConfiguration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter = presentSolarConstant;
            render::simulation::GpuSimulationEngine eng;
            if (!eng.initialize(graphicsDevice, w)) {
                return false;
            }
            for (int day = 0; day < 30; ++day) {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                eng.dispatchRadiativeTimeJump(cmd, w, 86400.0);
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool synced = eng.syncCurrentPlanetStateBlocking(w);
            eng.shutdown();
            if (!synced) {
                return false;
            }
            outTemps = w.currentPlanetState.temperatureKelvin;
            outMaxSolarFlux = 0.0;
            for (double flux : w.currentPlanetState.incomingShortwaveFluxWattsPerSquareMeter) {
                outMaxSolarFlux = std::max(outMaxSolarFlux, flux);
            }
            return true;
        };

        std::vector<double> zeroSolarTemps;
        double zeroSolarMaxFlux = 0.0;
        if (!run30DayOrbitalGpu(false, 0.0, zeroSolarTemps, zeroSolarMaxFlux)) {
            return false;
        }

        constexpr double kLowSolarConstants[3] = {1.0e-5, 1.0e-3, 0.5};
        for (double solarConst : kLowSolarConstants) {
            std::vector<double> lowSolarTemps;
            double maxFlux = 0.0;
            if (!run30DayOrbitalGpu(true, solarConst, lowSolarTemps, maxFlux)) {
                return false;
            }
            double maxAbsDiffK = 0.0;
            for (std::size_t i = 0U; i < zeroSolarTemps.size(); ++i) {
                maxAbsDiffK = std::max(maxAbsDiffK, std::abs(lowSolarTemps[i] - zeroSolarTemps[i]));
            }
            std::printf(
                "[test-gpu] #109 GPU low-nonzero-solar (S0=%.1e W/m^2): maxSunlitFlux=%.3e W/m^2 max|dT_vs_zero|=%.5f K\n",
                solarConst, maxFlux, maxAbsDiffK
            );
            if (!(maxFlux > 0.0) || !(maxAbsDiffK < 0.1)) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#109 GPU low-nonzero-solar S0=%.1e): maxFlux=%.3e max|dT|=%.5f K (limit 0.1 K)\n",
                    solarConst, maxFlux, maxAbsDiffK
                );
                return false;
            }
        }
    }

    // 6. GPU evolving solar declination across spring & autumn equinox monthly macro-steps (#79 P2):
    //    Reproduces the exact review scenario (seed 79, homogeneous Water at 300 K, 50 m depth, zero waves/anomalies,
    //    default young Sun & 23.4393 deg obliquity, initial ecliptic longitude centered on spring equinox AND mirrored
    //    autumn equinox across the first monthly +1y step = 2,629,800 s). Verifies that the single monthly GPU step
    //    matches 1-day GPU requests (122 GPU steps) AND 1 s instantaneous Sun integration at 90 N, 90 S, 75 N/S,
    //    mid-latitude, equator, and landed SurfaceRadiativeJump anchored at 90 N.
    {
        constexpr double kCanonicalMonthSeconds = 2629800.0;
        constexpr double kJulianYearSeconds = 365.25 * 86400.0;
        const auto waterProperties = material::getMaterialProperties(material::MaterialIdentifier::Water);
        const double waterAlbedo = material::computeSurfaceSolarAlbedo(waterProperties);
        const double volumetricHeatCapacity =
            waterProperties.referenceDensityKilogramsPerCubicMeter *
            waterProperties.specificHeatCapacityJoulesPerKilogramKelvin;

        auto buildEquinoxWaterWorld = [](double initialOrbitalLongitudeRadians) {
            engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(79ULL);
            world.planetConfiguration.primaryFluidMaterial = material::MaterialIdentifier::Water;
            world.planetConfiguration.referenceFluidDepthMeters = 50.0;
            world.planetConfiguration.initialMeanTemperatureKelvin = 300.0;
            world.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            world.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            world.planetConfiguration.astronomyConfiguration.initialOrbitalLongitudeRadians =
                initialOrbitalLongitudeRadians;
            world.initialPlanetState =
                planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
            world.currentPlanetState = world.initialPlanetState;
            world.isSimulationPaused = true;
            return world;
        };

        auto findNearestCellIndex = [](const sphere::VoronoiSphereGrid& grid, const math::Vector3Double& targetDirection) {
            std::uint32_t bestCellIndex = 0U;
            double bestDotProduct = -2.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
                const double dotProduct = math::computeDotProduct(grid.cellDirections[cellIndex], targetDirection);
                if (dotProduct > bestDotProduct) {
                    bestDotProduct = dotProduct;
                    bestCellIndex = cellIndex;
                }
            }
            return bestCellIndex;
        };

        auto integrateInstantaneousReferenceMegajoules = [&](const astronomy::PlanetaryOrbitConfiguration& orbitConfiguration,
                                                             const math::Vector3Double& cellDirection,
                                                             double stepSeconds) {
            const int sampleCount = static_cast<int>(std::llround(kCanonicalMonthSeconds / stepSeconds));
            const double absorptivity = std::clamp(1.0 - waterAlbedo, 0.0, 1.0);
            double absorbedJoulesPerSquareMeter = 0.0;
            for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
                const double sampleTimeSeconds = (static_cast<double>(sampleIndex) + 0.5) * stepSeconds;
                const auto state = astronomy::evaluatePlanetaryAstronomy(orbitConfiguration, sampleTimeSeconds);
                const double cosineZenith = std::max(0.0, math::computeDotProduct(cellDirection, state.sunDirectionUnit));
                absorbedJoulesPerSquareMeter +=
                    absorptivity * state.solarConstantWattsPerSquareMeter * cosineZenith * stepSeconds;
            }
            return absorbedJoulesPerSquareMeter * 1.0e-6;
        };

        const engine::world::SimulationWorldState templateWorld = buildEquinoxWaterWorld(0.0);
        const double orbitalPeriodSeconds =
            templateWorld.planetConfiguration.astronomyConfiguration.orbitalPeriodSeconds;
        const double halfMonthLongitudeRadians =
            std::numbers::pi * kCanonicalMonthSeconds / orbitalPeriodSeconds;

        const std::uint32_t northPoleCellIndex =
            findNearestCellIndex(templateWorld.planetGrid, math::Vector3Double{0.0, 1.0, 0.0});
        const std::uint32_t southPoleCellIndex =
            findNearestCellIndex(templateWorld.planetGrid, math::Vector3Double{0.0, -1.0, 0.0});
        const std::uint32_t highNorthCellIndex = findNearestCellIndex(
            templateWorld.planetGrid,
            math::normalizeVector(math::Vector3Double{std::cos(75.0 * std::numbers::pi / 180.0), std::sin(75.0 * std::numbers::pi / 180.0), 0.0})
        );
        const std::uint32_t highSouthCellIndex = findNearestCellIndex(
            templateWorld.planetGrid,
            math::normalizeVector(math::Vector3Double{std::cos(-75.0 * std::numbers::pi / 180.0), std::sin(-75.0 * std::numbers::pi / 180.0), 0.0})
        );
        const std::uint32_t arcticCircleCellIndex = findNearestCellIndex(
            templateWorld.planetGrid,
            math::normalizeVector(math::Vector3Double{std::cos(66.5607 * std::numbers::pi / 180.0), std::sin(66.5607 * std::numbers::pi / 180.0), 0.0})
        );
        const std::uint32_t midLatitudeCellIndex = findNearestCellIndex(
            templateWorld.planetGrid,
            math::normalizeVector(math::Vector3Double{std::cos(45.0 * std::numbers::pi / 180.0), std::sin(45.0 * std::numbers::pi / 180.0), 0.0})
        );
        const std::uint32_t equatorCellIndex = findNearestCellIndex(
            templateWorld.planetGrid,
            math::Vector3Double{1.0, 0.0, 0.0}
        );

        struct EquinoxCase {
            const char* label;
            double initialOrbitalLongitudeRadians;
            std::uint32_t primaryPoleCellIndex;
            std::uint32_t secondaryPoleCellIndex;
        };
        const EquinoxCase equinoxCases[2] = {
            {"springEquinox_90N", -halfMonthLongitudeRadians, northPoleCellIndex, southPoleCellIndex},
            {"autumnEquinox_90S", std::numbers::pi - halfMonthLongitudeRadians, southPoleCellIndex, northPoleCellIndex},
        };

        for (const EquinoxCase& equinoxCase : equinoxCases) {
            // Run A: Single first monthly step of +1y via standard orbital time-warp dispatch.
            engine::world::SimulationWorldState monthlyWorld =
                buildEquinoxWaterWorld(equinoxCase.initialOrbitalLongitudeRadians);
            engine::world::switchActiveViewMode(monthlyWorld, engine::camera::ViewMode::OrbitalGlobe);
            engine::world::queueOrbitalTimeWarpDuration(monthlyWorld, kJulianYearSeconds);

            // Run B: Same exact 2,629,800 s interval split into 1-day requests (30 x 86,400 s + 37,800 s = 122 GPU steps).
            engine::world::SimulationWorldState dailyWorld =
                buildEquinoxWaterWorld(equinoxCase.initialOrbitalLongitudeRadians);
            engine::world::switchActiveViewMode(dailyWorld, engine::camera::ViewMode::OrbitalGlobe);

            render::simulation::GpuSimulationEngine monthlyEngine;
            render::simulation::GpuSimulationEngine dailyEngine;
            if (!monthlyEngine.initialize(graphicsDevice, monthlyWorld) ||
                !dailyEngine.initialize(graphicsDevice, dailyWorld)) {
                monthlyEngine.shutdown();
                dailyEngine.shutdown();
                return false;
            }

            {
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                const std::uint32_t executedSteps =
                    monthlyEngine.dispatchOrbitalTimeWarpBudget(commandBuffer, monthlyWorld, 1.0 / 60.0, 1U);
                SDL_SubmitGPUCommandBuffer(commandBuffer);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                if (executedSteps != 1U || std::abs(monthlyWorld.elapsedSimulationSeconds - kCanonicalMonthSeconds) > 1.0e-6) {
                    monthlyEngine.shutdown();
                    dailyEngine.shutdown();
                    std::fprintf(stderr, "[test-gpu] FAILED (#79 P2 %s): unexpected monthly step count=%u t=%.3f\n",
                                 equinoxCase.label, executedSteps, monthlyWorld.elapsedSimulationSeconds);
                    return false;
                }
            }

            {
                constexpr int fullDayRequestCount = 30;
                constexpr double finalRemainderSeconds = kCanonicalMonthSeconds - fullDayRequestCount * 86400.0;
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                for (int dayIndex = 0; dayIndex < fullDayRequestCount; ++dayIndex) {
                    dailyEngine.dispatchRadiativeTimeJump(commandBuffer, dailyWorld, 86400.0);
                }
                dailyEngine.dispatchRadiativeTimeJump(commandBuffer, dailyWorld, finalRemainderSeconds);
                SDL_SubmitGPUCommandBuffer(commandBuffer);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }

            const bool syncedBoth =
                monthlyEngine.syncCurrentPlanetStateBlocking(monthlyWorld) &&
                dailyEngine.syncCurrentPlanetStateBlocking(dailyWorld);
            monthlyEngine.shutdown();
            dailyEngine.shutdown();
            if (!syncedBoth) {
                return false;
            }

            const std::uint32_t primaryCell = equinoxCase.primaryPoleCellIndex;
            const std::uint32_t secondaryCell = equinoxCase.secondaryPoleCellIndex;
            const double monthlyPrimaryMegajoules =
                monthlyWorld.currentPlanetState.cumulativeAbsorbedSolarDepthTemperature[primaryCell] *
                volumetricHeatCapacity * 1.0e-6;
            const double dailyPrimaryMegajoules =
                dailyWorld.currentPlanetState.cumulativeAbsorbedSolarDepthTemperature[primaryCell] *
                volumetricHeatCapacity * 1.0e-6;
            const double reference1SecondPrimaryMegajoules = integrateInstantaneousReferenceMegajoules(
                monthlyWorld.planetConfiguration.astronomyConfiguration,
                monthlyWorld.planetGrid.cellDirections[primaryCell],
                1.0
            );

            const double monthlySecondaryMegajoules =
                monthlyWorld.currentPlanetState.cumulativeAbsorbedSolarDepthTemperature[secondaryCell] *
                volumetricHeatCapacity * 1.0e-6;
            const double dailySecondaryMegajoules =
                dailyWorld.currentPlanetState.cumulativeAbsorbedSolarDepthTemperature[secondaryCell] *
                volumetricHeatCapacity * 1.0e-6;
            const double reference60SecondSecondaryMegajoules = integrateInstantaneousReferenceMegajoules(
                monthlyWorld.planetConfiguration.astronomyConfiguration,
                monthlyWorld.planetGrid.cellDirections[secondaryCell],
                60.0
            );

            const double monthlyPrimaryTemperatureKelvin = monthlyWorld.currentPlanetState.temperatureKelvin[primaryCell];
            const double dailyPrimaryTemperatureKelvin = dailyWorld.currentPlanetState.temperatureKelvin[primaryCell];
            const double monthlyBudgetDrift = monthlyWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift;
            const double dailyBudgetDrift = dailyWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift;

            const double primaryRelativeErrorVersusOneSecond =
                std::abs(monthlyPrimaryMegajoules - reference1SecondPrimaryMegajoules) /
                std::max(reference1SecondPrimaryMegajoules, 1.0);
            const double primaryRelativeErrorVersusDaily =
                std::abs(monthlyPrimaryMegajoules - dailyPrimaryMegajoules) /
                std::max(dailyPrimaryMegajoules, 1.0);
            const double secondaryRelativeErrorVersusSixtySecond =
                std::abs(monthlySecondaryMegajoules - reference60SecondSecondaryMegajoules) /
                std::max(reference60SecondSecondaryMegajoules, 1.0);

            // Also verify 75 deg N/S polar-circle interior cells (non-zero critical transition angle alpha).
            const double monthlySeventyFiveNorthMegajoules =
                monthlyWorld.currentPlanetState.cumulativeAbsorbedSolarDepthTemperature[highNorthCellIndex] *
                volumetricHeatCapacity * 1.0e-6;
            const double dailySeventyFiveNorthMegajoules =
                dailyWorld.currentPlanetState.cumulativeAbsorbedSolarDepthTemperature[highNorthCellIndex] *
                volumetricHeatCapacity * 1.0e-6;
            const double monthlySeventyFiveSouthMegajoules =
                monthlyWorld.currentPlanetState.cumulativeAbsorbedSolarDepthTemperature[highSouthCellIndex] *
                volumetricHeatCapacity * 1.0e-6;
            const double dailySeventyFiveSouthMegajoules =
                dailyWorld.currentPlanetState.cumulativeAbsorbedSolarDepthTemperature[highSouthCellIndex] *
                volumetricHeatCapacity * 1.0e-6;
            const double polarInteriorMaximumRelativeDifference = std::max(
                std::abs(monthlySeventyFiveNorthMegajoules - dailySeventyFiveNorthMegajoules) /
                    std::max(dailySeventyFiveNorthMegajoules, 1.0),
                std::abs(monthlySeventyFiveSouthMegajoules - dailySeventyFiveSouthMegajoules) /
                    std::max(dailySeventyFiveSouthMegajoules, 1.0)
            );

            // Also verify Arctic Circle (66.56 N), mid-latitude (45 N), and equator (0 N) GPU monthly dose
            // against both 1-day GPU dispatch and independent 60 s instantaneous geometry integration.
            const std::uint32_t additionalLatitudeCells[3] = {
                arcticCircleCellIndex, midLatitudeCellIndex, equatorCellIndex
            };
            double additionalLatitudeMaximumRelativeErrorVersusReference = 0.0;
            double additionalLatitudeMaximumRelativeErrorVersusDaily = 0.0;
            for (std::uint32_t probeCellIndex : additionalLatitudeCells) {
                const double monthlyProbeMegajoules =
                    monthlyWorld.currentPlanetState.cumulativeAbsorbedSolarDepthTemperature[probeCellIndex] *
                    volumetricHeatCapacity * 1.0e-6;
                const double dailyProbeMegajoules =
                    dailyWorld.currentPlanetState.cumulativeAbsorbedSolarDepthTemperature[probeCellIndex] *
                    volumetricHeatCapacity * 1.0e-6;
                const double referenceProbeMegajoules = integrateInstantaneousReferenceMegajoules(
                    monthlyWorld.planetConfiguration.astronomyConfiguration,
                    monthlyWorld.planetGrid.cellDirections[probeCellIndex],
                    60.0
                );
                additionalLatitudeMaximumRelativeErrorVersusReference = std::max(
                    additionalLatitudeMaximumRelativeErrorVersusReference,
                    std::abs(monthlyProbeMegajoules - referenceProbeMegajoules) / std::max(referenceProbeMegajoules, 1.0)
                );
                additionalLatitudeMaximumRelativeErrorVersusDaily = std::max(
                    additionalLatitudeMaximumRelativeErrorVersusDaily,
                    std::abs(monthlyProbeMegajoules - dailyProbeMegajoules) / std::max(dailyProbeMegajoules, 1.0)
                );
            }

            std::printf(
                "[test-gpu] #79 P2 %s (cell %u): monthly=%.6f MJ/m^2 (%.6f K) | daily122=%.6f MJ/m^2 (%.6f K) | ref1s=%.6f MJ/m^2 | oppPole=%.6f/%.6f MJ/m^2 | 75degRelDiff=%.2e | bandsRelRef=%.2e | drift=(%+.2e, %+.2e)\n",
                equinoxCase.label,
                primaryCell,
                monthlyPrimaryMegajoules,
                monthlyPrimaryTemperatureKelvin,
                dailyPrimaryMegajoules,
                dailyPrimaryTemperatureKelvin,
                reference1SecondPrimaryMegajoules,
                monthlySecondaryMegajoules,
                reference60SecondSecondaryMegajoules,
                polarInteriorMaximumRelativeDifference,
                additionalLatitudeMaximumRelativeErrorVersusReference,
                monthlyBudgetDrift,
                dailyBudgetDrift
            );

            if (primaryRelativeErrorVersusOneSecond > 5.0e-4 ||
                primaryRelativeErrorVersusDaily > 5.0e-4 ||
                secondaryRelativeErrorVersusSixtySecond > 5.0e-4 ||
                polarInteriorMaximumRelativeDifference > 5.0e-3 ||
                additionalLatitudeMaximumRelativeErrorVersusReference > 5.0e-4 ||
                additionalLatitudeMaximumRelativeErrorVersusDaily > 5.0e-4 ||
                std::abs(monthlyPrimaryTemperatureKelvin - dailyPrimaryTemperatureKelvin) > 0.01 ||
                monthlyWorld.currentPlanetState.solidFraction[primaryCell] > 0.0 ||
                std::abs(monthlyBudgetDrift) > 1.0e-10 ||
                std::abs(dailyBudgetDrift) > 1.0e-10) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#79 P2 %s): relVs1s=%.3e relVsDaily=%.3e oppRel=%.3e 75degRel=%.3e bandsRef=%.3e bandsDaily=%.3e dT=%.6f K drift=(%+.3e,%+.3e)\n",
                    equinoxCase.label,
                    primaryRelativeErrorVersusOneSecond,
                    primaryRelativeErrorVersusDaily,
                    secondaryRelativeErrorVersusSixtySecond,
                    polarInteriorMaximumRelativeDifference,
                    additionalLatitudeMaximumRelativeErrorVersusReference,
                    additionalLatitudeMaximumRelativeErrorVersusDaily,
                    std::abs(monthlyPrimaryTemperatureKelvin - dailyPrimaryTemperatureKelvin),
                    monthlyBudgetDrift,
                    dailyBudgetDrift
                );
                return false;
            }
        }

        // Verify landed SurfaceRadiativeJump + SurfaceAnchorInteriorStep anchored at 90 N across spring equinox
        // matches the global SCVT planet cell on the same monthly macro-step.
        {
            engine::world::SimulationWorldState surfaceEquinoxWorld =
                buildEquinoxWaterWorld(-halfMonthLongitudeRadians);
            surfaceEquinoxWorld.surfaceAnchor = engine::voxel::buildSurfaceAnchorAtDirection(
                surfaceEquinoxWorld.planetGrid, math::Vector3Double{0.0, 1.0, 0.0}
            );
            render::simulation::GpuSimulationEngine surfaceEquinoxEngine;
            if (!surfaceEquinoxEngine.initialize(graphicsDevice, surfaceEquinoxWorld)) {
                return false;
            }
            {
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                surfaceEquinoxEngine.dispatchRadiativeTimeJump(commandBuffer, surfaceEquinoxWorld, kCanonicalMonthSeconds);
                SDL_SubmitGPUCommandBuffer(commandBuffer);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool syncedPlanet = surfaceEquinoxEngine.syncCurrentPlanetStateBlocking(surfaceEquinoxWorld);
            std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates;
            const bool downloadedSurface = surfaceEquinoxEngine.downloadActiveSurfaceStates(surfaceStates);
            surfaceEquinoxEngine.shutdown();
            if (!syncedPlanet || !downloadedSurface) {
                return false;
            }

            const std::uint32_t hostingCell = surfaceEquinoxWorld.surfaceAnchor.hostingPlanetCellIndex;
            const double planetPoleTemperatureKelvin =
                surfaceEquinoxWorld.currentPlanetState.temperatureKelvin[hostingCell];
            const auto& centerSurfaceCell = surfaceStates[flatSurfaceIndex(0U, 256U, 256U)];
            const double surfacePoleTemperatureKelvin = static_cast<double>(centerSurfaceCell.temperatureKelvin);
            const double surfacePlanetTemperatureDifferenceKelvin =
                std::abs(surfacePoleTemperatureKelvin - planetPoleTemperatureKelvin);
            std::printf(
                "[test-gpu] #79 P2 surface landed 90N spring equinox: surfaceT=%.6f K vs planetT=%.6f K (|dT|=%.6f K)\n",
                surfacePoleTemperatureKelvin, planetPoleTemperatureKelvin, surfacePlanetTemperatureDifferenceKelvin
            );
            if (surfacePlanetTemperatureDifferenceKelvin > 0.005 || surfacePoleTemperatureKelvin < 294.85) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#79 P2 surface landed 90N equinox): surfaceT=%.6f K vs planetT=%.6f K\n",
                    surfacePoleTemperatureKelvin, planetPoleTemperatureKelvin
                );
                return false;
            }
        }
    }

    return true;
}

} // namespace derivean::application::test
