#include "runner/fn/SubmitSimulationFrame.hpp"
#include "interior/differentiation/DifferentiationChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "interior/mantle/fn/MantleThermalProperties.hpp"
#include "interior/lithosphere/fn/ComputeLithosphereProperties.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::differentiation {

// 10. Regression (#95 & #112 direct GPU crust mass/volume cap & felsic remelt + re-extraction contract):
//     Cell 0: 34,900 m @ f=0.85 solid column across 2 consecutive GPU steps (must cap <= 35,000 m with zero total & felsic mass loss).
//     Cell 1: pre-existing over-cap 37,361.49 m @ f=0.85 column across 2 consecutive GPU steps (zero mass loss, preserved thickness).
//     Cell 2: 6,000 m @ f=0.75 hot molten surface column: Step 1 remelts & returns felsic mass to mantle; Step 2 cools & re-extracts
//             from the enriched mantle while conserving both total silicate mass and felsic component mass.
bool verifyCrustMassCap(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    engine::world::SimulationWorldState capWorld = engine::world::createInitialSimulationWorld(95ULL);
    capWorld.planetConfiguration.enableRadiativeCoolingToSpace = true;
    capWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    capWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = true;
    capWorld.planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy = true;
    capWorld.initialPlanetState = planet::initializePlanetState(capWorld.planetGrid, capWorld.planetConfiguration);

    const auto& cfg = capWorld.planetConfiguration.interiorConfiguration;
    const auto primaryMat = capWorld.initialPlanetState.primaryFluidMaterial;
    const double upperRefTemp = simulation::interior::computeUpperMantleInitialReferenceTemperatureKelvin(cfg);
    const double upperDeltaHotPlume = 2050.0 - cfg.initialMantlePotentialTemperatureKelvin;
    const double upperDelta1850 = 1850.0 - cfg.initialMantlePotentialTemperatureKelvin;

    auto configureColumn = [&](std::uint32_t idx, double hM, double f, double surfTempK, double lidM, double mantleDelta) {
        const double rho = simulation::interior::computeCrustBulkDensityKilogramsPerCubicMeter(cfg, f);
        const double mCrust = hM * rho;
        const double mFels = mCrust * f;
        const double hFluid = capWorld.initialPlanetState.fluidDepthMeters[idx];
        const double theta = material::computeSpecificEnthalpyEquivalentKelvin(surfTempK, primaryMat);
        const auto eq = material::equilibratePhaseFromEnthalpy(theta, primaryMat);
        capWorld.initialPlanetState.depthTemperatureProduct[idx] = hFluid * theta;
        capWorld.initialPlanetState.temperatureKelvin[idx] = eq.temperatureKelvin;
        capWorld.initialPlanetState.solidFraction[idx] = eq.solidFraction;
        capWorld.initialPlanetState.crustThicknessMeters[idx] = lidM;
        capWorld.initialPlanetState.mantleTemperatureDeltaKelvin[idx] = mantleDelta;
        capWorld.initialPlanetState.chemicalCrustThicknessMeters[idx] = hM;
        capWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[idx] = mCrust;
        capWorld.initialPlanetState.mantleSourceMassDeltaKilogramsPerSquareMeter[idx] = -mCrust;
        capWorld.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[idx] = -mFels;
        capWorld.initialPlanetState.crustFelsicFraction[idx] = f;
        capWorld.initialPlanetState.crustBulkDensityKilogramsPerCubicMeter[idx] = rho;
        capWorld.initialPlanetState.lithosphereThicknessMeters[idx] =
            simulation::interior::computeMechanicalLithosphereThicknessMeters(cfg, lidM, hM, eq.temperatureKelvin, upperRefTemp);
    };

    constexpr std::uint32_t kCellNearCap = 0U;
    constexpr std::uint32_t kCellOverCap = 5000U;
    constexpr std::uint32_t kCellRemelt = 10000U;
    constexpr std::uint32_t kCellHitCap = 15000U;
    configureColumn(kCellNearCap, 34900.0, 0.85, 400.0, 0.0, upperDeltaHotPlume);
    configureColumn(kCellOverCap, 37361.49, 0.85, 400.0, 0.0, upperDelta1850);
    configureColumn(kCellRemelt, 6000.0, 0.75, 2050.0, 0.0, upperDelta1850);
    configureColumn(kCellHitCap, 34995.0, 0.85, 400.0, 0.0, upperDelta1850);
    capWorld.currentPlanetState = capWorld.initialPlanetState;
    const double initialFelsicCell2 =
        capWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] * 0.75;

    render::simulation::GpuSimulationEngine capEngine;
    if (!capEngine.initialize(graphicsDevice, capWorld)) {
        return false;
    }

    // Step 1 (10d): Cell kCellRemelt actively remelts while molten above solidus and returns felsic mass to mantle.
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        capEngine.dispatchRadiativeTimeJump(cmd, capWorld, 10.0 * 86400.0);
        submitSimulationFrame(cmd, capEngine);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        if (!capEngine.syncCurrentPlanetStateBlocking(capWorld)) {
            capEngine.shutdown();
            return false;
        }
    }
    const auto remeltSnapshot = capWorld.currentPlanetState;
    const double c2RemeltMassDrift =
        std::abs(remeltSnapshot.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] +
                 remeltSnapshot.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellRemelt]) /
        std::max(capWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt], 1.0);
    const double c2RemeltFelsicDrift =
        std::abs(remeltSnapshot.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] * remeltSnapshot.crustFelsicFraction[kCellRemelt] +
                 remeltSnapshot.mantleFelsicMassDeltaKilogramsPerSquareMeter[kCellRemelt]) /
        std::max(initialFelsicCell2, 1.0);
    const double c2FelsicReturned =
        remeltSnapshot.mantleFelsicMassDeltaKilogramsPerSquareMeter[kCellRemelt] -
        capWorld.initialPlanetState.mantleFelsicMassDeltaKilogramsPerSquareMeter[kCellRemelt];

    // Two consecutive multi-year GPU steps (+20y, +20y):
    // - kCellNearCap (34,900 m @ f=0.85) grows near-cap while staying <= 35,000 m with zero mass loss.
    // - kCellHitCap (34,995 m @ f=0.85, T_upper=1850 K <= reworking threshold) actively collides with the 35,000 m cap
    //   on Step 1 via primary lid extraction and stays clamped <= 35,000 m on Step 2 with zero mass loss.
    // - kCellOverCap (37,361.49 m @ f=0.85) stays over-cap with zero mass loss across both steps (#95, #112).
    double cell0HeightStep1 = 0.0;
    double cell0MassDriftStep1 = 0.0;
    double cell3HeightStep1 = 0.0;
    double cell3MassDriftStep1 = 0.0;
    for (int stepIdx = 0; stepIdx < 2; ++stepIdx) {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        capEngine.dispatchRadiativeTimeJump(cmd, capWorld, 20.0 * interiorJulianYearSeconds);
        submitSimulationFrame(cmd, capEngine);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        if (!capEngine.syncCurrentPlanetStateBlocking(capWorld)) {
            capEngine.shutdown();
            return false;
        }
        if (stepIdx == 0) {
            const auto& st = capWorld.currentPlanetState;
            cell0HeightStep1 = st.chemicalCrustThicknessMeters[kCellNearCap];
            cell0MassDriftStep1 =
                std::abs(st.chemicalCrustMassKilogramsPerSquareMeter[kCellNearCap] + st.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellNearCap]) /
                std::max(st.chemicalCrustMassKilogramsPerSquareMeter[kCellNearCap], 1.0);
            cell3HeightStep1 = st.chemicalCrustThicknessMeters[kCellHitCap];
            cell3MassDriftStep1 =
                std::abs(st.chemicalCrustMassKilogramsPerSquareMeter[kCellHitCap] + st.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellHitCap]) /
                std::max(st.chemicalCrustMassKilogramsPerSquareMeter[kCellHitCap], 1.0);
        }
    }
    capEngine.shutdown();

    const auto& gpuState = capWorld.currentPlanetState;
    const double c0MassDrift =
        std::abs(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellNearCap] + gpuState.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellNearCap]) /
        std::max(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellNearCap], 1.0);
    const double c0FelsicDrift =
        std::abs(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellNearCap] * gpuState.crustFelsicFraction[kCellNearCap] +
                 gpuState.mantleFelsicMassDeltaKilogramsPerSquareMeter[kCellNearCap]) /
        std::max(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellNearCap] * 0.85, 1.0);
    const double c3MassDrift =
        std::abs(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellHitCap] + gpuState.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellHitCap]) /
        std::max(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellHitCap], 1.0);
    const double c3FelsicDrift =
        std::abs(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellHitCap] * gpuState.crustFelsicFraction[kCellHitCap] +
                 gpuState.mantleFelsicMassDeltaKilogramsPerSquareMeter[kCellHitCap]) /
        std::max(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellHitCap] * 0.85, 1.0);
    const double c1MassDrift =
        std::abs(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellOverCap] + gpuState.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellOverCap]) /
        std::max(gpuState.chemicalCrustMassKilogramsPerSquareMeter[kCellOverCap], 1.0);
    const double c1ThicknessDiff = std::abs(gpuState.chemicalCrustThicknessMeters[kCellOverCap] - 37361.49);

    // Re-extraction phase on kCellRemelt's exact post-remelt enriched mantle: solidify surface (400 K) over hot plume (2050 K)
    // and verify re-extraction grows crust while conserving total and felsic mass on GPU.
    engine::world::SimulationWorldState reextractWorld = engine::world::createInitialSimulationWorld(95ULL);
    reextractWorld.planetConfiguration = capWorld.planetConfiguration;
    reextractWorld.initialPlanetState = remeltSnapshot;
    {
        const double hFluid = reextractWorld.initialPlanetState.fluidDepthMeters[kCellRemelt];
        const double coldTheta = material::computeSpecificEnthalpyEquivalentKelvin(400.0, primaryMat);
        const auto coldEq = material::equilibratePhaseFromEnthalpy(coldTheta, primaryMat);
        reextractWorld.initialPlanetState.depthTemperatureProduct[kCellRemelt] = hFluid * coldTheta;
        reextractWorld.initialPlanetState.temperatureKelvin[kCellRemelt] = coldEq.temperatureKelvin;
        reextractWorld.initialPlanetState.solidFraction[kCellRemelt] = coldEq.solidFraction;
        reextractWorld.initialPlanetState.crustThicknessMeters[kCellRemelt] = 50.0;
        reextractWorld.initialPlanetState.mantleTemperatureDeltaKelvin[kCellRemelt] = upperDeltaHotPlume;
    }
    reextractWorld.currentPlanetState = reextractWorld.initialPlanetState;
    const double preReextractCrustMass2 = reextractWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt];

    render::simulation::GpuSimulationEngine reextractEngine;
    if (!reextractEngine.initialize(graphicsDevice, reextractWorld)) {
        return false;
    }
    {
        SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        reextractEngine.dispatchRadiativeTimeJump(cmd, reextractWorld, 30.0 * 86400.0);
        submitSimulationFrame(cmd, reextractEngine);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    const bool syncedReextract = reextractEngine.syncCurrentPlanetStateBlocking(reextractWorld);
    reextractEngine.shutdown();
    if (!syncedReextract) {
        return false;
    }
    const auto& reState = reextractWorld.currentPlanetState;
    const double c2ReextractMassDrift =
        std::abs(reState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] + reState.mantleSourceMassDeltaKilogramsPerSquareMeter[kCellRemelt]) /
        std::max(reState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt], 1.0);
    const double c2ReextractFelsicDrift =
        std::abs(reState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] * reState.crustFelsicFraction[kCellRemelt] +
                 reState.mantleFelsicMassDeltaKilogramsPerSquareMeter[kCellRemelt]) /
        std::max(initialFelsicCell2, 1.0);
    const bool c2ReextractedCrust =
        reState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] > preReextractCrustMass2 + 100.0;

    const bool capContractOk =
        (cell0HeightStep1 > 34901.0 && cell0HeightStep1 <= 35000.01) &&
        (gpuState.chemicalCrustThicknessMeters[kCellNearCap] >= cell0HeightStep1 - 0.01 &&
         gpuState.chemicalCrustThicknessMeters[kCellNearCap] <= 35000.01) &&
        (cell0MassDriftStep1 < 1.0e-5) &&
        (c0MassDrift < 1.0e-5) &&
        (c0FelsicDrift < 1.0e-5) &&
        (cell3HeightStep1 >= 34999.5 && cell3HeightStep1 <= 35000.01) &&
        (gpuState.chemicalCrustThicknessMeters[kCellHitCap] >= 34999.5 &&
         gpuState.chemicalCrustThicknessMeters[kCellHitCap] <= 35000.01) &&
        (cell3MassDriftStep1 < 1.0e-5) &&
        (c3MassDrift < 1.0e-5) &&
        (c3FelsicDrift < 1.0e-5) &&
        (c1ThicknessDiff < 0.25) &&
        (c1MassDrift < 1.0e-5) &&
        (c2RemeltMassDrift < 1.0e-5) &&
        (c2RemeltFelsicDrift < 1.0e-5) &&
        (c2FelsicReturned > 1.0) &&
        c2ReextractedCrust &&
        (c2ReextractMassDrift < 1.0e-5) &&
        (c2ReextractFelsicDrift < 1.0e-5);
    std::printf(
        "[test-gpu] #95/#112 GPU cap & remelt/re-extract: c0(%.2f->%.2f err=%.1e/%.1e) c3_cap(%.2f->%.2f err=%.1e/%.1e) | c1_overcap(h=%.2f err=%.1e) | c2_remelt(ret=%.1f err=%.1e) -> reextract(dM=%.1f err=%.1e/%.1e)\n",
        cell0HeightStep1, gpuState.chemicalCrustThicknessMeters[kCellNearCap], c0MassDrift, c0FelsicDrift,
        cell3HeightStep1, gpuState.chemicalCrustThicknessMeters[kCellHitCap], c3MassDrift, c3FelsicDrift,
        gpuState.chemicalCrustThicknessMeters[kCellOverCap], c1MassDrift,
        c2FelsicReturned, c2RemeltFelsicDrift,
        reState.chemicalCrustMassKilogramsPerSquareMeter[kCellRemelt] - preReextractCrustMass2,
        c2ReextractMassDrift, c2ReextractFelsicDrift
    );
    if (!capContractOk) {
        std::fprintf(stderr, "[test-gpu] FAILED (#95/#112 GPU near-cap, over-cap & remelt/re-extract contract)\n");
        return false;
    }
    return true;
}

} // namespace derivean::application::test::interior::differentiation
