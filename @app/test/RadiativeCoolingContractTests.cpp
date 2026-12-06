#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

namespace derivean::application::test {

bool verifyRadiativeCoolingAndDeepTimeJump(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState referenceWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::SimulationWorldState detourWorld = engine::world::createInitialSimulationWorld(42ULL);
    engine::world::switchActiveViewMode(referenceWorld, engine::camera::ViewMode::SurfaceVoxels);
    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine referenceEngine;
    render::simulation::GpuSimulationEngine detourEngine;
    if (!referenceEngine.initialize(graphicsDevice, referenceWorld) ||
        !detourEngine.initialize(graphicsDevice, detourWorld)) {
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> initialSurfaceStates;
    if (!referenceEngine.downloadActiveSurfaceStates(initialSurfaceStates)) {
        return false;
    }
    const DomainIntegratedBudgets initialBudgets = integrateSurfaceBudgets(initialSurfaceStates);
    const double initialMeanTemperatureKelvin = referenceWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
    const auto siteADirection = detourWorld.surfaceAnchor.anchorDirection;
    const auto siteBDirection = derivean::simulation::math::scaleVector(siteADirection, -1.0);

    for (int stepIndex = 0; stepIndex < 5; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
    }

    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteBDirection);

    constexpr double hundredDaysSeconds = 100.0 * 86400.0;
    referenceWorld.pendingRadiativeTimeJumpSeconds += hundredDaysSeconds;
    detourWorld.pendingRadiativeTimeJumpSeconds += hundredDaysSeconds;
    stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
    stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);

    for (int stepIndex = 0; stepIndex < 4; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
        stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);
    }

    engine::world::switchActiveViewMode(detourWorld, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(detourWorld, siteADirection);
    stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
    stepEngineDesktopOrder(graphicsDevice, detourEngine, detourWorld, 0.016);

    std::vector<engine::gpu::GpuSurfaceCellState> referenceSurfaceAfterJump;
    std::vector<engine::gpu::GpuSurfaceCellState> detourSurfaceAfterJump;
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> referenceLedger{};
    if (!referenceEngine.downloadActiveSurfaceStates(referenceSurfaceAfterJump) ||
        !detourEngine.downloadActiveSurfaceStates(detourSurfaceAfterJump) ||
        !referenceEngine.downloadSurfaceBoundaryLedger(referenceLedger) ||
        !referenceEngine.syncCurrentPlanetStateBlocking(referenceWorld)) {
        return false;
    }

    if (std::memcmp(
            referenceSurfaceAfterJump.data(),
            detourSurfaceAfterJump.data(),
            referenceSurfaceAfterJump.size() * sizeof(engine::gpu::GpuSurfaceCellState)
        ) != 0) {
        std::fprintf(stderr, "[test-gpu] FAILED (Slice 1): detour replay across +100d deep-time jump diverged!\n");
        return false;
    }

    const auto& postJumpDiagnostics = referenceWorld.latestPlanetDiagnostics;
    const double temperatureDropKelvin = initialMeanTemperatureKelvin - postJumpDiagnostics.meanTemperatureKelvin;
    if (temperatureDropKelvin < 600.0 ||
        postJumpDiagnostics.totalRadiatedEnergyJoules <= 1.0e27 ||
        postJumpDiagnostics.instantaneousRadiatedPowerWatts <= 0.0 ||
        std::abs(postJumpDiagnostics.relativeMassDrift) > 1.0e-5 ||
        std::abs(postJumpDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (Slice 1 planet +100d): drop=%.2f K, E_rad=%.3e J, P=%.3e W, massDrift=%+.3e, budgetDrift=%+.3e\n",
            temperatureDropKelvin,
            postJumpDiagnostics.totalRadiatedEnergyJoules,
            postJumpDiagnostics.instantaneousRadiatedPowerWatts,
            postJumpDiagnostics.relativeMassDrift,
            postJumpDiagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    const DomainIntegratedBudgets postJumpSurfaceBudgets = integrateSurfaceBudgets(referenceSurfaceAfterJump);
    if (!verifyLedgerMatchesIntegratedChange("slice1-after-100d-jump", initialBudgets, postJumpSurfaceBudgets, referenceLedger)) {
        return false;
    }

    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const double domainMeanTemp =
            postJumpSurfaceBudgets.enthalpyKelvinCubicMeters[domainIndex] /
            std::max(postJumpSurfaceBudgets.volumeCubicMeters[domainIndex], 1.0);
        if (domainMeanTemp >= 1700.0 || domainMeanTemp <= 1200.0 ||
            postJumpSurfaceBudgets.radiatedEnthalpyKelvinCubicMeters[domainIndex] <= 0.0) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (Slice 1 surface +100d): domain %u meanT=%.2f K, radiated=%.3e\n",
                domainIndex,
                domainMeanTemp,
                postJumpSurfaceBudgets.radiatedEnthalpyKelvinCubicMeters[domainIndex]
            );
            return false;
        }
    }

    referenceWorld.pendingRadiativeTimeJumpSeconds += 365.25 * 86400.0;
    stepEngineDesktopOrder(graphicsDevice, referenceEngine, referenceWorld, 0.016);
    if (!referenceEngine.syncCurrentPlanetStateBlocking(referenceWorld)) {
        return false;
    }
    if (referenceWorld.latestPlanetDiagnostics.meanTemperatureKelvin >= 1150.0 ||
        std::abs(referenceWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (Slice 1 planet +1y): meanT=%.2f K, budgetDrift=%+.3e\n",
            referenceWorld.latestPlanetDiagnostics.meanTemperatureKelvin,
            referenceWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
        );
        return false;
    }

    referenceEngine.shutdown();
    detourEngine.shutdown();
    return true;
}

} // namespace derivean::application::test
