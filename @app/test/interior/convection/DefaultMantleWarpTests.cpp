#include "interior/convection/ConvectionChecks.hpp"

#include "interior/fixture/InteriorWarpFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "interior/fn/InteriorProperties.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "voxel/fn/SurfaceAnchorFunctions.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::interior::convection {

// 7. Regression (#106 / #94): Production orbital warp (seed 42, 40,962 cells, 8 macro-steps/frame, zero blobs)
//    must organically self-nucleate and sustain localized partially molten (sf < 0.999), glowing (> 1400 K),
//    thin-crust (< 5 m) volcanic hotspots across +100y / +500y / +2,000y (not a global magma flood: <= 15% molten)
//    while cold regions thicken (> 300 m) with exact < 1e-9 energy closure.
bool verifyDefaultMantleWarp(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;

    engine::world::SimulationWorldState prodWorld = engine::world::createInitialSimulationWorld(42ULL);
    prodWorld.isSimulationPaused = true;
    engine::world::switchActiveViewMode(prodWorld, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine prodEngine;
    if (!prodEngine.initialize(graphicsDevice, prodWorld)) {
        return false;
    }

    const double targetYears[3] = {100.0, 500.0, 2000.0};
    double elapsedYears = 0.0;
    for (double targetYear : targetYears) {
        advancePlanetOnlyWarpYears(graphicsDevice, prodEngine, prodWorld, targetYear - elapsedYears);
        elapsedYears = targetYear;
        if (!prodEngine.syncCurrentPlanetStateBlocking(prodWorld)) {
            prodEngine.shutdown();
            return false;
        }
        const auto& st = prodWorld.currentPlanetState;
        const auto& diag = prodWorld.latestPlanetDiagnostics;
        const double surfNormDrift = std::abs(computeSurfaceNormalizedBudgetResidual(prodWorld));
        std::uint32_t moltenCount = 0U;
        std::uint32_t glowingCount = 0U;
        std::uint32_t thinHotspotCount = 0U;
        std::uint32_t coldSolidCount = 0U;
        for (std::uint32_t i = 0U; i < prodWorld.planetGrid.totalCellCount; ++i) {
            if (st.solidFraction[i] < 0.999) {
                ++moltenCount;
            }
            if (st.temperatureKelvin[i] > 700.0) {
                ++glowingCount;
            }
            if (st.temperatureKelvin[i] > 1400.0 && st.solidFraction[i] < 0.999 &&
                st.crustThicknessMeters[i] < 5.0) {
                ++thinHotspotCount;
            }
            if (st.temperatureKelvin[i] < 500.0 && st.solidFraction[i] >= 0.999 &&
                st.crustThicknessMeters[i] > (targetYear >= 2000.0 ? 300.0 : 60.0)) {
                ++coldSolidCount;
            }
        }
        const double moltenFraction =
            static_cast<double>(moltenCount) / static_cast<double>(prodWorld.planetGrid.totalCellCount);
        if (targetYear >= 2000.0) {
            std::printf(
                "[test-gpu] #106 emergent multi-kyr GPU (seed 42 +%.0fy): T_surf=%.1f..%.1f K | crust=%.2f..%.1f m | hotspots=%u molten=%u(%.1f%%) glowing=%u | drift=%+.2e\n",
                targetYear,
                diag.minimumTemperatureKelvin, diag.maximumTemperatureKelvin,
                diag.minimumCrustThicknessMeters, diag.maximumCrustThicknessMeters,
                thinHotspotCount, moltenCount, 100.0 * moltenFraction, glowingCount,
                diag.relativeEnergyBudgetDrift
            );
        }
        if (thinHotspotCount == 0U ||
            moltenCount == 0U ||
            moltenFraction > 0.15 ||
            glowingCount == 0U ||
            coldSolidCount < prodWorld.planetGrid.totalCellCount / 2U ||
            std::abs(diag.relativeEnergyBudgetDrift) > 1.0e-9 ||
            surfNormDrift > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#106 emergent multi-kyr GPU y=%.0f): hotspots=%u molten=%u(%.1f%%) coldSolid=%u/%u Ts=%.1f..%.1f crust=%.2f..%.1f drift=%+.3e\n",
                targetYear,
                thinHotspotCount, moltenCount, 100.0 * moltenFraction,
                coldSolidCount, prodWorld.planetGrid.totalCellCount,
                diag.minimumTemperatureKelvin, diag.maximumTemperatureKelvin,
                diag.minimumCrustThicknessMeters, diag.maximumCrustThicknessMeters,
                diag.relativeEnergyBudgetDrift
            );
            prodEngine.shutdown();
            return false;
        }
    }
    prodEngine.shutdown();
    return true;
}

} // namespace derivean::application::test::interior::convection
