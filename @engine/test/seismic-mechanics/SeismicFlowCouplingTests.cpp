#include "seismic-mechanics/SeismicMechanicsTests.hpp"

#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-flow-patch/fn/InjectBolideSplashWave.hpp"
#include "surface-flow-patch/fn/InjectSeismicFlowCoupling.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "time/schema/SimulationClock.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::seismicMechanics;
using namespace derivean::engine::surfaceBolides;
using namespace derivean::engine::surfaceFlowPatch;

constexpr double flowTestRadiusMeters = 6'371'000.0;
constexpr double flowTestGravityMetersPerSecondSquared = 9.81;

[[nodiscard]] LocalSurfaceFlowPatch buildFlatLiquidFlowPatchFixture() {
    LocalSurfaceFlowPatch patch{};
    patch.hasActiveMobileFlow = true;
    patch.centerDirectionUnit = {0.0, 1.0, 0.0};
    patch.eastAxisUnit = {1.0, 0.0, 0.0};
    patch.southAxisUnit = {0.0, 0.0, 1.0};
    patch.planetRadiusMeters = flowTestRadiusMeters;
    patch.surfaceGravityMetersPerSecondSquared = flowTestGravityMetersPerSecondSquared;
    patch.gridSideCells = 32U;
    patch.cellSpacingMeters = 2.0;
    auto builtGraph = simulation::surfaceFlow::buildRegularGridSurfaceFlowGraph(32U, 32U, 2.0);
    patch.sharedGraph = std::make_shared<const simulation::surfaceFlow::SurfaceFlowGraph>(std::move(*builtGraph));
    const std::size_t cellCount = 32U * 32U;
    patch.cellDirectionsUnit.resize(cellCount);
    patch.cellBaseElevationsMeters.assign(cellCount, 0.0);
    patch.cellInitialBedsMeters.assign(cellCount, -8.0);
    patch.cellAvailableLiquidDepthsMeters.assign(cellCount, 8.0);
    patch.cellThermalExpansivitiesPerKelvin.assign(cellCount, 2.0e-4);
    patch.cellBoundaryOpenFaceLengthsMeters.assign(cellCount, 0.0);
    patch.cellSkinTemperaturesKelvin.assign(cellCount, 1950.0);
    patch.cellIronFractions.assign(cellCount, 0.08f);
    patch.cellBaseMatteAlbedosRgb.assign(cellCount, glm::vec3{0.08f, 0.07f, 0.06f});
    patch.cellInitialSkinTemperaturesKelvin.assign(cellCount, 1950.0f);
    patch.cellInitialBulkTemperaturesKelvin.assign(cellCount, 2000.0f);
    patch.cellOpenBoundaryMask.assign(cellCount, 0U);
    patch.state.cells.resize(cellCount);
    patch.state.edgeUnitDischargesSquareMetersPerSecond.assign(patch.sharedGraph->edges.size(), 0.0);
    for (std::uint32_t row = 0U; row < 32U; ++row) {
        const double south = (static_cast<double>(row) + 0.5) * 2.0 - 32.0;
        for (std::uint32_t column = 0U; column < 32U; ++column) {
            const double east = (static_cast<double>(column) + 0.5) * 2.0 - 32.0;
            const std::size_t index = static_cast<std::size_t>(row) * 32U + column;
            patch.cellDirectionsUnit[index] =
                glm::normalize(patch.centerDirectionUnit + patch.eastAxisUnit * (east / flowTestRadiusMeters) +
                               patch.southAxisUnit * (south / flowTestRadiusMeters));
            auto& cell = patch.state.cells[index];
            cell.bedElevationMeters = -8.0;
            cell.mobileDepthMeters = 8.0;
            cell.temperatureKelvin = 2000.0;
            cell.liquidMassFraction = 1.0;
            cell.densityKilogramsPerCubicMeter = 2950.0;
            cell.specificHeatCapacityJoulesPerKilogramKelvin = 1200.0;
            cell.solidusTemperatureKelvin = 1380.0;
            cell.liquidusTemperatureKelvin = 1650.0;
            cell.liquidViscosityPascalSeconds = 20.0;
            cell.surfaceEmissivity = 0.92;
        }
    }
    return patch;
}

[[nodiscard]] double sumPatchMobileVolumeCubicMeters(const LocalSurfaceFlowPatch& patch) noexcept {
    double total = 0.0;
    for (std::size_t index = 0U; index < patch.state.cells.size(); ++index) {
        total += patch.state.cells[index].mobileDepthMeters * patch.sharedGraph->cellAreasSquareMeters[index];
    }
    return total;
}

} // namespace

bool checkSeismicSplashTsunamiAndLiquidEjectaConservation() {
    // 1. Bolide splash/tsunami wave: sum(A_i * dh_i) == 0, cavity + rim + outward kick + propagation.
    LocalSurfaceFlowPatch splashPatch = buildFlatLiquidFlowPatchFixture();
    const double initialSplashVolume = sumPatchMobileVolumeCubicMeters(splashPatch);
    LiveBolideImpactEventRecord impactEvent{};
    impactEvent.forecast.impactDirectionUnit = {0.0, 1.0, 0.0};
    impactEvent.forecast.projectileDiameterMeters = 3.0;
    impactEvent.forecast.kineticEnergyJoules = 2.0e11;
    impactEvent.forecast.predictedCrater.rimRadiusMeters = 10.0f;
    impactEvent.peakShockTemperatureKelvin = 2400.0;
    impactEvent.hitMobileLiquidSurface = true;
    double splashNetVolumeDelta = 1.0;
    const bool splashInjected =
        injectBolideSplashWaveIntoSurfaceFlowPatch(splashPatch, impactEvent, &splashNetVolumeDelta);
    const double postSplashVolume = sumPatchMobileVolumeCubicMeters(splashPatch);
    const double centerDepth = splashPatch.state.cells[16U * 32U + 16U].mobileDepthMeters;
    double maximumRimDepth = 0.0;
    for (const auto& cell : splashPatch.state.cells) {
        maximumRimDepth = std::max(maximumRimDepth, cell.mobileDepthMeters);
    }
    double maximumDischarge = 0.0;
    for (const double discharge : splashPatch.state.edgeUnitDischargesSquareMetersPerSecond) {
        maximumDischarge = std::max(maximumDischarge, std::abs(discharge));
    }
    const simulation::time::SimulationClock clock{};
    for (int step = 0; step < 10; ++step) {
        static_cast<void>(stepLocalSurfaceFlowPatch(splashPatch, clock, 0.05));
    }

    // 2. Coseismic tsunami wave: sum(A_i * dh_i) == 0 with asymmetric dipole crest & trough.
    LocalSurfaceFlowPatch tsunamiPatch = buildFlatLiquidFlowPatchFixture();
    const double initialTsunamiVolume = sumPatchMobileVolumeCubicMeters(tsunamiPatch);
    const SeismicWaveEvent tsunamiWave =
        buildTectonicSeismicWaveEvent(8001U, {100, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, 6.8, 1200.0,
                                      LocalCrustalElasticProperties{}, flowTestRadiusMeters);
    double tsunamiNetVolumeDelta = 1.0;
    const bool tsunamiInjected =
        injectCoseismicTsunamiOffsetIntoSurfaceFlowPatch(tsunamiPatch, tsunamiWave, &tsunamiNetVolumeDelta);
    const double postTsunamiVolume = sumPatchMobileVolumeCubicMeters(tsunamiPatch);
    double minimumTsunamiDepth = 1.0e9;
    double maximumTsunamiDepth = 0.0;
    for (const auto& cell : tsunamiPatch.state.cells) {
        minimumTsunamiDepth = std::min(minimumTsunamiDepth, cell.mobileDepthMeters);
        maximumTsunamiDepth = std::max(maximumTsunamiDepth, cell.mobileDepthMeters);
    }

    // 3. Liquid-landing ejecta mass & enthalpy conservation directly into mobileDepthMeters.
    LocalSurfaceFlowPatch ejectaPatch = buildFlatLiquidFlowPatchFixture();
    const double preEjectaVolume = sumPatchMobileVolumeCubicMeters(ejectaPatch);
    LandedLiquidEjectaPacket packet{};
    packet.landingDirectionUnit = {0.0, 1.0, 0.0};
    packet.volumeCubicMeters = 0.5;
    packet.massKilograms = 0.5 * 2950.0;
    packet.specificHeatJoulesPerKilogramKelvin = 1200.0;
    packet.temperatureKelvin = 1600.0;
    const bool ejectaAbsorbed = absorbLandedEjectaIntoSurfaceFlowPatch(ejectaPatch, packet);
    const double postEjectaVolume = sumPatchMobileVolumeCubicMeters(ejectaPatch);
    const double ejectaVolumeError = std::abs((postEjectaVolume - preEjectaVolume) - packet.volumeCubicMeters);

    std::printf("  [seismic-flow] splash(dV=%.2e m^3 hCenter=%.2fm hRim=%.2fm maxQ=%.2f) | "
                "tsunami(dV=%.2e m^3 range=[%.2f,%.2f]m) | ejectaAbsorbErr=%.2e m^3\n",
                postSplashVolume - initialSplashVolume, centerDepth, maximumRimDepth, maximumDischarge,
                postTsunamiVolume - initialTsunamiVolume, minimumTsunamiDepth, maximumTsunamiDepth, ejectaVolumeError);
    return splashInjected && std::abs(splashNetVolumeDelta) < 1.0e-9 &&
           std::abs(postSplashVolume - initialSplashVolume) < 1.0e-9 && centerDepth < 7.0 && maximumRimDepth > 8.15 &&
           maximumDischarge > 1.0 && tsunamiInjected && std::abs(tsunamiNetVolumeDelta) < 1.0e-9 &&
           std::abs(postTsunamiVolume - initialTsunamiVolume) < 1.0e-9 &&
           (maximumTsunamiDepth - minimumTsunamiDepth) > 0.05 && ejectaAbsorbed && ejectaVolumeError < 1.0e-9;
}

} // namespace derivean::engine::test
