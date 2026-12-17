// Cohesive seismic & bolide flow coupling conservation tests (614 lines): verifies single- and multi-tile world-space
// splash & tsunami mass/volume/enthalpy conservation, donor-backed conservative fissure melt exhaustion & atomic
// rollback, no localFlow self-copy donor fabrication, and exact ejecta mechanical KE + enthalpy conservation across
// quiescent, velocity-clamped, and pre-existing non-zero flow regimes.
#include "seismic-mechanics/SeismicMechanicsTests.hpp"

#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "seismic-mechanics/fn/EvaluateCrustalElasticProperties.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "seismic-mechanics/fn/GenerateSeismicEvents.hpp"
#include "seismic-mechanics/fn/TriggerCoseismicFissureAndRockfall.hpp"
#include "surface-bolides/fn/AdvanceLiveSurfaceBolides.hpp"
#include "surface-bolides/schema/ExactBolideTimestamp.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/AbsorbLandedBolideEjecta.hpp"
#include "surface-flow-patch/fn/InjectBolideSplashWave.hpp"
#include "surface-flow-patch/fn/InjectSeismicFlowCoupling.hpp"
#include "surface-flow-patch/fn/StepLocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/fn/TransferSurfaceFlowCellMassAndEnthalpy.hpp"
#include "surface-flow/fn/SurfaceFlowGraph.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "time/schema/SimulationClock.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <unordered_map>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::seismicMechanics;
using namespace derivean::engine::surfaceBolides;
using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::surfaceFlowPatch;

constexpr double flowTestRadiusMeters = 6'371'000.0;
constexpr double flowTestGravityMetersPerSecondSquared = 9.81;

[[nodiscard]] LocalSurfaceFlowPatch buildFlatLiquidFlowPatchFixture(
    double eastCenterOffsetMeters = 0.0, double southCenterOffsetMeters = 0.0, double initialTemperatureKelvin = 2000.0,
    double initialDensityKilogramsPerCubicMeter = 2950.0) {
    LocalSurfaceFlowPatch patch{};
    patch.hasActiveMobileFlow = true;
    const glm::dvec3 baseUp{0.0, 1.0, 0.0};
    const glm::dvec3 baseEast{1.0, 0.0, 0.0};
    const glm::dvec3 baseSouth{0.0, 0.0, 1.0};
    patch.centerDirectionUnit = glm::normalize(baseUp + baseEast * (eastCenterOffsetMeters / flowTestRadiusMeters) +
                                               baseSouth * (southCenterOffsetMeters / flowTestRadiusMeters));
    patch.eastAxisUnit =
        glm::normalize(baseEast - patch.centerDirectionUnit * glm::dot(baseEast, patch.centerDirectionUnit));
    patch.southAxisUnit = glm::normalize(glm::cross(patch.eastAxisUnit, patch.centerDirectionUnit));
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
    patch.cellSkinTemperaturesKelvin.assign(cellCount, initialTemperatureKelvin);
    patch.cellIronFractions.assign(cellCount, 0.08f);
    patch.cellBaseMatteAlbedosRgb.assign(cellCount, glm::vec3{0.08f, 0.07f, 0.06f});
    patch.cellInitialSkinTemperaturesKelvin.assign(cellCount, static_cast<float>(initialTemperatureKelvin));
    patch.cellInitialBulkTemperaturesKelvin.assign(cellCount, static_cast<float>(initialTemperatureKelvin));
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
            cell.temperatureKelvin = initialTemperatureKelvin;
            cell.liquidMassFraction = 1.0;
            cell.densityKilogramsPerCubicMeter = initialDensityKilogramsPerCubicMeter;
            cell.specificHeatCapacityJoulesPerKilogramKelvin = 1200.0;
            cell.solidusTemperatureKelvin = 1380.0;
            cell.liquidusTemperatureKelvin = 1650.0;
            cell.liquidViscosityPascalSeconds = 20.0;
            cell.surfaceEmissivity = 0.92;
        }
    }
    return patch;
}

struct PatchBudgetTotals {
    double volumeCubicMeters = 0.0;
    double massKilograms = 0.0;
    double enthalpyJoules = 0.0;
};

[[nodiscard]] PatchBudgetTotals sumPatchBudgets(std::span<LocalSurfaceFlowPatch* const> patches) noexcept {
    PatchBudgetTotals totals{};
    for (const LocalSurfaceFlowPatch* patch : patches) {
        if (patch == nullptr) {
            continue;
        }
        for (std::size_t index = 0U; index < patch->state.cells.size(); ++index) {
            totals.volumeCubicMeters +=
                patch->state.cells[index].mobileDepthMeters * patch->sharedGraph->cellAreasSquareMeters[index];
            totals.massKilograms += computeSurfaceFlowCellMassKilograms(*patch, index);
            totals.enthalpyJoules += computeSurfaceFlowCellEnthalpyJoules(*patch, index);
        }
    }
    return totals;
}

[[nodiscard]] double sumPatchMobileVolumeCubicMeters(const LocalSurfaceFlowPatch& patch) noexcept {
    const std::array<LocalSurfaceFlowPatch*, 1U> single{const_cast<LocalSurfaceFlowPatch*>(&patch)};
    return sumPatchBudgets(single).volumeCubicMeters;
}

struct EjectaEnergyVerificationResult {
    bool passed = false;
    double volumeErrorCubicMeters = 0.0;
    double totalEnergyRelativeError = 0.0;
    double actualMechanicalDeltaJoules = 0.0;
    double actualEnthalpyDeltaJoules = 0.0;
    LandedEjectaAbsorptionAccounting accounting{};
};

[[nodiscard]] EjectaEnergyVerificationResult verifyEjectaEnergyConservationCase(
    LocalSurfaceFlowPatch& patch, const LandedLiquidEjectaPacket& packet) noexcept {
    EjectaEnergyVerificationResult result{};
    const std::array<LocalSurfaceFlowPatch*, 1U> single{&patch};
    const PatchBudgetTotals preBudgets = sumPatchBudgets(single);
    const double preMechanicalKineticEnergyJoules = computeSurfaceFlowPatchEdgeKineticEnergyJoules(patch);
    const bool absorbed = absorbLandedEjectaIntoSurfaceFlowPatch(patch, packet, &result.accounting);
    const PatchBudgetTotals postBudgets = sumPatchBudgets(single);
    const double postMechanicalKineticEnergyJoules = computeSurfaceFlowPatchEdgeKineticEnergyJoules(patch);

    result.volumeErrorCubicMeters =
        std::abs((postBudgets.volumeCubicMeters - preBudgets.volumeCubicMeters) - packet.volumeCubicMeters);
    const double massErrorKilograms =
        std::abs((postBudgets.massKilograms - preBudgets.massKilograms) - packet.massKilograms);
    result.actualMechanicalDeltaJoules = postMechanicalKineticEnergyJoules - preMechanicalKineticEnergyJoules;
    result.actualEnthalpyDeltaJoules = postBudgets.enthalpyJoules - preBudgets.enthalpyJoules;

    const double expectedIncomingKineticEnergyJoules =
        0.5 * packet.massKilograms * packet.impactSpeedMetersPerSecond * packet.impactSpeedMetersPerSecond;
    const double expectedIncomingThermalEnthalpyJoules =
        packet.massKilograms * packet.specificHeatJoulesPerKilogramKelvin * packet.temperatureKelvin;
    const double expectedTotalAddedEnergyJoules =
        expectedIncomingKineticEnergyJoules + expectedIncomingThermalEnthalpyJoules;
    result.totalEnergyRelativeError = std::abs((result.actualMechanicalDeltaJoules + result.actualEnthalpyDeltaJoules) -
                                               expectedTotalAddedEnergyJoules) /
                                      std::max(expectedTotalAddedEnergyJoules, 1.0);
    const double mechanicalAccountingErrorJoules =
        std::abs(result.actualMechanicalDeltaJoules - result.accounting.committedMechanicalKineticEnergyChangeJoules);

    result.passed =
        absorbed && result.volumeErrorCubicMeters < 1.0e-9 && massErrorKilograms < 1.0e-6 &&
        result.totalEnergyRelativeError <= 1.0e-6 &&
        mechanicalAccountingErrorJoules <= 1.0e-6 * std::max(std::abs(result.actualMechanicalDeltaJoules), 1.0);
    return result;
}

[[nodiscard]] bool verifyDonorRollbackAndNoLocalFlowDoubleCounting() {
    AuthoritativeMeltAvailabilitySample shallowMeltAvailability{};
    shallowMeltAvailability.hasAuthoritativeShallowMelt = true;
    shallowMeltAvailability.donorCellIndex = 88U;
    shallowMeltAvailability.donorCatchmentAreaSquareMeters = 100.0;
    shallowMeltAvailability.initialTransferableMeltVolumeCubicMeters = 40.0;
    shallowMeltAvailability.initialTransferableMeltMassKilograms = 40.0 * 2900.0;
    shallowMeltAvailability.meltTemperatureKelvin = 1650.0;
    shallowMeltAvailability.solidusTemperatureKelvin = 1380.0;
    shallowMeltAvailability.liquidusTemperatureKelvin = 1680.0;
    shallowMeltAvailability.densityKilogramsPerCubicMeter = 2900.0;
    shallowMeltAvailability.specificHeatJoulesPerKilogramKelvin = 1200.0;
    shallowMeltAvailability.liquidMassFraction = 0.90;
    shallowMeltAvailability.initialTransferableMeltEnthalpyJoules =
        shallowMeltAvailability.initialTransferableMeltMassKilograms * 1200.0 * 1650.0;
    shallowMeltAvailability.availableMeltThicknessMeters = 0.40;

    std::unordered_map<std::uint32_t, SubsurfaceMeltDonorReservoir> rollbackLedger;
    const auto verifyRejectedCase = [&](std::span<LocalSurfaceFlowPatch*> candidatePatches,
                                        std::uint64_t eventIdentifier) -> bool {
        const ConservedFissureMeltTransaction transaction =
            withdrawSubsurfaceMeltFromDonorLedger(rollbackLedger, shallowMeltAvailability, 64.0);
        const PersistentSeismicFissureEdit fissureEdit = buildBrittleSeismicFissureEdit(
            eventIdentifier, {200, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, flowTestRadiusMeters, 6.2,
            LocalCrustalElasticProperties{}, shallowMeltAvailability, &transaction);
        double transferredMassKilograms = 1.0;
        double transferredEnthalpyJoules = 1.0;
        const bool injected = injectEmergentFissureMeltAcrossSurfaceFlowPatches(
            candidatePatches, fissureEdit, transaction, &transferredMassKilograms, &transferredEnthalpyJoules,
            &rollbackLedger);
        const auto& reservoir = rollbackLedger.at(88U);
        return transaction.authorized && !injected && transferredMassKilograms == 0.0 &&
               transferredEnthalpyJoules == 0.0 &&
               reservoir.remainingVolumeCubicMeters ==
                   shallowMeltAvailability.initialTransferableMeltVolumeCubicMeters &&
               reservoir.remainingMassKilograms == shallowMeltAvailability.initialTransferableMeltMassKilograms &&
               reservoir.remainingEnthalpyJoules == shallowMeltAvailability.initialTransferableMeltEnthalpyJoules;
    };

    const bool emptyPatchesRollbackExact = verifyRejectedCase({}, 8801U);

    LocalSurfaceFlowPatch inactivePatch = buildFlatLiquidFlowPatchFixture();
    inactivePatch.hasActiveMobileFlow = false;
    std::array<LocalSurfaceFlowPatch*, 1U> inactiveSpan{&inactivePatch};
    const bool inactivePatchRollbackExact = verifyRejectedCase(inactiveSpan, 8802U);

    LocalSurfaceFlowPatch distantPatch = buildFlatLiquidFlowPatchFixture(500.0, 500.0);
    std::array<LocalSurfaceFlowPatch*, 1U> distantSpan{&distantPatch};
    const bool distantPatchRollbackExact = verifyRejectedCase(distantSpan, 8803U);

    // Single-owner transferred fissure flag blocks duplicate static cleft glow and second flow injection.
    LocalSurfaceFlowPatch acceptingPatch = buildFlatLiquidFlowPatchFixture();
    std::array<LocalSurfaceFlowPatch*, 1U> acceptingSpan{&acceptingPatch};
    const ConservedFissureMeltTransaction singleOwnerTransaction =
        withdrawSubsurfaceMeltFromDonorLedger(rollbackLedger, shallowMeltAvailability, 64.0);
    PersistentSeismicFissureEdit singleOwnerFissure = buildBrittleSeismicFissureEdit(
        8804U, {200, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, flowTestRadiusMeters, 6.2, LocalCrustalElasticProperties{},
        shallowMeltAvailability, &singleOwnerTransaction);
    const bool firstAccepted = injectEmergentFissureMeltAcrossSurfaceFlowPatches(
        acceptingSpan, singleOwnerFissure, singleOwnerTransaction, nullptr, nullptr, &rollbackLedger);
    const SubsurfaceMeltDonorReservoir postFirstTransferReservoir = rollbackLedger.at(88U);
    singleOwnerFissure.meltTransferredToSurfaceFlow = true;
    singleOwnerFissure.emergentMeltFillDepthMeters = 0.0;
    double duplicateTransferredMassKilograms = 1.0;
    double duplicateTransferredEnthalpyJoules = 1.0;
    const bool secondInjectionRejected = !injectEmergentFissureMeltAcrossSurfaceFlowPatches(
        acceptingSpan, singleOwnerFissure, singleOwnerTransaction, &duplicateTransferredMassKilograms,
        &duplicateTransferredEnthalpyJoules, &rollbackLedger);
    const SubsurfaceMeltDonorReservoir& postDuplicateAttemptReservoir = rollbackLedger.at(88U);
    const bool secondInjectionBlocked =
        secondInjectionRejected && duplicateTransferredMassKilograms == 0.0 &&
        duplicateTransferredEnthalpyJoules == 0.0 &&
        postFirstTransferReservoir.remainingVolumeCubicMeters <
            shallowMeltAvailability.initialTransferableMeltVolumeCubicMeters &&
        postFirstTransferReservoir.remainingMassKilograms <
            shallowMeltAvailability.initialTransferableMeltMassKilograms &&
        postFirstTransferReservoir.remainingEnthalpyJoules <
            shallowMeltAvailability.initialTransferableMeltEnthalpyJoules &&
        postDuplicateAttemptReservoir.remainingVolumeCubicMeters ==
            postFirstTransferReservoir.remainingVolumeCubicMeters &&
        postDuplicateAttemptReservoir.remainingMassKilograms == postFirstTransferReservoir.remainingMassKilograms &&
        postDuplicateAttemptReservoir.remainingEnthalpyJoules == postFirstTransferReservoir.remainingEnthalpyJoules &&
        evaluateFissureEmergentMeltTemperatureKelvin(singleOwnerFissure, {200, 0.0}) == 0.0;

    // SurfaceRelief with ONLY hot localFlow on cold dry planetary crust MUST NOT fabricate a subsurface melt donor.
    const glm::dvec3 siteUnit{0.0, 1.0, 0.0};
    const SurfaceExplorer explorer = placeSurfaceExplorer(siteUnit);
    auto hotLocalFlowSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
    hotLocalFlowSnapshot->centerDirectionUnit = explorer.up;
    hotLocalFlowSnapshot->eastAxisUnit = explorer.east;
    hotLocalFlowSnapshot->southAxisUnit = explorer.south;
    hotLocalFlowSnapshot->planetRadiusMeters = flowTestRadiusMeters;
    hotLocalFlowSnapshot->cellSpacingMeters = 2.0;
    hotLocalFlowSnapshot->gridSideCells = 16U;
    hotLocalFlowSnapshot->halfExtentMeters = 16.0;
    hotLocalFlowSnapshot->edgeBlendMarginMeters = 2.0;
    hotLocalFlowSnapshot->minimumNormalDot = std::cos(32.0 / flowTestRadiusMeters);
    hotLocalFlowSnapshot->patchRevision = 1U;
    hotLocalFlowSnapshot->hasActiveMobileFlow = true;
    hotLocalFlowSnapshot->ambientOnly = false;
    hotLocalFlowSnapshot->ambientSkinSolidusKelvin = 1350.0;
    hotLocalFlowSnapshot->ambientSkinLiquidusKelvin = 1620.0;
    hotLocalFlowSnapshot->ambientSkinReferenceBulkKelvin = 1650.0;
    const std::size_t flowCellCount = 16U * 16U;
    hotLocalFlowSnapshot->surfaceElevationMeters.assign(flowCellCount, 3.0);
    hotLocalFlowSnapshot->temperatureKelvin.assign(flowCellCount, 1650.0f);
    hotLocalFlowSnapshot->liquidMassFraction.assign(flowCellCount, 1.0f);
    hotLocalFlowSnapshot->mobileDepthMeters.assign(flowCellCount, 3.0f);
    hotLocalFlowSnapshot->accretedBedThicknessMeters.assign(flowCellCount, 0.0f);
    hotLocalFlowSnapshot->matteAlbedoRgb.assign(flowCellCount, glm::vec3{0.08f, 0.07f, 0.06f});

    auto coldGrid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, flowTestRadiusMeters);
    auto coldCrustal = std::make_shared<simulation::crustalSurface::CrustalSurfaceState>();
    coldCrustal->subdivisionLevel = 2U;
    coldCrustal->cellCount = static_cast<std::uint32_t>(coldGrid->totalCellCount);
    coldCrustal->planetRadiusMeters = flowTestRadiusMeters;
    coldCrustal->surfaceElevationMeters.assign(coldGrid->totalCellCount, 0.0f);
    coldCrustal->surfaceSkinTemperatureKelvin.assign(coldGrid->totalCellCount, 285.0f);
    coldCrustal->surfaceFluidHeatFluxWattsPerSquareMeter.assign(coldGrid->totalCellCount, 0.0f);
    auto coldPlanetary = std::make_shared<PlanetarySurfaceRelief>();
    coldPlanetary->grid = coldGrid;
    coldPlanetary->crustalSurface = coldCrustal;
    coldPlanetary->cellSurfaceTemperaturesKelvin.assign(coldGrid->totalCellCount, 285.0f);
    coldPlanetary->cellElevationsMeters.assign(coldGrid->totalCellCount, 0.0);
    coldPlanetary->cellMatteAlbedoRgb.assign(coldGrid->totalCellCount, glm::vec3{0.16f, 0.15f, 0.14f});
    SurfaceRelief localFlowOnlyRelief{};
    localFlowOnlyRelief.planetaryCells = coldPlanetary;
    localFlowOnlyRelief.localFlow = hotLocalFlowSnapshot;

    const double sampledFlowDepthMeters =
        sampleLocalSurfaceFlowMobileDepthMeters(*localFlowOnlyRelief.localFlow, siteUnit);
    const AuthoritativeMeltAvailabilitySample localFlowOnlyAvailability =
        sampleAuthoritativeShallowMeltAvailability(nullptr, &localFlowOnlyRelief, siteUnit);
    const bool localFlowNeverFabricatesDonor =
        sampledFlowDepthMeters > 2.5 && !localFlowOnlyAvailability.hasAuthoritativeShallowMelt &&
        localFlowOnlyAvailability.initialTransferableMeltVolumeCubicMeters == 0.0 &&
        localFlowOnlyAvailability.initialTransferableMeltMassKilograms == 0.0;

    return emptyPatchesRollbackExact && inactivePatchRollbackExact && distantPatchRollbackExact && firstAccepted &&
           secondInjectionBlocked && localFlowNeverFabricatesDonor;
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

    // 3. Liquid-landing ejecta exact mechanical KE + enthalpy conservation across quiescent, velocity-clamped,
    //    and pre-existing non-zero flow (both co-directional and opposing edges) + unabsorbed solid fallback.
    LandedLiquidEjectaPacket packet{};
    packet.landingDirectionUnit = {0.0, 1.0, 0.0};
    packet.volumeCubicMeters = 0.5;
    packet.massKilograms = 0.5 * 2950.0;
    packet.specificHeatJoulesPerKilogramKelvin = 1200.0;
    packet.temperatureKelvin = 1600.0;
    packet.impactSpeedMetersPerSecond = 80.0;

    // 3a. Quiescent pool (v_before == 0, impactSpeed = 80 m/s).
    LocalSurfaceFlowPatch quiescentEjectaPatch = buildFlatLiquidFlowPatchFixture();
    const EjectaEnergyVerificationResult quiescentResult =
        verifyEjectaEnergyConservationCase(quiescentEjectaPatch, packet);
    const bool quiescentKineticEnergyExact =
        quiescentResult.passed && quiescentResult.actualMechanicalDeltaJoules > 0.0;

    // 3b. Velocity-clamped high-speed impact (impactSpeed = 600 m/s saturates incident wet edges at 12.0 m/s,
    //     forcing clipped excess kinetic energy into cell thermal enthalpy).
    LocalSurfaceFlowPatch clampedEjectaPatch = buildFlatLiquidFlowPatchFixture();
    LandedLiquidEjectaPacket hypervelocityPacket = packet;
    hypervelocityPacket.impactSpeedMetersPerSecond = 600.0;
    const double hypervelocityIncomingKineticEnergy = 0.5 * hypervelocityPacket.massKilograms * 600.0 * 600.0;
    const EjectaEnergyVerificationResult clampedResult =
        verifyEjectaEnergyConservationCase(clampedEjectaPatch, hypervelocityPacket);
    const bool clampedKineticEnergyExact =
        clampedResult.passed && clampedResult.actualMechanicalDeltaJoules > 0.0 &&
        clampedResult.actualMechanicalDeltaJoules < 0.25 * hypervelocityIncomingKineticEnergy &&
        clampedResult.accounting.thermalizedKineticEnergyJoules > 0.75 * hypervelocityIncomingKineticEnergy;

    // 3c. Pre-existing non-zero flow (both co-directional & opposing edges on uniform background current, plus
    //     converging head-on opposing collision where lost bulk KE dissipates into thermal enthalpy).
    LocalSurfaceFlowPatch movingEjectaPatch = buildFlatLiquidFlowPatchFixture();
    std::ranges::fill(movingEjectaPatch.state.edgeUnitDischargesSquareMetersPerSecond, 8.0 * 5.0);
    const EjectaEnergyVerificationResult movingFlowResult =
        verifyEjectaEnergyConservationCase(movingEjectaPatch, packet);

    LocalSurfaceFlowPatch opposingEjectaPatch = buildFlatLiquidFlowPatchFixture();
    const std::size_t centerLandingCellIndex = 16U * 32U + 16U;
    for (std::size_t edgeIndex = 0U; edgeIndex < opposingEjectaPatch.sharedGraph->edges.size(); ++edgeIndex) {
        const auto& edge = opposingEjectaPatch.sharedGraph->edges[edgeIndex];
        if (edge.firstCellIndex == centerLandingCellIndex) {
            opposingEjectaPatch.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] = -8.0 * 6.0;
        } else if (edge.secondCellIndex == centerLandingCellIndex) {
            opposingEjectaPatch.state.edgeUnitDischargesSquareMetersPerSecond[edgeIndex] = 8.0 * 6.0;
        }
    }
    LandedLiquidEjectaPacket opposingPacket = packet;
    opposingPacket.landingDirectionUnit = opposingEjectaPatch.cellDirectionsUnit[centerLandingCellIndex];
    const EjectaEnergyVerificationResult opposingFlowResult =
        verifyEjectaEnergyConservationCase(opposingEjectaPatch, opposingPacket);

    const bool ejectaAbsorbed = quiescentResult.passed;
    const double ejectaVolumeError = quiescentResult.volumeErrorCubicMeters;
    const bool ejectaKineticEnergyExact = quiescentKineticEnergyExact && clampedKineticEnergyExact &&
                                          movingFlowResult.passed && opposingFlowResult.passed &&
                                          opposingFlowResult.actualMechanicalDeltaJoules < 0.0;

    LiveSurfaceBolideSystem fallbackBolideSystem{};
    fallbackBolideSystem.initialized = true;
    fallbackBolideSystem.planetRadiusMeters = flowTestRadiusMeters;
    fallbackBolideSystem.craterLedger = std::make_shared<LiveBolideCraterLedger>();
    ActiveBallisticEjectaVoxel strandedEjecta{};
    strandedEjecta.chartUpUnit = {0.0, 1.0, 0.0};
    strandedEjecta.chartEastUnit = {1.0, 0.0, 0.0};
    strandedEjecta.chartSouthUnit = {0.0, 0.0, 1.0};
    strandedEjecta.voxelEdgeMeters = 0.5f;
    strandedEjecta.initialTemperatureKelvin = 1500.0f;
    strandedEjecta.temperatureKelvin = 1500.0f;
    strandedEjecta.targetBaseCellX = 0;
    strandedEjecta.targetBaseCellY = 0;
    strandedEjecta.targetSpanCells = 2U;
    strandedEjecta.targetCellAddedHeightMeters[0U] = 0.5f;
    strandedEjecta.targetCellAddedHeightMeters[1U] = 0.5f;
    strandedEjecta.targetCellAddedHeightMeters[2U] = 0.5f;
    strandedEjecta.targetCellAddedHeightMeters[3U] = 0.5f;
    strandedEjecta.pendingLiquidAbsorption = true;
    fallbackBolideSystem.ejectaVoxels.push_back(strandedEjecta);
    LandedLiquidEjectaPacket unabsorbedPacket = packet;
    unabsorbedPacket.ejectaVoxelIndex = 0U;
    const std::array<LandedLiquidEjectaPacket, 1U> unabsorbedList{unabsorbedPacket};
    const std::array<std::uint8_t, 1U> notAbsorbedFlags{0U};
    bool fallbackLedgerChanged = false;
    resolveLandedLiquidEjectaHandoff(fallbackBolideSystem, unabsorbedList, notAbsorbedFlags, fallbackLedgerChanged);
    double depositedFallbackVolume = 0.0;
    for (const auto& depositedPatch : fallbackBolideSystem.craterLedger->depositedVoxelPatches) {
        for (const auto& column : depositedPatch.columns) {
            depositedFallbackVolume += static_cast<double>(column.addedHeightMeters) * 0.25 * 0.25;
        }
    }
    const bool unabsorbedFallbackExact = fallbackLedgerChanged && fallbackBolideSystem.ejectaVoxels.empty() &&
                                         std::abs(depositedFallbackVolume - (0.5 * 0.5 * 0.5)) < 1.0e-6;

    // 4. Donor-backed conservative fissure melt extrusion: cold dry rock == 0, finite donor depletes monotonically to
    // 0.
    std::unordered_map<std::uint32_t, SubsurfaceMeltDonorReservoir> donorLedger;
    AuthoritativeMeltAvailabilitySample coldAvailability{};
    coldAvailability.donorCellIndex = 10U;
    coldAvailability.hasAuthoritativeShallowMelt = false;
    const ConservedFissureMeltTransaction coldTransaction =
        withdrawSubsurfaceMeltFromDonorLedger(donorLedger, coldAvailability, 64.0);
    LocalSurfaceFlowPatch fissurePatch = buildFlatLiquidFlowPatchFixture();
    std::array<LocalSurfaceFlowPatch*, 1U> singleFissurePatch{&fissurePatch};
    const PatchBudgetTotals preColdFissureTotals = sumPatchBudgets(singleFissurePatch);
    const PersistentSeismicFissureEdit coldFissureEdit =
        buildBrittleSeismicFissureEdit(8100U, {200, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, flowTestRadiusMeters, 6.2,
                                       LocalCrustalElasticProperties{}, coldAvailability, &coldTransaction);
    const bool coldFissureInjected =
        injectEmergentFissureMeltAcrossSurfaceFlowPatches(singleFissurePatch, coldFissureEdit, coldTransaction);
    const PatchBudgetTotals postColdFissureTotals = sumPatchBudgets(singleFissurePatch);
    const bool coldDonorZero =
        !coldTransaction.authorized && !coldFissureInjected &&
        std::abs(postColdFissureTotals.massKilograms - preColdFissureTotals.massKilograms) == 0.0;

    AuthoritativeMeltAvailabilitySample shallowMeltAvailability{};
    shallowMeltAvailability.hasAuthoritativeShallowMelt = true;
    shallowMeltAvailability.donorCellIndex = 77U;
    shallowMeltAvailability.donorCatchmentAreaSquareMeters = 100.0;
    shallowMeltAvailability.initialTransferableMeltVolumeCubicMeters = 40.0;
    shallowMeltAvailability.initialTransferableMeltMassKilograms = 40.0 * 2900.0;
    shallowMeltAvailability.meltTemperatureKelvin = 1650.0;
    shallowMeltAvailability.solidusTemperatureKelvin = 1380.0;
    shallowMeltAvailability.liquidusTemperatureKelvin = 1680.0;
    shallowMeltAvailability.densityKilogramsPerCubicMeter = 2900.0;
    shallowMeltAvailability.specificHeatJoulesPerKilogramKelvin = 1200.0;
    shallowMeltAvailability.liquidMassFraction = 0.90;
    shallowMeltAvailability.initialTransferableMeltEnthalpyJoules =
        shallowMeltAvailability.initialTransferableMeltMassKilograms * 1200.0 * 1650.0;
    shallowMeltAvailability.availableMeltThicknessMeters = 0.40;

    const PatchBudgetTotals initialDonorPatchTotals = sumPatchBudgets(singleFissurePatch);
    double totalWithdrawnVolume = 0.0;
    double totalWithdrawnMass = 0.0;
    double totalWithdrawnEnthalpy = 0.0;
    double previousRemainingVolume = shallowMeltAvailability.initialTransferableMeltVolumeCubicMeters;
    bool monotonicDepletion = true;
    for (int ruptureIndex = 0; ruptureIndex < 6; ++ruptureIndex) {
        const ConservedFissureMeltTransaction transaction =
            withdrawSubsurfaceMeltFromDonorLedger(donorLedger, shallowMeltAvailability, 64.0);
        const double currentRemainingVolume = donorLedger.at(77U).remainingVolumeCubicMeters;
        monotonicDepletion = monotonicDepletion && (currentRemainingVolume <= previousRemainingVolume + 1.0e-12);
        previousRemainingVolume = currentRemainingVolume;
        const PersistentSeismicFissureEdit fissureEdit = buildBrittleSeismicFissureEdit(
            8101U + static_cast<std::uint64_t>(ruptureIndex), {200, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0},
            flowTestRadiusMeters, 6.2, LocalCrustalElasticProperties{}, shallowMeltAvailability, &transaction);
        if (transaction.authorized) {
            const bool injected =
                injectEmergentFissureMeltAcrossSurfaceFlowPatches(singleFissurePatch, fissureEdit, transaction);
            monotonicDepletion = monotonicDepletion && injected;
            totalWithdrawnVolume += transaction.withdrawnVolumeCubicMeters;
            totalWithdrawnMass += transaction.withdrawnMassKilograms;
            totalWithdrawnEnthalpy += transaction.withdrawnEnthalpyJoules;
        }
    }
    const ConservedFissureMeltTransaction postExhaustionTransaction =
        withdrawSubsurfaceMeltFromDonorLedger(donorLedger, shallowMeltAvailability, 64.0);
    const PatchBudgetTotals finalDonorPatchTotals = sumPatchBudgets(singleFissurePatch);
    const bool donorConservationExact =
        coldDonorZero && monotonicDepletion && !postExhaustionTransaction.authorized &&
        donorLedger.at(77U).remainingVolumeCubicMeters == 0.0 && donorLedger.at(77U).remainingMassKilograms == 0.0 &&
        std::abs(totalWithdrawnVolume - shallowMeltAvailability.initialTransferableMeltVolumeCubicMeters) < 1.0e-9 &&
        std::abs((finalDonorPatchTotals.volumeCubicMeters - initialDonorPatchTotals.volumeCubicMeters) -
                 totalWithdrawnVolume) < 1.0e-9 &&
        std::abs((finalDonorPatchTotals.massKilograms - initialDonorPatchTotals.massKilograms) - totalWithdrawnMass) <
            1.0e-5 &&
        std::abs((finalDonorPatchTotals.enthalpyJoules - initialDonorPatchTotals.enthalpyJoules) -
                 totalWithdrawnEnthalpy) <= 1.0e-5 * totalWithdrawnEnthalpy;

    // 5. Cross-tile world-space splash & tsunami conservation at 2-tile edge & 4-tile junction with distinct T/rho.
    std::array<LocalSurfaceFlowPatch, 4U> quadSplashPatches{
        buildFlatLiquidFlowPatchFixture(-32.0, -32.0, 1900.0, 2900.0),
        buildFlatLiquidFlowPatchFixture(+32.0, -32.0, 2050.0, 2980.0),
        buildFlatLiquidFlowPatchFixture(-32.0, +32.0, 1980.0, 2940.0),
        buildFlatLiquidFlowPatchFixture(+32.0, +32.0, 2120.0, 3020.0),
    };
    std::array<LocalSurfaceFlowPatch*, 4U> quadSplashPointers{&quadSplashPatches[0U], &quadSplashPatches[1U],
                                                              &quadSplashPatches[2U], &quadSplashPatches[3U]};
    const PatchBudgetTotals preQuadSplash = sumPatchBudgets(quadSplashPointers);
    double quadSplashVolumeDelta = 1.0;
    const bool quadSplashInjected =
        injectBolideSplashWaveAcrossSurfaceFlowPatches(quadSplashPointers, impactEvent, &quadSplashVolumeDelta);
    const PatchBudgetTotals postQuadSplash = sumPatchBudgets(quadSplashPointers);
    const double quadSplashEnthalpyChange = postQuadSplash.enthalpyJoules - preQuadSplash.enthalpyJoules;
    const bool quadSplashConserved =
        quadSplashInjected && std::abs(quadSplashVolumeDelta) < 1.0e-9 &&
        std::abs(postQuadSplash.volumeCubicMeters - preQuadSplash.volumeCubicMeters) < 1.0e-9 &&
        std::abs(postQuadSplash.massKilograms - preQuadSplash.massKilograms) < 1.0e-4 &&
        quadSplashEnthalpyChange >= -1.0e-3 * std::max(preQuadSplash.enthalpyJoules, 1.0) &&
        quadSplashEnthalpyChange <= 0.25 * impactEvent.forecast.kineticEnergyJoules + 1.0e4;

    std::array<LocalSurfaceFlowPatch, 2U> edgeTsunamiPatches{
        buildFlatLiquidFlowPatchFixture(-32.0, 0.0, 1900.0, 2900.0),
        buildFlatLiquidFlowPatchFixture(+32.0, 0.0, 2100.0, 3000.0),
    };
    std::array<LocalSurfaceFlowPatch*, 2U> edgeTsunamiPointers{&edgeTsunamiPatches[0U], &edgeTsunamiPatches[1U]};
    const PatchBudgetTotals preEdgeTsunami = sumPatchBudgets(edgeTsunamiPointers);
    double edgeTsunamiVolumeDelta = 1.0;
    const bool edgeTsunamiInjected =
        injectCoseismicTsunamiAcrossSurfaceFlowPatches(edgeTsunamiPointers, tsunamiWave, &edgeTsunamiVolumeDelta);
    const PatchBudgetTotals postEdgeTsunami = sumPatchBudgets(edgeTsunamiPointers);
    const bool edgeTsunamiConserved =
        edgeTsunamiInjected && std::abs(edgeTsunamiVolumeDelta) < 1.0e-9 &&
        std::abs(postEdgeTsunami.volumeCubicMeters - preEdgeTsunami.volumeCubicMeters) < 1.0e-9 &&
        std::abs(postEdgeTsunami.massKilograms - preEdgeTsunami.massKilograms) < 1.0e-4 &&
        std::abs(postEdgeTsunami.enthalpyJoules - preEdgeTsunami.enthalpyJoules) <=
            1.0e-6 * std::max(preEdgeTsunami.enthalpyJoules, 1.0);

    std::array<LocalSurfaceFlowPatch, 4U> quadTsunamiPatches{
        buildFlatLiquidFlowPatchFixture(-32.0, -32.0, 1900.0, 2900.0),
        buildFlatLiquidFlowPatchFixture(+32.0, -32.0, 2050.0, 2980.0),
        buildFlatLiquidFlowPatchFixture(-32.0, +32.0, 1980.0, 2940.0),
        buildFlatLiquidFlowPatchFixture(+32.0, +32.0, 2120.0, 3020.0),
    };
    std::array<LocalSurfaceFlowPatch*, 4U> quadTsunamiPointers{&quadTsunamiPatches[0U], &quadTsunamiPatches[1U],
                                                               &quadTsunamiPatches[2U], &quadTsunamiPatches[3U]};
    const PatchBudgetTotals preQuadTsunami = sumPatchBudgets(quadTsunamiPointers);
    double quadTsunamiVolumeDelta = 1.0;
    const bool quadTsunamiInjected =
        injectCoseismicTsunamiAcrossSurfaceFlowPatches(quadTsunamiPointers, tsunamiWave, &quadTsunamiVolumeDelta);
    const PatchBudgetTotals postQuadTsunami = sumPatchBudgets(quadTsunamiPointers);
    const bool quadTsunamiConserved =
        quadTsunamiInjected && std::abs(quadTsunamiVolumeDelta) < 1.0e-9 &&
        std::abs(postQuadTsunami.volumeCubicMeters - preQuadTsunami.volumeCubicMeters) < 1.0e-9 &&
        std::abs(postQuadTsunami.massKilograms - preQuadTsunami.massKilograms) < 1.0e-4 &&
        std::abs(postQuadTsunami.enthalpyJoules - preQuadTsunami.enthalpyJoules) <=
            1.0e-6 * std::max(preQuadTsunami.enthalpyJoules, 1.0);

    const bool donorRollbackAndNoSelfCopyExact = verifyDonorRollbackAndNoLocalFlowDoubleCounting();

    std::printf("  [seismic-flow] splash(dV=%.2e m^3 hCenter=%.2fm hRim=%.2fm maxQ=%.2f) | "
                "tsunami(dV=%.2e m^3 range=[%.2f,%.2f]m) | ejectaErr(q=%.2e c=%.2e m=%.2e o=%.2e ok=%d) fallback=%d | "
                "donorConserved=%d donorRollbackNoSelfCopy=%d quadSplash=%d edgeTsunami=%d quadTsunami=%d\n",
                postSplashVolume - initialSplashVolume, centerDepth, maximumRimDepth, maximumDischarge,
                postTsunamiVolume - initialTsunamiVolume, minimumTsunamiDepth, maximumTsunamiDepth,
                quiescentResult.totalEnergyRelativeError, clampedResult.totalEnergyRelativeError,
                movingFlowResult.totalEnergyRelativeError, opposingFlowResult.totalEnergyRelativeError,
                ejectaKineticEnergyExact ? 1 : 0, unabsorbedFallbackExact ? 1 : 0, donorConservationExact ? 1 : 0,
                donorRollbackAndNoSelfCopyExact ? 1 : 0, quadSplashConserved ? 1 : 0, edgeTsunamiConserved ? 1 : 0,
                quadTsunamiConserved ? 1 : 0);
    return splashInjected && std::abs(splashNetVolumeDelta) < 1.0e-9 &&
           std::abs(postSplashVolume - initialSplashVolume) < 1.0e-9 && centerDepth < 7.0 && maximumRimDepth > 8.15 &&
           maximumDischarge > 1.0 && tsunamiInjected && std::abs(tsunamiNetVolumeDelta) < 1.0e-9 &&
           std::abs(postTsunamiVolume - initialTsunamiVolume) < 1.0e-9 &&
           (maximumTsunamiDepth - minimumTsunamiDepth) > 0.05 && ejectaAbsorbed && ejectaVolumeError < 1.0e-9 &&
           ejectaKineticEnergyExact && unabsorbedFallbackExact && donorConservationExact &&
           donorRollbackAndNoSelfCopyExact && quadSplashConserved && edgeTsunamiConserved && quadTsunamiConserved;
}

} // namespace derivean::engine::test
