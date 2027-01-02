#include "planet-columns/ColumnStratigraphyTestSupport.hpp"

#include "column-impacts/fn/EvolveColumnImpacts.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAdvection.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>

namespace derivean::simulation::test::columnStratigraphySuite {
namespace {

void checkJordanKeelInvariantAndImpactBasinShockContinuity(int& failures) {
    double lithosphereMeters = 90'000.0;
    double cratonicKeelMeters = 80'000.0;
    const double thickCrustMeters = 55'000.0;
    planetColumns::enforceColumnLithosphereKeelInvariant(lithosphereMeters, cratonicKeelMeters, thickCrustMeters);
    requireSimulationCondition(failures,
                               cratonicKeelMeters + thickCrustMeters <= lithosphereMeters + 1.0e-9 &&
                                   std::abs(cratonicKeelMeters - 35'000.0) < 1.0e-6,
                               "Jordan (1978) invariant clamps H_c + H_keel <= H_L cleanly under thickened crust");

    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 4U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableAtmosphere = false;
    auto baseState = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, baseState.has_value(),
                               "L4 initializes for resolved impact basin D = 2h continuity check");
    if (!baseState) {
        return;
    }
    setUniformCoolCrustState(*baseState, 20'000.0, 15'000.0, 290.0, 60'000.0);
    const core::Vector3Double impactDirection = baseState->grid->cellDirections[0U];

    auto runImpactForImpactorDiameter = [&](double impactorDiameterMeters, double& peakTemperatureOut,
                                            double& energyDriftOut, std::uint32_t& resolvedCountOut) -> bool {
        auto state = *baseState;
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(state);
        const std::array<crustalImpacts::PhysicalBolideImpactEvent, 1U> events{
            makeChondriticBolideEvent(impactDirection, impactorDiameterMeters)};
        auto applied = columnImpacts::applyBolideImpactEventsToCandidate(state, events);
        if (!applied) {
            return false;
        }
        const auto verified = planetColumns::verifyPlanetColumnStep(*baseState, state);
        const auto afterBalance = planetColumns::computePlanetColumnBalance(state);
        const double actualEnergyGain =
            planetColumns::computeCompensatedScalarDelta(
                beforeBalance.coreInternalEnergyJoules, beforeBalance.coreInternalEnergyCompensationJoules,
                afterBalance.coreInternalEnergyJoules, afterBalance.coreInternalEnergyCompensationJoules) +
            planetColumns::computeCompensatedScalarDelta(
                beforeBalance.mantleInternalEnergyJoules, beforeBalance.mantleInternalEnergyCompensationJoules,
                afterBalance.mantleInternalEnergyJoules, afterBalance.mantleInternalEnergyCompensationJoules) +
            planetColumns::computeCompensatedScalarDelta(
                beforeBalance.crustInternalEnergyJoules, beforeBalance.crustInternalEnergyCompensationJoules,
                afterBalance.crustInternalEnergyJoules, afterBalance.crustInternalEnergyCompensationJoules) +
            (afterBalance.volatileAndAtmosphereInternalEnergyJoules -
             beforeBalance.volatileAndAtmosphereInternalEnergyJoules) +
            planetColumns::computeCompensatedScalarDelta(
                beforeBalance.lithosphericGravitationalPotentialEnergyJoules,
                beforeBalance.lithosphericGravitationalPotentialEnergyCompensationJoules,
                afterBalance.lithosphericGravitationalPotentialEnergyJoules,
                afterBalance.lithosphericGravitationalPotentialEnergyCompensationJoules) +
            (afterBalance.lithosphericKineticEnergyJoules - beforeBalance.lithosphericKineticEnergyJoules) +
            (afterBalance.mantleKineticEnergyJoules - beforeBalance.mantleKineticEnergyJoules);
        const double expectedEnergyGain = computeBolideLedgerEnergyInputDeltaJoules(beforeBalance, afterBalance) -
                                          (afterBalance.cumulativeEscapedAtmosphericEnergyJoules -
                                           beforeBalance.cumulativeEscapedAtmosphericEnergyJoules);
        energyDriftOut =
            std::abs(actualEnergyGain - expectedEnergyGain) / std::max(beforeBalance.totalEnergyJoules, 1.0);
        peakTemperatureOut = *std::ranges::max_element(state.crustTemperatureKelvin);
        resolvedCountOut = applied->resolvedBasinCount;
        return verified.has_value();
    };

    double subResolvedPeakKelvin = 0.0;
    double subResolvedEnergyDrift = 1.0;
    std::uint32_t subResolvedCount = 0U;
    double resolvedPeakKelvin = 0.0;
    double resolvedEnergyDrift = 1.0;
    std::uint32_t resolvedCount = 0U;
    const bool subResolvedSucceeded =
        runImpactForImpactorDiameter(80'000.0, subResolvedPeakKelvin, subResolvedEnergyDrift, subResolvedCount);
    const bool resolvedSucceeded =
        runImpactForImpactorDiameter(120'000.0, resolvedPeakKelvin, resolvedEnergyDrift, resolvedCount);
    if (currentTest.verbose) {
        std::printf("  [Impact D=2h Single-Pass] sub=(resolved=%u Tmax=%.1f K dE=%.2e) "
                    "res=(resolved=%u Tmax=%.1f K dE=%.2e)\n",
                    subResolvedCount, subResolvedPeakKelvin, subResolvedEnergyDrift, resolvedCount, resolvedPeakKelvin,
                    resolvedEnergyDrift);
    }
    requireSimulationCondition(
        failures,
        subResolvedSucceeded && resolvedSucceeded && subResolvedCount == 0U && resolvedCount == 1U &&
            subResolvedEnergyDrift < 1.0e-14 && resolvedEnergyDrift < 1.0e-14 &&
            resolvedPeakKelvin >= subResolvedPeakKelvin * 0.5 && resolvedPeakKelvin <= subResolvedPeakKelvin * 2.5,
        "Resolved impact basin single-pass combined shock+fallback deposition conserves energy (< 1e-14) smoothly "
        "across D = 2h");
}

void checkAngularUnconformityTopDownExhumationAndBasalSpreading(int& failures) {
    columnStratigraphy::ColumnStratigraphyState state{};
    columnStratigraphy::initializeColumnStratigraphyState(state, 1U, 4U);

    const double maficMassPerArea = 6'000.0 * columnStratigraphy::maficGrainDensityKilogramsPerCubicMeter;
    const double felsicMassPerArea = 15'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter;
    columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(state, 0U, maficMassPerArea, 0.0, 0.5F, 1U);
    columnStratigraphy::emplaceBasalCrustIntoColumnStratigraphy(state, 0U, 0.0, felsicMassPerArea, 0.6F, 2U);
    columnStratigraphy::imprintTectonicDamageAndFabricOnColumnStratigraphy(state, 0U, 0.55, 0.75, 1.0, 0.5);

    const double coverSolidPerArea = 500.0 * columnStratigraphy::coarseClasticGrainDensityKilogramsPerCubicMeter;
    columnStratigraphy::StratigraphicDepositionRequest coverRequest{};
    coverRequest.felsicSilicateMassPerAreaKilogramsPerSquareMeter = coverSolidPerArea;
    coverRequest.coarseClasticMassPerAreaKilogramsPerSquareMeter = coverSolidPerArea;
    coverRequest.initialPorosityFraction = 0.40F;
    coverRequest.depositionTimeGigayears = 1.2F;
    coverRequest.subaqueousDeposition = true;
    coverRequest.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter = 1.0e6;
    const double drawnFluid = columnStratigraphy::depositOntoColumnStratigraphy(state, 0U, coverRequest)
                                  .withdrawnSurfaceWaterPerAreaKilogramsPerSquareMeter;

    const std::uint8_t unitsAfterDeposition = state.activeUnitCount[0U];
    const auto coverUnit = columnStratigraphy::readStratigraphicHorizonUnit(state, 0U, 2U);

    const double basalWithdrawRequest = 2'000.0 * columnStratigraphy::felsicGrainDensityKilogramsPerCubicMeter;
    const double basalWithdrawn =
        columnStratigraphy::withdrawBasalFelsicFromColumnStratigraphy(state, 0U, basalWithdrawRequest);
    const auto coverAfterSpreading = columnStratigraphy::readStratigraphicHorizonUnit(state, 0U, 2U);

    const auto excavation =
        columnStratigraphy::excavateColumnStratigraphyTopDown(state, 0U, coverSolidPerArea, false, true, 1.0);
    const auto exhumedLithology =
        columnStratigraphy::classifyHorizonDominantLithology(columnStratigraphy::readExposedTopHorizonUnit(state, 0U));
    const double fluidLiberationError =
        std::abs(excavation.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter - drawnFluid) /
        std::max(drawnFluid, 1.0);

    if (currentTest.verbose) {
        std::printf("  [Unconformity & Exhumation] units=%u->%u unconf=%.2f basalWithdrawn=%.2e coverFluidErr=%.2e "
                    "exhumedFelsic=%d\n",
                    static_cast<unsigned>(unitsAfterDeposition), static_cast<unsigned>(state.activeUnitCount[0U]),
                    coverUnit.basalUnconformitySharpness, basalWithdrawn, fluidLiberationError,
                    exhumedLithology == columnStratigraphy::HorizonDominantLithology::CrystallineFelsic ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        unitsAfterDeposition == 3U && coverUnit.basalUnconformitySharpness >= 0.35F &&
            std::abs(basalWithdrawn - basalWithdrawRequest) <= 1.0e-9 * basalWithdrawRequest &&
            std::abs(coverAfterSpreading.coarseClasticMassPerAreaKilogramsPerSquareMeter - coverSolidPerArea) <=
                1.0e-9 * coverSolidPerArea &&
            state.activeUnitCount[0U] == 2U &&
            exhumedLithology == columnStratigraphy::HorizonDominantLithology::CrystallineFelsic &&
            fluidLiberationError < 1.0e-14 && state.erosionHiatusPending[0U] == 1U,
        "Angular unconformity forms over damaged basement, Moho spreading preserves cover, and top-down erosion "
        "exhumes crystalline basement while conservatively liberating pore fluid");
}

} // namespace

void runColumnStratigraphyMechanicsChecks(int& failures) {
    checkJordanKeelInvariantAndImpactBasinShockContinuity(failures);
    checkAngularUnconformityTopDownExhumationAndBasalSpreading(failures);
}

} // namespace derivean::simulation::test::columnStratigraphySuite
