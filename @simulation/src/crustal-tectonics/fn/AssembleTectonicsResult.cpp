#include "crustal-tectonics/fn/AssembleTectonicsResult.hpp"

#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <span>
#include <utility>

namespace derivean::simulation::crustalTectonics {
namespace {

[[nodiscard]] double computeSurfaceReliefMeters(std::span<const double> surfaceRadiiMeters) noexcept {
    if (surfaceRadiiMeters.empty()) {
        return 0.0;
    }
    const auto [minimumIterator, maximumIterator] = std::ranges::minmax_element(surfaceRadiiMeters);
    return std::max(0.0, *maximumIterator - *minimumIterator);
}

} // namespace

std::expected<CrustalTectonicsResult, std::string> finalizeTectonicsStepAndCrustalSurface(
    world::MaterialFields workingFields, std::vector<thermodynamics::ThermodynamicState> finalStates,
    PlanetaryMorphologyMemory workingMorphology, LithosphericStressField stressField,
    crustalSurface::CrustalSurfaceResult crustalSurfaceResult,
    const mantleConvection::MantleConvectionLedger& convectionLedger, const CrustalDeformationSummary& crustalSummary,
    const BuoyantMeltAscentSummary& volcanicSummary, const PetrologicReactionSummary& petrologicSummary,
    const CrustalSurfaceMantleFeedbackSummary& mantleFeedbackSummary,
    const radialMechanics::HydrostaticRelaxationSummary& hydrostaticSummary,
    const TectonicsConservationAudit& conservation, const CrustalTectonicsConfiguration& configuration) {
    if (configuration.enableCrustalSurface) {
        crustalSurfaceResult.state.revision = workingFields.revision;
    }

    const double coarseSurfaceReliefMeters = computeSurfaceReliefMeters(workingFields.surfaceRadiusMeters);
    const double crustalSurfaceReliefMeters =
        configuration.enableCrustalSurface ? crustalSurfaceResult.peakSurfaceReliefMeters : 0.0;
    const double authoritativePeakReliefMeters =
        configuration.enableCrustalSurface ? crustalSurfaceReliefMeters : coarseSurfaceReliefMeters;

    const TectonicsLedger ledger{
        .totalSpeciesMassRelativeError = conservation.maximumSpeciesMassRelativeError,
        .advectionEnergyResidualJoules = convectionLedger.advectionEnergyResidualJoules +
                                         crustalSummary.advectionEnergyResidualJoules +
                                         volcanicSummary.advectionEnergyResidualJoules,
        .viscousDissipationEnergyJoules = convectionLedger.viscousDissipationEnergyJoules,
        .pressureVolumeWorkJoules =
            hydrostaticSummary.pressureVolumeWorkJoules + convectionLedger.adiabaticAdvectionWorkJoules,
        .netInternalEnergyChangeJoules = conservation.netInternalEnergyChangeJoules,
        .balanceResidualJoules = conservation.energyBalanceResidualJoules,
        .convectiveHeatTransportWatts = convectionLedger.convectiveHeatTransportWatts,
        .eruptedVolcanicMassKilograms = volcanicSummary.eruptedVolcanicMassKilograms,
        .emergedSurfaceFluidVolumeCubicMeters = volcanicSummary.emergedSurfaceFluidVolumeCubicMeters,
        .netVolcanicRadialVolumeDeltaCubicMeters = volcanicSummary.netRadialVolumeDeltaCubicMeters,
        .emplacedSurfaceFluidVolumeCubicMeters = crustalSurfaceResult.totalEmplacedSurfaceFluidVolumeCubicMeters,
        .surfaceFluidVolumeConservationRelativeError = crustalSurfaceResult.surfaceFluidVolumeConservationRelativeError,
        .exsolvedVolatileVolumeCubicMeters = volcanicSummary.exsolvedVolatileVolumeCubicMeters,
        .condensedVolatileVolumeCubicMeters = crustalSurfaceResult.totalCondensedVolatileVolumeCubicMeters,
        .petrologicDifferentiatedMassKilograms = petrologicSummary.differentiatedMassKilograms,
        .petrologicMetamorphosedMassKilograms = petrologicSummary.metamorphosedMassKilograms,
        .crustalPlatenessMetric = crustalSurfaceResult.platenessMetric,
        .crustalRigidInteriorAreaFraction = crustalSurfaceResult.rigidInteriorAreaFraction,
        .peakMountainToRiftReliefMeters = authoritativePeakReliefMeters,
        .maximumConvectiveVelocityMetersPerSecond = convectionLedger.maximumConvectiveVelocityMetersPerSecond,
        .maximumDivergenceRelativeResidual = convectionLedger.maximumDivergenceRelativeResidual,
        .clippedConvectionMassKilograms = convectionLedger.clippedMassTransferKilograms,
        .clippedCrustalVolumeCubicMeters = crustalSummary.clippedVolumeCubicMeters,
        .clippedVolcanicVolumeCubicMeters = volcanicSummary.clippedVolcanicVolumeCubicMeters,
        .viscosityBelowFloorCellCount = convectionLedger.viscosityBelowFloorCellCount,
        .viscosityInteriorCellCount = convectionLedger.viscosityInteriorCellCount,
        .viscosityAboveCeilingCellCount = convectionLedger.viscosityAboveCeilingCellCount,
        .hydrostaticPressureClampCount = hydrostaticSummary.pressureCeilingClampCount,
        .hydrostaticGravityClampCount = hydrostaticSummary.gravityFloorClampCount,
        .activeFaultColumnCount = stressField.activeFaultColumnCount,
        .activeThrustFaultColumnCount = stressField.activeThrustFaultColumnCount,
        .activeNormalFaultColumnCount = stressField.activeNormalFaultColumnCount,
        .activeStrikeSlipFaultColumnCount = stressField.activeStrikeSlipFaultColumnCount,
        .activeVolcanicColumnCount = volcanicSummary.activeVolcanicColumnCount,
        .convectionSubstepCount = convectionLedger.advectionSubstepCount,
        .crustalDeformationSubstepCount = crustalSummary.substepCount,
        .pressureSolverIterations = convectionLedger.pressureSolverIterations,
        .coarseSurfaceReliefMeters = coarseSurfaceReliefMeters,
        .crustalSurfaceReliefMeters = crustalSurfaceReliefMeters,
        .uncondensedVolatileVolumeCubicMeters = configuration.enableCrustalSurface
                                                    ? crustalSurfaceResult.totalUncondensedVolatileVolumeCubicMeters
                                                    : volcanicSummary.exsolvedVolatileVolumeCubicMeters,
        .delaminatedCrustVolumeCubicMeters = crustalSurfaceResult.delaminatedCrustVolumeCubicMeters,
        .delaminatedCrustMassKilograms = crustalSurfaceResult.delaminatedCrustMassKilograms,
        .thermallyAblatedCrustVolumeCubicMeters = crustalSurfaceResult.thermallyAblatedCrustVolumeCubicMeters,
        .thermallyAblatedCrustMassKilograms = crustalSurfaceResult.thermallyAblatedCrustMassKilograms,
        .externalImpactorMassKilograms = mantleFeedbackSummary.externalImpactorMassKilograms,
        .externalImpactorMetallicMassKilograms = mantleFeedbackSummary.externalImpactorMetallicMassKilograms,
        .externalImpactorSilicateMassKilograms = mantleFeedbackSummary.externalImpactorSilicateMassKilograms,
        .externalImpactorVolatileMassKilograms = mantleFeedbackSummary.externalImpactorVolatileMassKilograms,
        .externalImpactorHydrousMassKilograms = mantleFeedbackSummary.externalImpactorHydrousMassKilograms,
        .externalImpactThermalEnergyJoules = mantleFeedbackSummary.externalImpactThermalEnergyJoules,
    };

    const std::uint32_t mantleColumnCount = workingFields.grid ? workingFields.grid->totalCellCount : 0U;
    std::vector<float> mantleHorizontalVelocityEast(mantleColumnCount, 0.0F);
    std::vector<float> mantleHorizontalVelocityNorth(mantleColumnCount, 0.0F);
    const bool mantleConvectionActive = configuration.enableMantleConvection &&
                                        planetInitialization::isMantleConvectionEnabled(configuration.physicsStage);
    if (mantleConvectionActive && workingFields.grid &&
        stressField.basalVelocitiesMetersPerSecond.size() == mantleColumnCount) {
        const auto& mantleGrid = *workingFields.grid;
        for (std::uint32_t columnIndex = 0U; columnIndex < mantleColumnCount; ++columnIndex) {
            const core::Vector3Double& velocity = stressField.basalVelocitiesMetersPerSecond[columnIndex];
            const double east = core::computeDotProduct(velocity, mantleGrid.cellEastTangents[columnIndex]);
            const double north = core::computeDotProduct(velocity, mantleGrid.cellNorthTangents[columnIndex]);
            mantleHorizontalVelocityEast[columnIndex] = std::isfinite(east) ? static_cast<float>(east) : 0.0F;
            mantleHorizontalVelocityNorth[columnIndex] = std::isfinite(north) ? static_cast<float>(north) : 0.0F;
        }
    }

    TectonicSurfaceState surfaceState{
        .revision = workingFields.revision,
        .columns = std::move(stressField.columns),
        .mantleHorizontalVelocityEastMetersPerSecond = std::move(mantleHorizontalVelocityEast),
        .mantleHorizontalVelocityNorthMetersPerSecond = std::move(mantleHorizontalVelocityNorth),
        .ledger = ledger,
    };
    return CrustalTectonicsResult{
        .fields = std::move(workingFields),
        .states = std::move(finalStates),
        .surfaceState = std::move(surfaceState),
        .morphologyMemory = std::move(workingMorphology),
        .crustalSurface = std::move(crustalSurfaceResult.state),
        .ledger = ledger,
        .subductedCrustMassKilograms = crustalSurfaceResult.subductedCrustMassKilograms,
        .subductionMantleRecycledMassKilograms = crustalSurfaceResult.subductionMantleRecycledMassKilograms,
        .arcEmplacedCrustMassKilograms = crustalSurfaceResult.arcEmplacedCrustMassKilograms,
        .recycledRootMassRequestedKilograms = mantleFeedbackSummary.recycledRootMassRequestedKilograms,
        .recycledRootMassReturnedKilograms = mantleFeedbackSummary.recycledRootMassReturnedKilograms,
        .recycledRootMassResidualKilograms = mantleFeedbackSummary.recycledRootMassResidualKilograms,
        .subductionRecycledMassRequestedKilograms = mantleFeedbackSummary.subductionRecycledMassRequestedKilograms,
        .subductionRecycledMassReturnedKilograms = mantleFeedbackSummary.subductionRecycledMassReturnedKilograms,
        .subductionRecycledMassResidualKilograms = mantleFeedbackSummary.subductionRecycledMassResidualKilograms,
        .subductionRecycledMassMaterializedKilograms =
            mantleFeedbackSummary.subductionRecycledMassMaterializedKilograms,
        .channelFlowTransportedVolumeCubicMeters = crustalSurfaceResult.channelFlowTransportedVolumeCubicMeters,
        .channelFlowAttemptedActiveStep = crustalSurfaceResult.channelFlowAttemptedActiveStep,
        .channelFlowKktSignViolationCount = crustalSurfaceResult.channelFlowKktSignViolationCount,
        .channelFlowDonorClampSubstepCount = crustalSurfaceResult.channelFlowDonorClampSubstepCount,
        .channelFlowAiryOvershootSubstepCount = crustalSurfaceResult.channelFlowAiryOvershootSubstepCount,
        .channelFlowUnconvergedSubstepCount = crustalSurfaceResult.channelFlowUnconvergedSubstepCount,
        .plateSolverNonPositivePreconditionerEventCount = crustalSurfaceResult.nonPositivePreconditionerEventCount,
        .activeSubductionTrenchCellCount = crustalSurfaceResult.activeSubductionTrenchCellCount,
        .activeVolcanicArcCellCount = crustalSurfaceResult.activeVolcanicArcCellCount,
        .arcFluxFiftyPercentAreaFraction = crustalSurfaceResult.arcFluxFiftyPercentAreaFraction,
        .arcFluxNinetyPercentAreaFraction = crustalSurfaceResult.arcFluxNinetyPercentAreaFraction,
    };
}

} // namespace derivean::simulation::crustalTectonics
