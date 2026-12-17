#include "crustal-tectonics/fn/AssembleTectonicsResult.hpp"

#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"

#include <algorithm>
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
    std::span<const double> upperMantleDynamicPressurePascals,
    const mantleConvection::MantleConvectionLedger& convectionLedger, const CrustalDeformationSummary& crustalSummary,
    const BuoyantMeltAscentSummary& volcanicSummary, const PetrologicReactionSummary& petrologicSummary,
    const radialMechanics::HydrostaticRelaxationSummary& hydrostaticSummary,
    const TectonicsConservationAudit& conservation, const time::PhysicalInterval& interval, double durationSeconds,
    std::span<const thermodynamics::ComponentLaw> laws, const CrustalTectonicsConfiguration& configuration,
    const crustalSurface::CrustalSurfaceState* priorCrustalSurface, std::stop_token cancellation,
    core::WorkQueue* workQueue) {
    crustalSurface::CrustalSurfaceResult crustalSurfaceResult{};
    if (configuration.enableCrustalSurface) {
        auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
        thermalConfiguration.orbitConfiguration = configuration.orbitConfiguration;
        const auto columnSkinTemperatures = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
            workingFields, finalStates, laws, interval.beginSeconds + interval.durationSeconds, thermalConfiguration,
            workQueue);
        const crustalSurface::MantleColumnCouplingInputs mantleInputs{
            .basalVelocitiesMetersPerSecond = stressField.basalVelocitiesMetersPerSecond,
            .upperMantleViscositiesPascalSeconds = stressField.upperMantleViscositiesPascalSeconds,
            .basalShearThicknessesMeters = stressField.basalShearThicknessesMeters,
            .conductiveCrustThicknessesMeters = stressField.conductiveCrustThicknessesMeters,
            .intactYieldStressPascals = stressField.intactYieldStressPascals,
            .lithosphereCreepViscositiesPascalSeconds = stressField.lithosphereCreepViscositiesPascalSeconds,
            .surfaceFluidMobilityFactors = stressField.surfaceFluidMobilityFactors,
            .columnRadiatingSurfaceTemperaturesKelvin = columnSkinTemperatures,
            .surfaceFluidSources = volcanicSummary.surfaceFluidSources,
            .columnDifferentiatedCrustIncrements = petrologicSummary.columnDifferentiatedCrustIncrements,
            .upperMantleDynamicPressurePascals = upperMantleDynamicPressurePascals,
        };
        auto surfaceEvolved = crustalSurface::evolveCrustalSurface(
            workingFields, finalStates, laws, mantleInputs, durationSeconds, configuration.crustalSurfaceConfiguration,
            priorCrustalSurface, cancellation, workQueue);
        if (!surfaceEvolved) {
            return std::unexpected(std::move(surfaceEvolved.error()));
        }
        crustalSurfaceResult = std::move(*surfaceEvolved);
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
        .pressureVolumeWorkJoules = hydrostaticSummary.pressureVolumeWorkJoules,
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
    };

    TectonicSurfaceState surfaceState{
        .revision = workingFields.revision,
        .columns = std::move(stressField.columns),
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
        .arcEmplacedCrustMassKilograms = crustalSurfaceResult.arcEmplacedCrustMassKilograms,
        .channelFlowTransportedVolumeCubicMeters = crustalSurfaceResult.channelFlowTransportedVolumeCubicMeters,
        .activeSubductionTrenchCellCount = crustalSurfaceResult.activeSubductionTrenchCellCount,
        .activeVolcanicArcCellCount = crustalSurfaceResult.activeVolcanicArcCellCount,
        .arcFluxFiftyPercentAreaFraction = crustalSurfaceResult.arcFluxFiftyPercentAreaFraction,
        .arcFluxNinetyPercentAreaFraction = crustalSurfaceResult.arcFluxNinetyPercentAreaFraction,
    };
}

} // namespace derivean::simulation::crustalTectonics
