#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "crustal-tectonics/fn/ApplyCrustalDeformation.hpp"
#include "crustal-tectonics/fn/ApplyVolcanicAscent.hpp"
#include "crustal-tectonics/fn/EvaluateLithosphericStress.hpp"
#include "crustal-tectonics/fn/UpdateMorphologyMemory.hpp"
#include "crustal-tectonics/fn/VerifyTectonicsConservation.hpp"
#include "mantle-convection/fn/EvolveMantleConvection.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "radial-mechanics/fn/ComputeCellMobility.hpp"
#include "radial-mechanics/fn/ComputeTidalPotential.hpp"
#include "radial-mechanics/fn/SolveHydrostaticEquilibrium.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <utility>
#include <vector>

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

CrustalTectonicsConfiguration makeDefaultCrustalTectonicsConfiguration() noexcept {
    CrustalTectonicsConfiguration configuration{};
    configuration.orbitConfiguration = astronomy::makeInitialOrbitConfiguration();
    return configuration;
}

std::expected<CrustalTectonicsResult, std::string> evolveConvectionAndTectonics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::span<const thermodynamics::ComponentLaw> laws,
    const CrustalTectonicsConfiguration& configuration, std::stop_token cancellation, core::WorkQueue* workQueue,
    const PlanetaryMorphologyMemory* priorMorphologyMemory) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Convection and crustal tectonics cancelled");
    }
    const std::size_t totalCells = world::cellCount(fields);
    if (!fields.grid || fields.radialLayerCount == 0U || totalCells == 0U || initialStates.size() != totalCells) {
        return std::unexpected(
            "Convection and crustal tectonics requires consistent material fields and thermodynamic states");
    }
    const double durationSeconds = interval.durationSeconds.toDouble();
    if (!std::isfinite(durationSeconds) || !(durationSeconds > 0.0)) {
        return std::unexpected("Convection and crustal tectonics requires a positive finite physical interval");
    }

    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    world::MaterialFields workingFields = fields;

    // 1. 3D Quasi-Static Mantle Convection (buoyancy + div v = 0 pressure projection + advection + S11 viscous
    // heating).
    mantleConvection::MantleConvectionLedger convectionLedger{};
    std::vector<double> upperMantleEdgeVelocities(grid.edges.size(), 0.0);
    std::vector<double> upperMantleRadialVelocities(columnCount, 0.0);
    std::vector<double> columnConvectiveHeatFluxes(columnCount, 0.0);
    std::vector<double> cellCreepingViscosities(
        totalCells, configuration.convectionConfiguration.maximumCreepingViscosityPascalSeconds);

    if (configuration.enableMantleConvection) {
        auto convected =
            mantleConvection::evolveMantleConvection(workingFields, initialStates, interval, laws,
                                                     configuration.convectionConfiguration, cancellation, workQueue);
        if (!convected) {
            return std::unexpected(std::move(convected.error()));
        }
        workingFields = std::move(convected->fields);
        upperMantleEdgeVelocities = std::move(convected->upperMantleEdgeVelocitiesMetersPerSecond);
        upperMantleRadialVelocities = std::move(convected->upperMantleRadialVelocitiesMetersPerSecond);
        columnConvectiveHeatFluxes = std::move(convected->columnConvectiveHeatFluxWattsPerSquareMeter);
        cellCreepingViscosities = std::move(convected->cellCreepingViscositiesPascalSeconds);
        convectionLedger = convected->ledger;
    }

    PlanetaryMorphologyMemory workingMorphology =
        initializeWorkingMorphologyMemory(grid, priorMorphologyMemory, workingFields.revision);

    // 2. Basal convection traction -> 2D lithospheric strain-rate tensor -> strain-weakened Byerlee yield & Anderson
    // faults.
    auto stressResult = evaluateLithosphericStress(workingFields, initialStates, laws, upperMantleEdgeVelocities,
                                                   cellCreepingViscosities, columnConvectiveHeatFluxes, configuration,
                                                   &workingMorphology);
    if (!stressResult) {
        return std::unexpected(std::move(stressResult.error()));
    }
    LithosphericStressField& stressField = *stressResult;

    // 3. Conservative crustal thickening (mountains) & thinning (rifts/trenches) + thin-plate flexural spreading.
    CrustalDeformationSummary crustalSummary{};
    if (configuration.enableCrustalDeformation) {
        auto deformed =
            applyCrustalDeformation(workingFields, initialStates, upperMantleEdgeVelocities, cellCreepingViscosities,
                                    stressField, durationSeconds, configuration, cancellation, &workingMorphology);
        if (!deformed) {
            return std::unexpected(std::move(deformed.error()));
        }
        crustalSummary = *deformed;
    }

    // 4. Buoyant Darcy partial-melt magma ascent & volcanism (McKenzie 1984).
    VolcanicAscentSummary volcanicSummary{};
    if (configuration.enableVolcanism) {
        auto erupted = applyVolcanicAscent(workingFields, initialStates, laws, upperMantleRadialVelocities, stressField,
                                           durationSeconds, configuration, cancellation, &workingMorphology);
        if (!erupted) {
            return std::unexpected(std::move(erupted.error()));
        }
        volcanicSummary = *erupted;
    }

    const bool anyMatterChanged =
        convectionLedger.massTransferred || crustalSummary.massTransferred || volcanicSummary.massTransferred;

    // 5. ALE radial hydrostatic re-equilibration so surfaceRadiusMeters reflects mountains, rifts, and volcanic
    // shields.
    radialMechanics::HydrostaticRelaxationSummary hydrostaticSummary{};
    if (configuration.enableHydrostaticEquilibrium && anyMatterChanged) {
        auto mobilities = radialMechanics::computeCellMobilities(initialStates, laws);
        if (!mobilities) {
            return std::unexpected(std::move(mobilities.error()));
        }
        std::vector<double> tidalCoefficients(columnCount, 0.0);
        if (configuration.enableTidalPotential) {
            auto computedTides = radialMechanics::computeColumnTidalRadialCoefficients(
                workingFields, interval, configuration.orbitConfiguration);
            if (!computedTides) {
                return std::unexpected(std::move(computedTides.error()));
            }
            tidalCoefficients = std::move(*computedTides);
        }
        radialMechanics::RadialMechanicsConfiguration hydrostaticConfiguration{};
        hydrostaticConfiguration.enableBuoyancySettling = false;
        hydrostaticConfiguration.enableHydrostaticEquilibrium = true;
        hydrostaticConfiguration.enableTidalPotential = configuration.enableTidalPotential;
        hydrostaticConfiguration.orbitConfiguration = configuration.orbitConfiguration;
        auto relaxed =
            radialMechanics::solveHydrostaticEquilibrium(workingFields, initialStates, *mobilities, tidalCoefficients,
                                                         laws, hydrostaticConfiguration, cancellation, workQueue);
        if (!relaxed) {
            return std::unexpected(std::move(relaxed.error()));
        }
        hydrostaticSummary = *relaxed;
    }

    if (auto validFields = world::validateMaterialFields(workingFields); !validFields) {
        return std::unexpected("Convection and tectonics produced invalid material fields: " + validFields.error());
    }

    std::vector<thermodynamics::ThermodynamicState> finalStates;
    if (anyMatterChanged) {
        auto recovered = thermodynamics::recoverMaterialStates(workingFields, laws, workQueue);
        if (!recovered) {
            return std::unexpected(std::format("Convection and tectonics EOS recovery failed: {}",
                                               recovered.error().materialError.reason));
        }
        finalStates = std::move(*recovered);
    } else {
        finalStates.assign(initialStates.begin(), initialStates.end());
    }

    const double expectedEnergyChange =
        convectionLedger.viscousDissipationEnergyJoules + hydrostaticSummary.pressureVolumeWorkJoules;
    const double fluxScale = std::abs(convectionLedger.viscousDissipationEnergyJoules) +
                             std::abs(hydrostaticSummary.pressureVolumeWorkJoules);
    auto conservation = verifyTectonicsConservation(
        "Convection and tectonics", fields, workingFields, expectedEnergyChange, fluxScale,
        configuration.speciesMassConservationRelativeTolerance, configuration.energyBalanceRelativeTolerance);
    if (!conservation) {
        return std::unexpected(std::move(conservation.error()));
    }

    const TectonicsLedger ledger{
        .totalSpeciesMassRelativeError = conservation->maximumSpeciesMassRelativeError,
        .advectionEnergyResidualJoules = convectionLedger.advectionEnergyResidualJoules +
                                         crustalSummary.advectionEnergyResidualJoules +
                                         volcanicSummary.advectionEnergyResidualJoules,
        .viscousDissipationEnergyJoules = convectionLedger.viscousDissipationEnergyJoules,
        .pressureVolumeWorkJoules = hydrostaticSummary.pressureVolumeWorkJoules,
        .netInternalEnergyChangeJoules = conservation->netInternalEnergyChangeJoules,
        .balanceResidualJoules = conservation->energyBalanceResidualJoules,
        .convectiveHeatTransportWatts = convectionLedger.convectiveHeatTransportWatts,
        .eruptedVolcanicMassKilograms = volcanicSummary.eruptedVolcanicMassKilograms,
        .peakMountainToRiftReliefMeters = computeSurfaceReliefMeters(workingFields.surfaceRadiusMeters),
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
        .ledger = ledger,
    };
}

std::expected<CrustalTectonicsResult, std::string> evolveConvectionAndTectonics(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> initialStates,
    const time::PhysicalInterval& interval, std::stop_token cancellation, core::WorkQueue* workQueue,
    const PlanetaryMorphologyMemory* priorMorphologyMemory) {
    return evolveConvectionAndTectonics(fields, initialStates, interval, thermodynamics::defaultComponentLaws(),
                                        makeDefaultCrustalTectonicsConfiguration(), std::move(cancellation), workQueue,
                                        priorMorphologyMemory);
}

} // namespace derivean::simulation::crustalTectonics
