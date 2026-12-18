#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/SurfaceFluidThermalCommit.hpp"
#include "crustal-tectonics/fn/AdvanceBuoyantMeltColumn.hpp"
#include "crustal-tectonics/fn/ApplyCrustalSurfaceMantleFeedback.hpp"
#include "crustal-tectonics/fn/ApplyPetrologicReactions.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "matter/fn/SpeciesInventoryOperations.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
#include "thermal-evolution/fn/ComputeRadiogenicHeating.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <vector>

namespace derivean::simulation::test {
namespace {

void checkMultiProductThreeDimensionalPetrologyAccumulation(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 17U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 1950.0;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Fix #1 3D multi-product planet initializes");
    if (!initialized) {
        return;
    }

    constexpr std::uint32_t secondaryMaficProductKey = 9U;
    const auto defaultLaws = thermodynamics::defaultComponentLaws();
    std::vector<thermodynamics::ComponentLaw> customLaws(defaultLaws.begin(), defaultLaws.end());
    auto customProductLaw = customLaws[2];
    customProductLaw.component = secondaryMaficProductKey;
    customProductLaw.equationOfState.component = secondaryMaficProductKey;
    customProductLaw.equationOfState.partialMeltProductComponent = thermodynamics::felsicComponent;
    customProductLaw.equationOfState.referenceDensityKilogramsPerCubicMeter = 3050.0;
    customLaws.push_back(customProductLaw);
    for (auto& law : customLaws) {
        if (law.component == thermodynamics::eclogiteComponent) {
            law.equationOfState.partialMeltProductComponent = secondaryMaficProductKey;
            law.equationOfState.partialMeltDifferentiationFraction = 0.65;
        }
    }

    world::MaterialFields fields = *initialized->matter->fields;
    const std::uint32_t surfaceCell = world::surfaceCellIndex(0U, fields.radialLayerCount);
    const double existingForsterite = world::cellMassKilograms(fields, surfaceCell);
    std::vector<world::ComponentMass> updatedComponents;
    std::vector<std::size_t> updatedOffsets;
    updatedOffsets.reserve(fields.componentOffsets.size());
    updatedOffsets.push_back(0U);
    for (std::size_t cell = 0U; cell < world::cellCount(fields); ++cell) {
        const auto view = world::componentsAt(fields, cell);
        for (const auto& entry : view) {
            updatedComponents.push_back(entry);
        }
        if (cell == surfaceCell) {
            updatedComponents.push_back(world::ComponentMass{
                .component = thermodynamics::eclogiteComponent,
                .kilograms = 0.25 * existingForsterite,
            });
        }
        updatedOffsets.push_back(updatedComponents.size());
    }
    fields.components = std::move(updatedComponents);
    fields.componentOffsets = std::move(updatedOffsets);

    std::vector<thermodynamics::ThermodynamicState> states = initialized->material;
    states[surfaceCell].pressurePascals = 2.0e8;
    states[surfaceCell].temperatureKelvin = 1520.0;

    auto fieldsFour = fields;
    core::WorkQueue fourQueue(4U);
    const double stepSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    auto summarySingle = crustalTectonics::applyPetrologicReactions(fields, states, customLaws, stepSeconds, nullptr);
    auto summaryFour =
        crustalTectonics::applyPetrologicReactions(fieldsFour, states, customLaws, stepSeconds, &fourQueue);
    requireSimulationCondition(failures, summarySingle.has_value() && summaryFour.has_value(),
                               "Fix #1: multi-product 3D petrologic reaction succeeds");
    if (!summarySingle || !summaryFour) {
        return;
    }

    bool foundBasaltOnColumnZero = false;
    bool foundSecondaryProductOnColumnZero = false;
    for (const auto& entry : summarySingle->columnDifferentiatedCrustIncrements) {
        if (entry.mantleColumnIndex == 0U && entry.targetLayerIndex == crustalSurface::lowerCrustLayerIndex) {
            if (entry.productSpeciesKey == static_cast<std::uint8_t>(thermodynamics::basaltComponent) &&
                entry.productVolumeCubicMeters > 0.0) {
                foundBasaltOnColumnZero = true;
            }
            if (entry.productSpeciesKey == static_cast<std::uint8_t>(secondaryMaficProductKey) &&
                entry.productVolumeCubicMeters > 0.0) {
                foundSecondaryProductOnColumnZero = true;
            }
        }
    }
    requireSimulationCondition(
        failures,
        foundBasaltOnColumnZero && foundSecondaryProductOnColumnZero &&
            summarySingle->columnDifferentiatedCrustIncrements == summaryFour->columnDifferentiatedCrustIncrements,
        "Fix #1: 3D petrologic accumulator preserves multiple distinct product species in the same column/layer "
        "without overwrite and is 1T == 4T bitwise identical");
}

void checkVolumeWeightedSubstepRemainingCoolingDuration(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 2300.0;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Fix #2 volcanic substep planet initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    world::MaterialFields baseFields = *initialized->matter->fields;
    const std::uint32_t layerCount = baseFields.radialLayerCount;
    const std::uint32_t surfaceCell = world::surfaceCellIndex(0U, layerCount);
    const std::uint32_t sourceCell = world::columnCellIndex(0U, layerCount - 2U, layerCount);
    baseFields.internalEnergyJoules[surfaceCell] *= 0.45;
    baseFields.internalEnergyJoules[sourceCell] *= 1.35;
    auto states = thermodynamics::recoverMaterialStates(baseFields, laws);
    requireSimulationCondition(failures, states.has_value(), "Fix #2 volcanic substep states recover");
    if (!states) {
        return;
    }

    crustalTectonics::TectonicColumnDiagnostics diagnostics{};
    diagnostics.horizontalDivergencePerSecond = 2.0e-14;
    diagnostics.shearStrainRatePerSecond = 1.0e-14;
    diagnostics.deviatoricStressPascals = 2.0e8;
    diagnostics.yieldStressPascals = 1.0e8;
    const auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();

    const double longDurationSeconds = 20.0e6 * chronology::secondsPerJulianYear;
    const crustalTectonics::BuoyantMeltColumnContext multiSubstepContext{
        .columnIndex = 0U,
        .surfaceCellIndex = surfaceCell,
        .primarySourceCellIndex = sourceCell,
        .radialUpwellingSpeedMetersPerSecond = 2.0e-9,
        .sourceViscosityPascalSeconds = 1.0e19,
        .drivingStressPascals = 2.0e8,
        .conductiveCrustThicknessMeters = 8000.0,
        .surfaceSolidFraction = 1.0,
        .peakLithosphericStrengthPascals = 1.0e8,
        .cohesionPascals = 1.0e7,
        .accumulatedPlasticStrain = 0.25,
        .totalPlanetMassKilograms = initialized->totalMassKilograms,
        .durationSeconds = longDurationSeconds,
    };
    world::MaterialFields multiFields = baseFields;
    const auto multiOutcome = crustalTectonics::advanceBuoyantMeltColumn(multiFields, *states, laws, diagnostics,
                                                                         multiSubstepContext, configuration);
    requireSimulationCondition(
        failures,
        multiOutcome.massTransferred && multiOutcome.remainingCoolingDurationSeconds > 0.1 * longDurationSeconds &&
            multiOutcome.remainingCoolingDurationSeconds < longDurationSeconds &&
            multiOutcome.surfaceFluidSource.remainingCoolingDurationSeconds.has_value() &&
            *multiOutcome.surfaceFluidSource.remainingCoolingDurationSeconds ==
                multiOutcome.remainingCoolingDurationSeconds,
        "Fix #2: multi-substep volcanic eruption accumulates positive volume-weighted remainingCoolingDurationSeconds "
        "across substeps instead of last substep 0.0 s");

    // T1: Continuous volcanic flux timing is decoupled from numerical substep count N (carries exact continuous-flux
    // first time moment instead of collapsing to 0.0 on N=1), while instantaneous timestamp records preserve exact 0.0.
    crustalTectonics::BuoyantMeltColumnContext shortContext = multiSubstepContext;
    shortContext.durationSeconds = 3600.0;
    std::array<double, 3> shortRemainingDurations{};
    bool shortAllContinuous = true;
    for (std::size_t index = 0U; index < 3U; ++index) {
        shortContext.forcedSubstepCount = static_cast<std::uint32_t>(1U << index); // N = 1, 2, 4
        world::MaterialFields substepFields = baseFields;
        const auto substepOutcome = crustalTectonics::advanceBuoyantMeltColumn(
            substepFields, *states, laws, diagnostics, shortContext, configuration);
        shortRemainingDurations[index] = substepOutcome.remainingCoolingDurationSeconds;
        if (!substepOutcome.massTransferred ||
            !substepOutcome.surfaceFluidSource.remainingCoolingDurationSeconds.has_value() ||
            *substepOutcome.surfaceFluidSource.remainingCoolingDurationSeconds !=
                substepOutcome.remainingCoolingDurationSeconds ||
            substepOutcome.surfaceFluidSource.timingMode !=
                crustalSurface::SurfaceFluidSourceTimingMode::continuousIntervalFlux) {
            shortAllContinuous = false;
        }
    }
    const double shortMidpointSeconds = 0.5 * shortContext.durationSeconds;
    const double shortMaxSpread = std::max({std::abs(shortRemainingDurations[0] - shortRemainingDurations[1]),
                                            std::abs(shortRemainingDurations[1] - shortRemainingDurations[2]),
                                            std::abs(shortRemainingDurations[0] - shortRemainingDurations[2])});

    // Longer interval with substantial drainage: N=1 vs N=2 vs N=4 agree cleanly on remaining cooling duration.
    crustalTectonics::BuoyantMeltColumnContext mediumContext = multiSubstepContext;
    mediumContext.durationSeconds = 5.0e5 * chronology::secondsPerJulianYear;
    std::array<double, 3> mediumRemainingDurations{};
    bool mediumAllTransferred = true;
    for (std::size_t index = 0U; index < 3U; ++index) {
        mediumContext.forcedSubstepCount = static_cast<std::uint32_t>(1U << index); // N = 1, 2, 4
        world::MaterialFields substepFields = baseFields;
        const auto substepOutcome = crustalTectonics::advanceBuoyantMeltColumn(
            substepFields, *states, laws, diagnostics, mediumContext, configuration);
        mediumRemainingDurations[index] = substepOutcome.remainingCoolingDurationSeconds;
        if (!substepOutcome.massTransferred || !(substepOutcome.remainingCoolingDurationSeconds > 0.0)) {
            mediumAllTransferred = false;
        }
    }
    const double mediumMaxRelativeSpread =
        std::max({std::abs(mediumRemainingDurations[0] - mediumRemainingDurations[1]),
                  std::abs(mediumRemainingDurations[1] - mediumRemainingDurations[2]),
                  std::abs(mediumRemainingDurations[0] - mediumRemainingDurations[2])}) /
        std::max(mediumRemainingDurations[2], 1.0);

    // Instantaneous timestamped fluid record (e.g. bolide impact melt at step boundary) preserves exact 0.0 spread.
    crustalSurface::SurfaceFluidSourceRecord instantaneousZeroRecord{};
    instantaneousZeroRecord.timingMode = crustalSurface::SurfaceFluidSourceTimingMode::instantaneousTimestamp;
    instantaneousZeroRecord.remainingCoolingDurationSeconds = 0.0;
    const double resolvedInstantaneousZero =
        crustalSurface::resolveSurfaceFluidSpreadDurationSeconds(instantaneousZeroRecord, 3600.0);

    // Unified CrustalColumnThicknessBreakdown helper: multi-substep lower-crust basal return + refractory emplacement
    // matches single-aggregate update identically (lower crust scaled by 1-f; upper/surface untouched by basal return).
    const crustalSurface::CrustalColumnThicknessBreakdown initialBreakdown{
        .lowerCrustThicknessMeters = 5000.0,
        .upperAndSurfaceThicknessMeters = 3000.0,
    };
    const double substepReturnFraction = 0.01;
    const double aggregateReturnFraction = 1.0 - (1.0 - substepReturnFraction) * (1.0 - substepReturnFraction);
    const auto afterFirstSubstep = crustalSurface::applyVolcanicBasalReturnAndEmplacementToColumnThickness(
        initialBreakdown, substepReturnFraction, 500.0);
    const auto afterSecondSubstep = crustalSurface::applyVolcanicBasalReturnAndEmplacementToColumnThickness(
        afterFirstSubstep, substepReturnFraction, 500.0);
    const auto afterAggregate = crustalSurface::applyVolcanicBasalReturnAndEmplacementToColumnThickness(
        initialBreakdown, aggregateReturnFraction, 1000.0);
    const double breakdownDifferenceMeters =
        std::abs(afterSecondSubstep.lowerCrustThicknessMeters - afterAggregate.lowerCrustThicknessMeters) +
        std::abs(afterSecondSubstep.upperAndSurfaceThicknessMeters - afterAggregate.upperAndSurfaceThicknessMeters);
    const double expectedUnifiedTotalMeters = 5000.0 * (1.0 - aggregateReturnFraction) + 4000.0;

    requireSimulationCondition(
        failures,
        shortAllContinuous && std::abs(shortRemainingDurations[0] - shortMidpointSeconds) < 1.0 &&
            shortMaxSpread < 1.0e-2 && mediumAllTransferred && mediumMaxRelativeSpread < 0.02 &&
            resolvedInstantaneousZero == 0.0 && breakdownDifferenceMeters < 1.0e-11 &&
            std::abs(afterAggregate.totalThicknessMeters() - expectedUnifiedTotalMeters) < 1.0e-11,
        "T1: continuous volcanic eruption timing is invariant across N=1,2,4 substeps (midpoint ~0.5*dt, <2% spread "
        "over 500 kyr), instantaneous 0.0 timestamp stays exact 0.0, and unified crust thickness helper matches "
        "multi-substep vs aggregate basal return + emplacement (<1e-11 m)");
}

void checkSeparateCoarseAndCrustalReliefDiagnostics(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 2U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 1800.0;
    initializationConfiguration.mixingAmplitude = 0.05;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Fix #5 relief diagnostic planet initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    auto withCrustConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
    withCrustConfiguration.enableCrustalSurface = true;
    auto withoutCrustConfiguration = withCrustConfiguration;
    withoutCrustConfiguration.enableCrustalSurface = false;

    auto evolvedWithCrust = crustalTectonics::evolveConvectionAndTectonics(
        *initialized->matter->fields, initialized->material, interval, laws, withCrustConfiguration);
    auto evolvedWithoutCrust = crustalTectonics::evolveConvectionAndTectonics(
        *initialized->matter->fields, initialized->material, interval, laws, withoutCrustConfiguration);
    requireSimulationCondition(failures, evolvedWithCrust.has_value() && evolvedWithoutCrust.has_value(),
                               "Fix #5 relief diagnostic steps succeed");
    if (!evolvedWithCrust || !evolvedWithoutCrust) {
        return;
    }

    const auto [minimumRadiusIterator, maximumRadiusIterator] =
        std::ranges::minmax_element(evolvedWithCrust->fields.surfaceRadiusMeters);
    const double expectedCoarseRelief = std::max(0.0, *maximumRadiusIterator - *minimumRadiusIterator);
    const auto [minimumElevationIterator, maximumElevationIterator] =
        std::ranges::minmax_element(evolvedWithCrust->crustalSurface.surfaceElevationMeters);
    const double expectedCrustalRelief =
        std::max(0.0, static_cast<double>(*maximumElevationIterator) - static_cast<double>(*minimumElevationIterator));

    const auto [minimumRadiusWithoutCrust, maximumRadiusWithoutCrust] =
        std::ranges::minmax_element(evolvedWithoutCrust->fields.surfaceRadiusMeters);
    const double expectedNoCrustCoarseRelief = std::max(0.0, *maximumRadiusWithoutCrust - *minimumRadiusWithoutCrust);

    if (currentTest.verbose) {
        std::printf("[Fix #5 relief split] coarseRelief=%.2f m crustalRelief=%.2f m peakWithCrust=%.2f m "
                    "peakWithoutCrust=%.2f m\n",
                    evolvedWithCrust->ledger.coarseSurfaceReliefMeters,
                    evolvedWithCrust->ledger.crustalSurfaceReliefMeters,
                    evolvedWithCrust->ledger.peakMountainToRiftReliefMeters,
                    evolvedWithoutCrust->ledger.peakMountainToRiftReliefMeters);
    }
    requireSimulationCondition(
        failures,
        std::abs(evolvedWithCrust->ledger.coarseSurfaceReliefMeters - expectedCoarseRelief) < 1.0e-6 &&
            std::abs(evolvedWithCrust->ledger.crustalSurfaceReliefMeters - expectedCrustalRelief) < 1.0e-4 &&
            evolvedWithCrust->ledger.peakMountainToRiftReliefMeters ==
                evolvedWithCrust->ledger.crustalSurfaceReliefMeters &&
            evolvedWithoutCrust->ledger.crustalSurfaceReliefMeters == 0.0 &&
            std::abs(evolvedWithoutCrust->ledger.coarseSurfaceReliefMeters - expectedNoCrustCoarseRelief) < 1.0e-6 &&
            evolvedWithoutCrust->ledger.peakMountainToRiftReliefMeters ==
                evolvedWithoutCrust->ledger.coarseSurfaceReliefMeters,
        "Fix #5: TectonicsLedger publishes coarseSurfaceReliefMeters and crustalSurfaceReliefMeters separately "
        "without std::max grid mixing");
}

void checkPhase4g6b2PetrologySyncAndTwoWayMantleFeedback(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();

    // 1. B P0-11: 7 km surface oceanic basalt in a ~100 km surface shell NEVER spontaneously eclogitizes even when
    //    the shell midpoint pressure exceeds 1.2 GPa; deep subducted interior basalt at 2.0 GPa DOES eclogitize.
    {
        planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
        initializationConfiguration.seed = 31U;
        initializationConfiguration.subdivisionLevel = 1U;
        initializationConfiguration.radialLayerCount = 6U;
        initializationConfiguration.potentialTemperatureKelvin = 1650.0;
        initializationConfiguration.mixingAmplitude = 0.0;
        auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
        requireSimulationCondition(failures, initialized.has_value(), "B P0-11 petrology sphere initializes");
        if (!initialized) {
            return;
        }
        world::MaterialFields fields = *initialized->matter->fields;
        std::vector<thermodynamics::ThermodynamicState> states = initialized->material;
        const std::uint32_t layerCount = fields.radialLayerCount;
        const std::uint32_t surfaceCell = world::surfaceCellIndex(0U, layerCount);
        const std::uint32_t interiorCell = world::columnCellIndex(1U, layerCount - 2U, layerCount);

        // Place ~7% volume (~7 km) basalt into the coarse surface shell and basalt into an interior cell.
        const double surfaceMass = world::cellMassKilograms(fields, surfaceCell);
        const double interiorMass = world::cellMassKilograms(fields, interiorCell);
        const double surfaceBasaltMass = 0.065 * surfaceMass;
        const double interiorBasaltMass = 0.25 * interiorMass;
        static_cast<void>(matter::adjustCellComponentMass(fields, surfaceCell, thermodynamics::forsteriteComponent,
                                                          -surfaceBasaltMass));
        static_cast<void>(
            matter::adjustCellComponentMass(fields, surfaceCell, thermodynamics::basaltComponent, surfaceBasaltMass));
        static_cast<void>(matter::adjustCellComponentMass(fields, interiorCell, thermodynamics::forsteriteComponent,
                                                          -interiorBasaltMass));
        static_cast<void>(
            matter::adjustCellComponentMass(fields, interiorCell, thermodynamics::basaltComponent, interiorBasaltMass));

        states[surfaceCell].pressurePascals = 1.6e9;
        states[surfaceCell].temperatureKelvin = 950.0;
        states[interiorCell].pressurePascals = 2.0e9;
        states[interiorCell].temperatureKelvin = 950.0;

        const double stepSeconds = 50.0e6 * chronology::secondsPerJulianYear;
        auto reacted = crustalTectonics::applyPetrologicReactions(fields, states, laws, stepSeconds);
        requireSimulationCondition(failures, reacted.has_value(), "B P0-11 petrologic reaction step succeeds");
        if (!reacted) {
            return;
        }
        double surfaceEclogiteMass = 0.0;
        for (const auto& entry : world::componentsAt(fields, surfaceCell)) {
            if (entry.component == thermodynamics::eclogiteComponent) {
                surfaceEclogiteMass += entry.kilograms;
            }
        }
        double interiorEclogiteMass = 0.0;
        for (const auto& entry : world::componentsAt(fields, interiorCell)) {
            if (entry.component == thermodynamics::eclogiteComponent) {
                interiorEclogiteMass += entry.kilograms;
            }
        }
        requireSimulationCondition(
            failures, surfaceEclogiteMass == 0.0 && interiorEclogiteMass > 0.0,
            "B P0-11: 7 km surface oceanic basalt never spontaneously eclogitizes in coarse surface shell (0 kg "
            "eclogite), while deep 2.0 GPa interior basalt metamorphoses to eclogite");
    }

    // 2. A P1-1, A P1-4, Krok 3 Single Owner: Zero 1-step lag in 2D->3D continental sync, non-zero wired convective
    //    heat flux, single crustal owner (0 legacy coarse deformation substeps), and exact silicate & radiogenic
    //    conservation.
    {
        planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
        initializationConfiguration.seed = 37U;
        initializationConfiguration.subdivisionLevel = 1U;
        initializationConfiguration.radialLayerCount = 6U;
        initializationConfiguration.potentialTemperatureKelvin = 1800.0;
        initializationConfiguration.mixingAmplitude = 0.02;
        auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
        requireSimulationCondition(failures, initialized.has_value(), "Zero-lag sync & flux sphere initializes");
        if (!initialized) {
            return;
        }
        const auto& initialFields = *initialized->matter->fields;
        const std::vector<double> baselineSkins(initialFields.grid->totalCellCount, 280.0);
        auto surfaceInit =
            crustalSurface::initializeCrustalSurface(initialFields, initialized->material, laws, baselineSkins);
        requireSimulationCondition(failures, surfaceInit.has_value(), "Initial crustal surface builds cleanly");
        if (!surfaceInit) {
            return;
        }
        crustalSurface::CrustalSurfaceState continentSurface = *surfaceInit;
        const auto surfaceHierarchy =
            sphericalMultigrid::acquireSphericalGridHierarchy(continentSurface.subdivisionLevel);
        requireSimulationCondition(failures, surfaceHierarchy && !surfaceHierarchy->gridsByLevel.empty(),
                                   "Zero-lag sync acquires surface grid");
        if (!surfaceHierarchy || surfaceHierarchy->gridsByLevel.empty()) {
            return;
        }
        const auto& surfaceGrid = *surfaceHierarchy->gridsByLevel.back();
        const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
        for (std::uint32_t cell = 0U; cell < continentSurface.cellCount; ++cell) {
            if (surfaceGrid.cellDirections[cell].coordinateY > 0.45) {
                continentSurface.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 35000.0F;
                continentSurface.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][cell] = felsicKey;
            }
        }

        auto sumRadiogenicPower = [&](const world::MaterialFields& currentFields) {
            auto powers = thermalEvolution::computeCellReferenceRadiogenicPowersWatts(currentFields, laws);
            if (!powers) {
                return 0.0;
            }
            world::CompensatedSum sum{};
            for (double power : *powers) {
                world::accumulate(sum, power);
            }
            return world::combined(sum);
        };
        const double initialRadiogenicPower = sumRadiogenicPower(initialFields);
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
        };
        auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
        configuration.enableCrustalSurface = true;
        configuration.enableCrustalDeformation = true;
        configuration.crustalSurfaceConfiguration.enableImpactBombardment = false;

        auto evolved =
            crustalTectonics::evolveConvectionAndTectonics(initialFields, initialized->material, interval, laws,
                                                           configuration, {}, nullptr, nullptr, &continentSurface);
        requireSimulationCondition(failures, evolved.has_value(), "Zero-lag coupled tectonics step succeeds");
        if (!evolved) {
            return;
        }

        double syncedNorthernFelsicMass = 0.0;
        double maxAbsConvectiveHeatFlux = 0.0;
        const std::uint32_t columnCount = evolved->fields.grid->totalCellCount;
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            maxAbsConvectiveHeatFlux =
                std::max(maxAbsConvectiveHeatFlux,
                         std::abs(evolved->surfaceState.columns[column].convectiveHeatFluxWattsPerSquareMeter));
            if (evolved->fields.grid->cellDirections[column].coordinateY > 0.45) {
                const std::uint32_t surfaceCell = world::surfaceCellIndex(column, evolved->fields.radialLayerCount);
                for (const auto& entry : world::componentsAt(evolved->fields, surfaceCell)) {
                    if (entry.component == thermodynamics::felsicComponent) {
                        syncedNorthernFelsicMass += entry.kilograms;
                    }
                }
            }
        }
        const double finalRadiogenicPower = sumRadiogenicPower(evolved->fields);
        const double radiogenicRelativeError =
            std::abs(finalRadiogenicPower - initialRadiogenicPower) / std::max(initialRadiogenicPower, 1.0);
        requireSimulationCondition(
            failures,
            syncedNorthernFelsicMass > 1.0e18 && maxAbsConvectiveHeatFlux > 0.0 &&
                evolved->ledger.crustalDeformationSubstepCount == 0U &&
                evolved->ledger.totalSpeciesMassRelativeError < 1.0e-13 && radiogenicRelativeError < 1.0e-12,
            "A P1-1 / A P1-4 / Krok 3: 2D->3D continental sync has zero 1-step lag, convective heat flux is wired "
            "non-zero, legacy coarse deformation is disabled when 2D crust is active, and silicate + radiogenic "
            "inventories are conserved to < 1e-12");
    }

    // 3. Krok 3 Two-Way Cold-Slab Thermal Feedback & Delamination/Ridge 2D->3D Conservation.
    {
        planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
        initializationConfiguration.seed = 41U;
        initializationConfiguration.subdivisionLevel = 1U;
        initializationConfiguration.radialLayerCount = 6U;
        initializationConfiguration.potentialTemperatureKelvin = 1750.0;
        initializationConfiguration.mixingAmplitude = 0.0;
        auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
        requireSimulationCondition(failures, initialized.has_value(), "Two-way mantle feedback sphere initializes");
        if (!initialized) {
            return;
        }
        world::MaterialFields fields = *initialized->matter->fields;
        const std::uint32_t columnCount = fields.grid->totalCellCount;
        const std::uint32_t layerCount = fields.radialLayerCount;
        const std::uint32_t surfaceCellZero = world::surfaceCellIndex(0U, layerCount);
        const std::uint32_t mantleCellZero = world::columnCellIndex(0U, layerCount - 2U, layerCount);
        const std::uint32_t surfaceCellOne = world::surfaceCellIndex(1U, layerCount);
        const std::uint32_t surfaceCellTwo = world::surfaceCellIndex(2U, layerCount);
        const std::uint32_t mantleCellTwo = world::columnCellIndex(2U, layerCount - 2U, layerCount);
        const std::uint32_t surfaceCellThree = world::surfaceCellIndex(3U, layerCount);
        const std::uint32_t mantleCellThree = world::columnCellIndex(3U, layerCount - 2U, layerCount);

        const double seededBasalt = 0.10 * world::cellMassKilograms(fields, surfaceCellZero);
        static_cast<void>(matter::adjustCellComponentMass(fields, surfaceCellZero, thermodynamics::forsteriteComponent,
                                                          -seededBasalt));
        static_cast<void>(
            matter::adjustCellComponentMass(fields, surfaceCellZero, thermodynamics::basaltComponent, seededBasalt));

        const world::MaterialFields beforeFields = fields;
        world::CompensatedSum energyBeforeSum{};
        for (double cellEnergy : beforeFields.internalEnergyJoules) {
            world::accumulate(energyBeforeSum, cellEnergy);
        }
        const double energyBefore = world::combined(energyBeforeSum);
        const double surfaceTwoEnergyBefore = beforeFields.internalEnergyJoules[surfaceCellTwo];
        const double mantleTwoEnergyBefore = beforeFields.internalEnergyJoules[mantleCellTwo];
        const double surfaceThreeEnergyBefore = beforeFields.internalEnergyJoules[surfaceCellThree];
        const double mantleThreeEnergyBefore = beforeFields.internalEnergyJoules[mantleCellThree];

        std::vector<double> divergences(columnCount, 0.0);
        divergences[3U] = 1.0e-14;
        std::vector<crustalSurface::ColumnRecycledCrustMass> recycledRoots{
            crustalSurface::ColumnRecycledCrustMass{
                .mantleColumnIndex = 0U,
                .speciesKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent),
                .massKilograms = 0.25 * seededBasalt,
            },
        };
        std::vector<double> ridgeBasaltMass(columnCount, 0.0);
        ridgeBasaltMass[1U] = 0.05 * world::cellMassKilograms(fields, surfaceCellOne);
        std::vector<double> slabCoolingJoules(columnCount, 0.0);
        slabCoolingJoules[2U] = 0.05 * mantleTwoEnergyBefore;

        auto feedback = crustalTectonics::applyCrustalSurfaceMantleFeedback(fields, laws, divergences, recycledRoots,
                                                                            ridgeBasaltMass, slabCoolingJoules);
        requireSimulationCondition(failures, feedback.has_value() && feedback->fieldsModified,
                                   "Two-way crustal-surface mantle feedback succeeds");
        if (!feedback) {
            return;
        }
        auto familyAudit =
            matter::verifyChemicalFamilyMassConservation("Two-way feedback", beforeFields, fields, laws, 1.0e-13);
        world::CompensatedSum energyAfterSum{};
        for (double cellEnergy : fields.internalEnergyJoules) {
            world::accumulate(energyAfterSum, cellEnergy);
        }
        const double energyAfter = world::combined(energyAfterSum);
        const double energyRelativeError = std::abs(energyAfter - energyBefore) / std::max(energyBefore, 1.0);
        const double columnTwoEnergyBefore = surfaceTwoEnergyBefore + mantleTwoEnergyBefore;
        const double columnTwoEnergyAfter =
            fields.internalEnergyJoules[surfaceCellTwo] + fields.internalEnergyJoules[mantleCellTwo];
        const double columnTwoEnergyError =
            std::abs(columnTwoEnergyAfter - columnTwoEnergyBefore) / std::max(columnTwoEnergyBefore, 1.0);
        const bool isolatedRidgeUntouched = fields.internalEnergyJoules[surfaceCellThree] == surfaceThreeEnergyBefore &&
                                            fields.internalEnergyJoules[mantleCellThree] == mantleThreeEnergyBefore;
        double mantleZeroBasaltAfter = 0.0;
        for (const auto& entry : world::componentsAt(fields, mantleCellZero)) {
            if (entry.component == thermodynamics::basaltComponent) {
                mantleZeroBasaltAfter += entry.kilograms;
            }
        }
        double surfaceOneBasaltAfter = 0.0;
        for (const auto& entry : world::componentsAt(fields, surfaceCellOne)) {
            if (entry.component == thermodynamics::basaltComponent) {
                surfaceOneBasaltAfter += entry.kilograms;
            }
        }
        requireSimulationCondition(
            failures,
            familyAudit.has_value() && energyRelativeError < 1.0e-13 && columnTwoEnergyError < 1.0e-13 &&
                isolatedRidgeUntouched && mantleZeroBasaltAfter > 0.0 && surfaceOneBasaltAfter > 0.0 &&
                fields.internalEnergyJoules[mantleCellTwo] < mantleTwoEnergyBefore &&
                fields.internalEnergyJoules[surfaceCellTwo] > surfaceTwoEnergyBefore &&
                feedback->appliedColdSlabCoolingEnergyJoules > 0.0,
            "Krok 3 + CEB-16: strictly local K-2 <-> K-1 cold-slab thermal exchange conserves per-column (<1e-13) "
            "and global (<1e-13) energy with bit-exact 0.0 J non-local heating on isolated diverging ridge column");

        // CEB-16 non-double-counting check: when column 4 receives BOTH subducted cold-crust mass counter-exchange
        // (carrying local cooling Q_counter) AND cold-slab thermal deficit <= Q_counter, no second slab cooling is
        // extracted; when deficit = 1.5 * Q_counter, only the excess 0.5 * Q_counter is exchanged locally in column 4.
        world::MaterialFields doubleCheckBase = beforeFields;
        const std::uint32_t surfaceCellFour = world::surfaceCellIndex(4U, layerCount);
        const std::uint32_t mantleCellFour = world::columnCellIndex(4U, layerCount - 2U, layerCount);
        doubleCheckBase.internalEnergyJoules[surfaceCellFour] *= 0.45;
        const double subductedMassFour = 0.04 * world::cellMassKilograms(doubleCheckBase, surfaceCellFour);
        const std::vector<crustalSurface::ColumnRecycledCrustMass> subductionEntryFour{
            crustalSurface::ColumnRecycledCrustMass{
                .mantleColumnIndex = 4U,
                .speciesKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent),
                .massKilograms = subductedMassFour,
            },
        };
        const std::vector<crustalSurface::ColumnRecycledCrustMass> emptyRoots{};
        const std::vector<double> zeroRidge(columnCount, 0.0);
        const std::vector<double> zeroDeficit(columnCount, 0.0);
        world::MaterialFields massOnlyFields = doubleCheckBase;
        const auto massOnlyFeedback = crustalTectonics::applyCrustalSurfaceMantleFeedback(
            massOnlyFields, laws, divergences, emptyRoots, zeroRidge, zeroDeficit, subductionEntryFour);
        const double counterExchangeCoolingJoules =
            doubleCheckBase.internalEnergyJoules[mantleCellFour] - massOnlyFields.internalEnergyJoules[mantleCellFour];

        world::MaterialFields coveredDeficitFields = doubleCheckBase;
        std::vector<double> coveredDeficit(columnCount, 0.0);
        coveredDeficit[4U] = 0.5 * std::max(counterExchangeCoolingJoules, 0.0);
        const auto coveredFeedback = crustalTectonics::applyCrustalSurfaceMantleFeedback(
            coveredDeficitFields, laws, divergences, emptyRoots, zeroRidge, coveredDeficit, subductionEntryFour);

        world::MaterialFields excessDeficitFields = doubleCheckBase;
        std::vector<double> excessDeficit(columnCount, 0.0);
        excessDeficit[4U] = 1.5 * std::max(counterExchangeCoolingJoules, 0.0);
        const auto excessFeedback = crustalTectonics::applyCrustalSurfaceMantleFeedback(
            excessDeficitFields, laws, divergences, emptyRoots, zeroRidge, excessDeficit, subductionEntryFour);
        const double columnFourEnergyBefore = doubleCheckBase.internalEnergyJoules[surfaceCellFour] +
                                              doubleCheckBase.internalEnergyJoules[mantleCellFour];
        const double columnFourEnergyAfterExcess = excessDeficitFields.internalEnergyJoules[surfaceCellFour] +
                                                   excessDeficitFields.internalEnergyJoules[mantleCellFour];
        const double columnFourExcessError =
            std::abs(columnFourEnergyAfterExcess - columnFourEnergyBefore) / std::max(columnFourEnergyBefore, 1.0);
        const double expectedTotalExcessApplied = 1.5 * std::max(counterExchangeCoolingJoules, 0.0);
        const double actualAdditionalCoolingInExcess = massOnlyFields.internalEnergyJoules[mantleCellFour] -
                                                       excessDeficitFields.internalEnergyJoules[mantleCellFour];
        const double expectedAdditionalCooling = 0.5 * std::max(counterExchangeCoolingJoules, 0.0);
        const bool ridgeUntouchedInExcess = excessDeficitFields.internalEnergyJoules[surfaceCellThree] ==
                                                doubleCheckBase.internalEnergyJoules[surfaceCellThree] &&
                                            excessDeficitFields.internalEnergyJoules[mantleCellThree] ==
                                                doubleCheckBase.internalEnergyJoules[mantleCellThree];
        requireSimulationCondition(
            failures,
            massOnlyFeedback.has_value() && coveredFeedback.has_value() && excessFeedback.has_value() &&
                counterExchangeCoolingJoules > 0.0 &&
                std::abs(coveredFeedback->appliedColdSlabCoolingEnergyJoules - counterExchangeCoolingJoules) <=
                    1.0e-12 * counterExchangeCoolingJoules &&
                coveredDeficitFields.internalEnergyJoules[mantleCellFour] ==
                    massOnlyFields.internalEnergyJoules[mantleCellFour] &&
                std::abs(excessFeedback->appliedColdSlabCoolingEnergyJoules - expectedTotalExcessApplied) <=
                    1.0e-12 * expectedTotalExcessApplied &&
                std::abs(actualAdditionalCoolingInExcess - expectedAdditionalCooling) <=
                    1.0e-12 * expectedAdditionalCooling &&
                columnFourExcessError < 1.0e-13 && ridgeUntouchedInExcess,
            "CEB-16 non-double-counting: cold-slab thermal deficit already delivered by local subduction "
            "counter-exchange applies 0.0 J extra cooling, while excess deficit transfers strictly locally in K-2 <-> "
            "K-1 (<1e-13 column energy conservation, 0.0 J ridge teleportation)");
    }

    // 4. Phase 4G-6g: 2D->3D Eclogite Delamination Materialization & Conservation Contract.
    //    Start with ONLY parent basalt + forsterite in 3D K-1 (0 kg eclogite), form dense eclogite in 2D petrology,
    //    delaminate it, and verify ~100% transfers into 3D K-2 with < 1e-13 mass, energy, and radiogenic conservation.
    {
        planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
        initializationConfiguration.seed = 43U;
        initializationConfiguration.subdivisionLevel = 1U;
        initializationConfiguration.radialLayerCount = 6U;
        initializationConfiguration.potentialTemperatureKelvin = 1650.0;
        initializationConfiguration.mixingAmplitude = 0.0;
        auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
        requireSimulationCondition(failures, initialized.has_value(),
                                   "Eclogite delamination materialization sphere initializes");
        if (!initialized) {
            return;
        }
        world::MaterialFields fields = *initialized->matter->fields;
        const std::uint32_t columnCount = fields.grid->totalCellCount;
        const std::uint32_t layerCount = fields.radialLayerCount;
        const std::uint32_t surfaceCellZero = world::surfaceCellIndex(0U, layerCount);
        const std::uint32_t mantleCellZero = world::columnCellIndex(0U, layerCount - 2U, layerCount);

        const double seededBasaltMass = 0.25 * world::cellMassKilograms(fields, surfaceCellZero);
        static_cast<void>(matter::adjustCellComponentMass(fields, surfaceCellZero, thermodynamics::forsteriteComponent,
                                                          -seededBasaltMass));
        static_cast<void>(matter::adjustCellComponentMass(fields, surfaceCellZero, thermodynamics::basaltComponent,
                                                          seededBasaltMass));

        const std::uint32_t surfaceLevel =
            crustalSurface::computeCrustalSurfaceSubdivisionLevel(fields.grid->subdivisionLevel);
        const auto surfaceHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(surfaceLevel);
        const auto mapping =
            sphericalMultigrid::acquireMantleToSurfaceGridMapping(fields.grid->subdivisionLevel, surfaceLevel);
        requireSimulationCondition(failures, surfaceHierarchy && mapping && !surfaceHierarchy->gridsByLevel.empty(),
                                   "Eclogite delamination test acquires L=1 -> L=3 surface grid and mapping");
        if (!surfaceHierarchy || !mapping || surfaceHierarchy->gridsByLevel.empty()) {
            return;
        }
        const auto& surfaceGrid = *surfaceHierarchy->gridsByLevel.back();
        const std::vector<double> coldSkinTemperatures(columnCount, 300.0);
        auto initializedSurface =
            crustalSurface::initializeCrustalSurface(fields, initialized->material, laws, coldSkinTemperatures);
        requireSimulationCondition(failures, initializedSurface.has_value(),
                                   "Eclogite delamination test initializes 2D surface state");
        if (!initializedSurface) {
            return;
        }

        crustalSurface::CrustalSurfaceState surfaceState = std::move(*initializedSurface);
        const std::uint32_t surfaceCellCount = surfaceGrid.totalCellCount;
        const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
        const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);
        const auto eclogiteKey = static_cast<std::uint8_t>(thermodynamics::eclogiteComponent);
        surfaceState.surfaceSkinTemperatureKelvin.assign(surfaceCellCount, 300.0F);
        for (std::uint32_t cellIndex = 0U; cellIndex < surfaceCellCount; ++cellIndex) {
            if (mapping->parentMantleColumnBySurfaceCell[cellIndex] == 0U) {
                // Orogenic crustal root placing lower-crust midpoint (~82.5 km, 2.27 GPa @ 1,096 K) physically inside
                // the Ito & Kennedy (1971) plagioclase-out eclogite stability field (1.85 GPa @ 1,000 K, 2.0 MPa/K).
                surfaceState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cellIndex] = 45000.0F;
                surfaceState.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][cellIndex] = felsicKey;
                surfaceState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cellIndex] = 75000.0F;
                surfaceState.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cellIndex] = basaltKey;
            }
        }

        const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
        const std::vector<double> gravity(surfaceCellCount, 9.81);
        const std::vector<double> lithosphere(surfaceCellCount, 140000.0);
        const std::vector<double> asthenosphereViscosity(surfaceCellCount, 1.0e19);
        const std::vector<double> upperMantleTemperature(surfaceCellCount, 1650.0);
        const std::vector<double> upperMantleDensity(surfaceCellCount, 3300.0);
        const std::vector<double> zeroDynamicTopography(surfaceCellCount, 0.0);
        const crustalSurface::StratigraphyEvolutionInputs petrologyInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = upperMantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = upperMantleDensity,
            .dynamicTopographyMeters = zeroDynamicTopography,
        };
        const auto petrologySummary = crustalSurface::applyStratigraphicMetamorphismAndAnatexis(
            surfaceGrid, lookup, petrologyInputs, 8.0e6 * chronology::secondsPerJulianYear, surfaceState, nullptr,
            mapping.get());

        double requestedEclogiteMass = 0.0;
        for (const auto& entry : petrologySummary.columnRecycledRootMasses) {
            if (entry.mantleColumnIndex == 0U && entry.speciesKey == eclogiteKey) {
                requestedEclogiteMass += entry.massKilograms;
            }
        }

        auto sumRadiogenicPower = [&](const world::MaterialFields& currentFields) {
            auto powers = thermalEvolution::computeCellReferenceRadiogenicPowersWatts(currentFields, laws);
            if (!powers) {
                return 0.0;
            }
            world::CompensatedSum sum{};
            for (double power : *powers) {
                world::accumulate(sum, power);
            }
            return world::combined(sum);
        };
        const world::MaterialFields beforeFields = fields;
        world::CompensatedSum energyBeforeSum{};
        for (double cellEnergy : beforeFields.internalEnergyJoules) {
            world::accumulate(energyBeforeSum, cellEnergy);
        }
        const double energyBefore = world::combined(energyBeforeSum);
        const double radiogenicBefore = sumRadiogenicPower(beforeFields);

        const std::vector<double> zeroDivergences(columnCount, 0.0);
        const std::vector<double> zeroRidgeBasalt(columnCount, 0.0);
        const std::vector<double> zeroSlabCooling(columnCount, 0.0);
        auto feedback = crustalTectonics::applyCrustalSurfaceMantleFeedback(
            fields, laws, zeroDivergences, petrologySummary.columnRecycledRootMasses, zeroRidgeBasalt, zeroSlabCooling);
        requireSimulationCondition(failures, feedback.has_value() && feedback->fieldsModified,
                                   "2D->3D eclogite delamination materialization feedback succeeds");
        if (!feedback) {
            return;
        }

        double mantleZeroEclogiteAfter = 0.0;
        for (const auto& entry : world::componentsAt(fields, mantleCellZero)) {
            if (entry.component == thermodynamics::eclogiteComponent) {
                mantleZeroEclogiteAfter += entry.kilograms;
            }
        }
        auto familyAudit = matter::verifyChemicalFamilyMassConservation("Eclogite delamination materialization",
                                                                        beforeFields, fields, laws, 1.0e-13);
        world::CompensatedSum energyAfterSum{};
        for (double cellEnergy : fields.internalEnergyJoules) {
            world::accumulate(energyAfterSum, cellEnergy);
        }
        const double energyAfter = world::combined(energyAfterSum);
        const double energyRelativeError = std::abs(energyAfter - energyBefore) / std::max(energyBefore, 1.0);
        const double radiogenicAfter = sumRadiogenicPower(fields);
        const double radiogenicRelativeError =
            std::abs(radiogenicAfter - radiogenicBefore) / std::max(radiogenicBefore, 1.0);

        requireSimulationCondition(
            failures,
            requestedEclogiteMass > 1.0e17 && feedback->recycledRootMassRequestedKilograms >= requestedEclogiteMass &&
                feedback->recycledRootMassReturnedKilograms >= 0.999 * feedback->recycledRootMassRequestedKilograms &&
                feedback->recycledRootMassResidualKilograms <= 1.0e-3 * feedback->recycledRootMassRequestedKilograms &&
                mantleZeroEclogiteAfter >= 0.999 * requestedEclogiteMass && familyAudit.has_value() &&
                energyRelativeError < 1.0e-13 && radiogenicRelativeError < 1.0e-13,
            "Phase 4G-6g: 2D-formed eclogite delaminating above 0-eclogite 3D K-1 materializes conservatively from "
            "parent basalt/forsterite and transfers ~100% into 3D K-2 with <1e-13 mass, energy, and radiogenic error");
    }
}

void checkMeltConservationAndEclogiteRestiteReturn(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 1U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 1950.0;
    initializationConfiguration.mixingAmplitude = 0.0;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "F01+CEB-18 planet initializes");
    if (!initialized) {
        return;
    }

    const auto laws = thermodynamics::defaultComponentLaws();
    const auto* basaltEquation = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::basaltComponent);
    const auto* felsicEquation = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::felsicComponent);
    const auto* sulfurEquation = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::sulfurComponent);
    requireSimulationCondition(failures,
                               basaltEquation != nullptr && felsicEquation != nullptr && sulfurEquation != nullptr,
                               "F01+CEB-18 default EOS laws include basalt, felsic, and sulfur");
    if (basaltEquation == nullptr || felsicEquation == nullptr || sulfurEquation == nullptr) {
        return;
    }

    const auto componentMassInCell = [](const world::MaterialFields& currentFields, std::uint32_t cellIndex,
                                        std::uint32_t componentKey) noexcept {
        double massKilograms = 0.0;
        for (const auto& entry : world::componentsAt(currentFields, cellIndex)) {
            if (entry.component == componentKey) {
                massKilograms += entry.kilograms;
            }
        }
        return massKilograms;
    };

    const world::MaterialFields baseFields = *initialized->matter->fields;
    const std::uint32_t layerCount = baseFields.radialLayerCount;
    const std::uint32_t surfaceCell = world::surfaceCellIndex(0U, layerCount);
    const std::uint32_t sourceCell = world::columnCellIndex(0U, layerCount - 2U, layerCount);
    const auto configuration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();

    crustalTectonics::TectonicColumnDiagnostics diagnostics{};
    diagnostics.horizontalDivergencePerSecond = 2.0e-14;
    diagnostics.shearStrainRatePerSecond = 1.0e-14;
    diagnostics.deviatoricStressPascals = 2.0e8;
    diagnostics.yieldStressPascals = 1.0e8;

    const crustalTectonics::BuoyantMeltColumnContext baseContext{
        .columnIndex = 0U,
        .surfaceCellIndex = surfaceCell,
        .primarySourceCellIndex = sourceCell,
        .radialUpwellingSpeedMetersPerSecond = 2.0e-9,
        .sourceViscosityPascalSeconds = 1.0e19,
        .drivingStressPascals = 2.0e8,
        .conductiveCrustThicknessMeters = 8000.0,
        .surfaceSolidFraction = 1.0,
        .peakLithosphericStrengthPascals = 1.0e8,
        .cohesionPascals = 1.0e7,
        .accumulatedPlasticStrain = 0.25,
        .totalPlanetMassKilograms = initialized->totalMassKilograms,
        .durationSeconds = 5.0e5 * chronology::secondsPerJulianYear,
    };

    // Part A (F01): Wet/volatile-bearing basalt extraction (basalt + sulfur + water in K-2 at shallow 0.4 GPa so
    // basalt ascends directly without eclogite restite): 2D emergingFluidVolumeCubicMeters MUST conserve exact
    // cold-reference refractory rock mass without volatile/water/3D-hot-volume inflation.
    {
        world::MaterialFields wetFields = baseFields;
        wetFields.internalEnergyJoules[surfaceCell] *= 0.40;
        const double sourceTotalMass = world::cellMassKilograms(wetFields, sourceCell);
        for (const auto& entry : world::componentsAt(baseFields, sourceCell)) {
            static_cast<void>(
                matter::adjustCellComponentMass(wetFields, sourceCell, entry.component, -entry.kilograms));
        }
        static_cast<void>(matter::adjustCellComponentMass(wetFields, sourceCell, thermodynamics::basaltComponent,
                                                          0.90 * sourceTotalMass));
        static_cast<void>(matter::adjustCellComponentMass(wetFields, sourceCell, thermodynamics::sulfurComponent,
                                                          0.06 * sourceTotalMass));
        static_cast<void>(matter::adjustCellComponentMass(wetFields, sourceCell, thermodynamics::waterComponent,
                                                          0.04 * sourceTotalMass));
        wetFields.internalEnergyJoules[sourceCell] = 1.20 * baseFields.internalEnergyJoules[sourceCell];

        auto wetStates = thermodynamics::recoverMaterialStates(wetFields, laws);
        requireSimulationCondition(failures, wetStates.has_value(), "F01 wet/volatile column states recover");
        if (wetStates) {
            (*wetStates)[sourceCell].pressurePascals = 0.4e9; // Below 0.90 GPa basalt differentiation floor.
            auto wetContext = baseContext;
            wetContext.forcedSubstepCount = 1U;
            const double initialSurfaceBasalt =
                componentMassInCell(wetFields, surfaceCell, thermodynamics::basaltComponent);
            const double initialSurfaceSulfur =
                componentMassInCell(wetFields, surfaceCell, thermodynamics::sulfurComponent);
            const double initialSurfaceWater =
                componentMassInCell(wetFields, surfaceCell, thermodynamics::waterComponent);
            const world::MaterialFields beforeWet = wetFields;
            const double energyBefore =
                beforeWet.internalEnergyJoules[sourceCell] + beforeWet.internalEnergyJoules[surfaceCell];

            const auto wetOutcome = crustalTectonics::advanceBuoyantMeltColumn(wetFields, *wetStates, laws, diagnostics,
                                                                               wetContext, configuration);
            const auto familyAudit =
                matter::verifyChemicalFamilyMassConservation("F01 wet extraction", beforeWet, wetFields, laws, 1.0e-13);
            const double energyAfter =
                wetFields.internalEnergyJoules[sourceCell] + wetFields.internalEnergyJoules[surfaceCell];
            const double energyError = std::abs(energyAfter - energyBefore) / std::max(energyBefore, 1.0);
            const double refractoryMassFromRecord = wetOutcome.surfaceFluidSource.emergingFluidVolumeCubicMeters *
                                                    wetOutcome.surfaceFluidSource.fluidDensityKilogramsPerCubicMeter;
            const double volatileMassFromRecord = wetOutcome.surfaceFluidSource.exsolvedVolatileVolumeCubicMeters *
                                                  sulfurEquation->referenceDensityKilogramsPerCubicMeter;
            const double waterDepositedMass = std::max(
                0.0, componentMassInCell(wetFields, surfaceCell, thermodynamics::waterComponent) - initialSurfaceWater);
            const double totalAccountedEruptedMass =
                refractoryMassFromRecord + volatileMassFromRecord + waterDepositedMass;
            const double eruptedMassError = std::abs(totalAccountedEruptedMass - wetOutcome.eruptedMassKilograms) /
                                            std::max(wetOutcome.eruptedMassKilograms, 1.0);
            const double expectedRefractoryVolume =
                refractoryMassFromRecord / basaltEquation->referenceDensityKilogramsPerCubicMeter;
            const double refractoryVolumeError =
                std::abs(wetOutcome.surfaceFluidSource.emergingFluidVolumeCubicMeters - expectedRefractoryVolume) /
                std::max(expectedRefractoryVolume, 1.0);
            const double surfaceSulfurGain =
                componentMassInCell(wetFields, surfaceCell, thermodynamics::sulfurComponent) - initialSurfaceSulfur;
            const double surfaceBasaltGain =
                componentMassInCell(wetFields, surfaceCell, thermodynamics::basaltComponent) - initialSurfaceBasalt;

            requireSimulationCondition(
                failures,
                wetOutcome.massTransferred && familyAudit.has_value() && energyError < 1.0e-13 &&
                    eruptedMassError < 1.0e-12 && refractoryVolumeError < 1.0e-12 && surfaceBasaltGain > 0.0 &&
                    surfaceSulfurGain > 0.0 && waterDepositedMass > 0.0 &&
                    wetOutcome.surfaceFluidSource.emergingFluidVolumeCubicMeters ==
                        wetOutcome.eruptedRefractoryVolumeCubicMeters &&
                    wetOutcome.surfaceFluidSource.extractedThreeDimensionalVolumeCubicMeters ==
                        wetOutcome.eruptedVolumeCubicMeters &&
                    wetOutcome.surfaceFluidSource.emergingFluidVolumeCubicMeters < wetOutcome.eruptedVolumeCubicMeters,
                "F01: wet/volatile basalt+sulfur+water extraction separates cold-reference 2D refractory rock volume "
                "from 3D hot/volatile/hydrous extraction volume with <1e-12 mass & <1e-13 energy conservation");
        }
    }

    // Part A2 (F01 pure-volatile control): Solid basalt + molten sulfur yields exsolvedVolatileVolume > 0 and exact
    // 0.0 emergingFluidVolumeCubicMeters (zero phantom refractory rock).
    {
        world::MaterialFields volatileOnlyFields = baseFields;
        volatileOnlyFields.internalEnergyJoules[surfaceCell] *= 0.35;
        const double sourceTotalMass = world::cellMassKilograms(volatileOnlyFields, sourceCell);
        for (const auto& entry : world::componentsAt(baseFields, sourceCell)) {
            static_cast<void>(
                matter::adjustCellComponentMass(volatileOnlyFields, sourceCell, entry.component, -entry.kilograms));
        }
        static_cast<void>(matter::adjustCellComponentMass(volatileOnlyFields, sourceCell,
                                                          thermodynamics::basaltComponent, 0.90 * sourceTotalMass));
        static_cast<void>(matter::adjustCellComponentMass(volatileOnlyFields, sourceCell,
                                                          thermodynamics::sulfurComponent, 0.10 * sourceTotalMass));
        // Set exact internal energy corresponding to ~850 K including sulfur fusion latent heat (strictly below
        // basalt solidus ~1320 K, 100% liquid sulfur above 410 K).
        volatileOnlyFields.internalEnergyJoules[sourceCell] =
            sourceTotalMass * ((0.90 * basaltEquation->specificHeatCapacityJoulesPerKilogramKelvin +
                                0.10 * sulfurEquation->specificHeatCapacityJoulesPerKilogramKelvin) *
                                   850.0 +
                               0.10 * sulfurEquation->latentHeatOfFusionJoulesPerKilogram);
        auto volatileStates = thermodynamics::recoverMaterialStates(volatileOnlyFields, laws);
        requireSimulationCondition(failures, volatileStates.has_value(), "F01 pure-volatile states recover");
        if (volatileStates) {
            (*volatileStates)[sourceCell].pressurePascals = 0.2e9;
            auto volatileContext = baseContext;
            volatileContext.peakLithosphericStrengthPascals = 5.0e6;
            volatileContext.cohesionPascals = 2.0e6;
            volatileContext.forcedSubstepCount = 1U;
            const auto volatileOutcome = crustalTectonics::advanceBuoyantMeltColumn(
                volatileOnlyFields, *volatileStates, laws, diagnostics, volatileContext, configuration);
            requireSimulationCondition(
                failures,
                volatileOutcome.massTransferred && volatileOutcome.eruptedVolumeCubicMeters > 0.0 &&
                    volatileOutcome.surfaceFluidSource.exsolvedVolatileVolumeCubicMeters > 0.0 &&
                    volatileOutcome.surfaceFluidSource.emergingFluidVolumeCubicMeters == 0.0 &&
                    volatileOutcome.eruptedRefractoryVolumeCubicMeters == 0.0,
                "F01 pure-volatile extraction produces exsolved volatile volume with exact 0.0 refractory rock volume");
        }
    }

    // Part B (CEB-18): Deep basalt partial melting at P = 2.0 GPa (inside [0.90, 4.5] GPa garnet/eclogite metabasalt
    // window, Rapp & Watson 1995): 30% felsic ascends to K-1 + 2D source record while complementary 70% dense eclogite
    // restite returns conservatively to K-2 instead of vanishing.
    {
        world::MaterialFields deepFields = baseFields;
        deepFields.internalEnergyJoules[surfaceCell] *= 0.40;
        const double sourceTotalMass = world::cellMassKilograms(deepFields, sourceCell);
        for (const auto& entry : world::componentsAt(baseFields, sourceCell)) {
            static_cast<void>(
                matter::adjustCellComponentMass(deepFields, sourceCell, entry.component, -entry.kilograms));
        }
        static_cast<void>(
            matter::adjustCellComponentMass(deepFields, sourceCell, thermodynamics::basaltComponent, sourceTotalMass));
        deepFields.internalEnergyJoules[sourceCell] = 1.25 * baseFields.internalEnergyJoules[sourceCell];
        // Clear any pre-existing felsic or eclogite in surface/source for exact delta accounting.
        const double initialSurfaceFelsic =
            componentMassInCell(deepFields, surfaceCell, thermodynamics::felsicComponent);
        if (initialSurfaceFelsic > 0.0) {
            static_cast<void>(matter::adjustCellComponentMass(deepFields, surfaceCell, thermodynamics::felsicComponent,
                                                              -initialSurfaceFelsic));
            static_cast<void>(matter::adjustCellComponentMass(
                deepFields, surfaceCell, thermodynamics::forsteriteComponent, initialSurfaceFelsic));
        }

        auto deepStates = thermodynamics::recoverMaterialStates(deepFields, laws);
        requireSimulationCondition(failures, deepStates.has_value(), "CEB-18 deep basalt states recover");
        if (deepStates) {
            (*deepStates)[sourceCell].pressurePascals = 2.0e9; // Inside [0.90, 4.5] GPa Rapp & Watson window.
            auto deepContext = baseContext;
            deepContext.forcedSubstepCount = 1U;
            const world::MaterialFields beforeDeep = deepFields;
            const double energyBefore =
                beforeDeep.internalEnergyJoules[sourceCell] + beforeDeep.internalEnergyJoules[surfaceCell];
            const double sourceEclogiteBefore =
                componentMassInCell(beforeDeep, sourceCell, thermodynamics::eclogiteComponent);

            const auto deepOutcome = crustalTectonics::advanceBuoyantMeltColumn(
                deepFields, *deepStates, laws, diagnostics, deepContext, configuration);
            const auto familyAudit = matter::verifyChemicalFamilyMassConservation("CEB-18 eclogite restite", beforeDeep,
                                                                                  deepFields, laws, 1.0e-13);
            const double energyAfter =
                deepFields.internalEnergyJoules[sourceCell] + deepFields.internalEnergyJoules[surfaceCell];
            const double energyError = std::abs(energyAfter - energyBefore) / std::max(energyBefore, 1.0);
            const double sourceEclogiteGain =
                componentMassInCell(deepFields, sourceCell, thermodynamics::eclogiteComponent) - sourceEclogiteBefore;
            const double surfaceFelsicGain =
                componentMassInCell(deepFields, surfaceCell, thermodynamics::felsicComponent);
            const double expectedRestiteRatio = (1.0 - basaltEquation->partialMeltDifferentiationFraction) /
                                                basaltEquation->partialMeltDifferentiationFraction;
            const double restiteRatioError = std::abs(deepOutcome.returnedRestiteMassKilograms -
                                                      expectedRestiteRatio * deepOutcome.eruptedMassKilograms) /
                                             std::max(deepOutcome.returnedRestiteMassKilograms, 1.0);
            const double eclogiteBookkeepingError =
                std::abs(sourceEclogiteGain - deepOutcome.returnedRestiteMassKilograms) /
                std::max(deepOutcome.returnedRestiteMassKilograms, 1.0);
            const double expectedFelsicVolume =
                deepOutcome.eruptedMassKilograms / felsicEquation->referenceDensityKilogramsPerCubicMeter;
            const double felsicVolumeError =
                std::abs(deepOutcome.surfaceFluidSource.emergingFluidVolumeCubicMeters - expectedFelsicVolume) /
                std::max(expectedFelsicVolume, 1.0);

            requireSimulationCondition(
                failures,
                deepOutcome.massTransferred && familyAudit.has_value() && energyError < 1.0e-13 &&
                    deepOutcome.returnedRestiteMassKilograms > 0.0 && sourceEclogiteGain > 0.0 &&
                    surfaceFelsicGain > 0.0 && restiteRatioError < 1.0e-12 && eclogiteBookkeepingError < 1.0e-12 &&
                    felsicVolumeError < 1.0e-12 &&
                    deepOutcome.surfaceFluidSource.dominantFluidComponent == thermodynamics::felsicComponent,
                "CEB-18: deep basalt partial melt at 2.0 GPa ascends 30% felsic to K-1/2D and conservatively returns "
                "complementary 70% dense eclogite restite to K-2 (<1e-12 split, <1e-13 family mass & energy)");
        }
    }
}

} // namespace

void runCrustalTectonicsPhysicsAuditCoreTests(int& failures) {
    checkMultiProductThreeDimensionalPetrologyAccumulation(failures);
    checkVolumeWeightedSubstepRemainingCoolingDuration(failures);
    checkSeparateCoarseAndCrustalReliefDiagnostics(failures);
    checkPhase4g6b2PetrologySyncAndTwoWayMantleFeedback(failures);
    checkMeltConservationAndEclogiteRestiteReturn(failures);
}

void runCrustalTectonicsSeed42L5L7VolumeConservationTest(core::WorkQueue& workQueue, int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 5U;
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.mixingAmplitude = 0.05;
    auto initialized = planetInitialization::initializePlanet(initializationConfiguration, {}, &workQueue);
    requireSimulationCondition(failures, initialized.has_value(), "Fix #1 Seed 42 L=5 planet initializes");
    if (!initialized) {
        return;
    }

    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(7U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(5U, 7U);
    requireSimulationCondition(failures, hierarchy && mapping && !hierarchy->gridsByLevel.empty(),
                               "Fix #1 Seed 42 acquires L=5 -> L=7 hierarchy");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const auto laws = thermodynamics::defaultComponentLaws();

    world::MaterialFields fields = *initialized->matter->fields;
    std::vector<thermodynamics::ThermodynamicState> states = initialized->material;
    auto deepClock = time::deepTimeBoundary(0U, 4568U).value();

    crustalTectonics::PlanetaryMorphologyMemory morphology{};
    bool hasMorphology = false;
    crustalSurface::CrustalSurfaceState crustalSurfaceState{};
    bool hasCrustalSurface = false;

    for (std::uint32_t step = 0U; step < 2U; ++step) {
        const auto prepared = time::prepareDeepTimeSample(deepClock).value();
        auto thermal = thermalEvolution::evolveThermalState(fields, states, prepared.physical, {}, &workQueue);
        requireSimulationCondition(failures, thermal.has_value(), "Fix #1 Seed 42 L5 thermal step succeeds");
        if (!thermal) {
            return;
        }
        auto radial =
            radialMechanics::evolveRadialMechanics(thermal->fields, thermal->states, prepared.physical, {}, &workQueue);
        requireSimulationCondition(failures, radial.has_value(), "Fix #1 Seed 42 L5 radial step succeeds");
        if (!radial) {
            return;
        }

        world::MaterialFields probeFields = radial->fields;
        const double stepSeconds = prepared.physical.durationSeconds.toDouble();
        auto reaction =
            crustalTectonics::applyPetrologicReactions(probeFields, radial->states, laws, stepSeconds, &workQueue);
        requireSimulationCondition(failures, reaction.has_value(), "Fix #1 Seed 42 L5 petrologic reaction succeeds");
        if (!reaction) {
            return;
        }

        const std::vector<double> baselineSkins(mapping->mantleColumnCount, 300.0);
        auto surfaceBefore =
            hasCrustalSurface
                ? std::expected<crustalSurface::CrustalSurfaceState, std::string>(crustalSurfaceState)
                : crustalSurface::initializeCrustalSurface(radial->fields, radial->states, laws, baselineSkins);
        requireSimulationCondition(failures, surfaceBefore.has_value(), "Fix #1 Seed 42 L7 surface ready");
        if (!surfaceBefore) {
            return;
        }
        crustalSurface::CrustalSurfaceState surfaceAfter = *surfaceBefore;
        crustalSurface::StratigraphyEvolutionInputs depositInputs{};
        depositInputs.columnDifferentiatedCrustIncrements = reaction->columnDifferentiatedCrustIncrements;
        const auto depositSummary =
            crustalSurface::depositNewlyDifferentiatedColumnCrust(surfaceGrid, *mapping, depositInputs, surfaceAfter);

        const double radiusSquared = surfaceAfter.planetRadiusMeters * surfaceAfter.planetRadiusMeters;
        std::map<std::uint32_t, double> requestedByColumn;
        std::map<std::uint8_t, double> requestedBySpecies;
        for (const auto& entry : reaction->columnDifferentiatedCrustIncrements) {
            requestedByColumn[entry.mantleColumnIndex] += entry.productVolumeCubicMeters;
            requestedBySpecies[entry.productSpeciesKey] += entry.productVolumeCubicMeters;
        }

        world::CompensatedSum totalRequested{};
        world::CompensatedSum totalDepositedPostFloat{};
        double column2196Requested = 0.0;
        double column7076Requested = 0.0;

        for (const auto& [columnIndex, requestedVolume] : requestedByColumn) {
            if (!(requestedVolume > 0.0)) {
                continue;
            }
            world::accumulate(totalRequested, requestedVolume);
            if (columnIndex == 2196U) {
                column2196Requested = requestedVolume;
            }
            if (columnIndex == 7076U) {
                column7076Requested = requestedVolume;
            }
        }
        // Sum global post-float deposited volume across all L_surface cells (C0 barycentric hat deposition smoothly
        // shares volume across adjacent L_mantle column borders without coarse hexagonal jumps while conserving exact
        // per-source pre-float and global post-float volume).
        for (std::uint32_t surfaceCell = 0U; surfaceCell < surfaceGrid.totalCellCount; ++surfaceCell) {
            const double area = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[surfaceCell];
            const double deltaLower =
                static_cast<double>(
                    surfaceAfter.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][surfaceCell]) -
                static_cast<double>(
                    surfaceBefore->layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][surfaceCell]);
            const double deltaUpper =
                static_cast<double>(
                    surfaceAfter.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][surfaceCell]) -
                static_cast<double>(
                    surfaceBefore->layerThicknessMeters[crustalSurface::upperCrustLayerIndex][surfaceCell]);
            world::accumulate(totalDepositedPostFloat, (deltaLower + deltaUpper) * area);
        }

        const double requestedGlobal = world::combined(totalRequested);
        const double depositedGlobal = world::combined(totalDepositedPostFloat);
        const double signedGlobalError =
            requestedGlobal > 0.0 ? ((depositedGlobal - requestedGlobal) / requestedGlobal) : 0.0;
        const double preFloatGlobalError =
            requestedGlobal > 0.0
                ? (std::abs(depositSummary.depositedVolumeBeforeFloatStorageCubicMeters - requestedGlobal) /
                   requestedGlobal)
                : 0.0;

        if (currentTest.verbose) {
            std::printf("[Fix #1 Seed 42 L5/L7 %u-%u Myr] requested=%.5e m^3 deposited=%.5e m^3 "
                        "preFloatError=%.3e maxSourcePreFloat=%.3e signed=%.6f%% "
                        "column2196(requested=%.3e) column7076(requested=%.3e) speciesCount=%zu\n",
                        step, step + 1U, requestedGlobal, depositedGlobal, preFloatGlobalError,
                        depositSummary.maximumSourceRelativeErrorBeforeFloat, signedGlobalError * 100.0,
                        column2196Requested, column7076Requested, requestedBySpecies.size());
        }
        requireSimulationCondition(
            failures,
            requestedGlobal > 0.0 && preFloatGlobalError < 1.0e-12 &&
                depositSummary.maximumSourceRelativeErrorBeforeFloat < 1.0e-12 && std::abs(signedGlobalError) < 1.0e-6,
            "Fix #1: Seed 42 L=5/L=7 C0 barycentric differentiated crust remapping achieves <1e-12 per-source & "
            "global pre-float and <1e-4% post-float volume conservation");

        if (step == 0U) {
            auto tectonicsConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
            tectonicsConfiguration.enableCrustalSurface = true;
            auto tectonics = crustalTectonics::evolveConvectionAndTectonics(
                radial->fields, radial->states, prepared.physical, laws, tectonicsConfiguration, {}, &workQueue,
                hasMorphology ? &morphology : nullptr, hasCrustalSurface ? &crustalSurfaceState : nullptr);
            requireSimulationCondition(failures, tectonics.has_value(), "Fix #1 Seed 42 L5 tectonics step 1 succeeds");
            if (!tectonics) {
                return;
            }
            morphology = std::move(tectonics->morphologyMemory);
            hasMorphology = true;
            crustalSurfaceState = std::move(tectonics->crustalSurface);
            hasCrustalSurface = true;
            auto surfaceFlow = surfaceFlow::evolvePlanetSurfaceFlow(tectonics->fields, tectonics->states,
                                                                    prepared.physical, {}, &workQueue);
            requireSimulationCondition(failures, surfaceFlow.has_value(), "Fix #1 Seed 42 L5 surfaceFlow succeeds");
            if (!surfaceFlow) {
                return;
            }
            fields = std::move(surfaceFlow->fields);
            states = std::move(surfaceFlow->states);
            deepClock = prepared.after;
        }
    }
}

} // namespace derivean::simulation::test
