#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-tectonics/fn/AdvanceBuoyantMeltColumn.hpp"
#include "crustal-tectonics/fn/ApplyPetrologicReactions.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "surface-flow/fn/EvolvePlanetSurfaceFlow.hpp"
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

    constexpr std::uint32_t secondaryMaficProductKey = 8U;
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

    const double longDurationSeconds = 1.0e6 * chronology::secondsPerJulianYear;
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

    crustalTectonics::BuoyantMeltColumnContext singleSubstepContext = multiSubstepContext;
    singleSubstepContext.durationSeconds = 3600.0;
    world::MaterialFields singleFields = baseFields;
    const auto singleOutcome = crustalTectonics::advanceBuoyantMeltColumn(singleFields, *states, laws, diagnostics,
                                                                          singleSubstepContext, configuration);
    requireSimulationCondition(
        failures,
        singleOutcome.massTransferred && singleOutcome.remainingCoolingDurationSeconds == 0.0 &&
            singleOutcome.surfaceFluidSource.remainingCoolingDurationSeconds.has_value() &&
            *singleOutcome.surfaceFluidSource.remainingCoolingDurationSeconds == 0.0,
        "Fix #2: single-substep eruption ending at step boundary preserves exact 0.0 remainingCoolingDurationSeconds");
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

} // namespace

void runCrustalTectonicsPhysicsAuditCoreTests(int& failures) {
    checkMultiProductThreeDimensionalPetrologyAccumulation(failures);
    checkVolumeWeightedSubstepRemainingCoolingDuration(failures);
    checkSeparateCoarseAndCrustalReliefDiagnostics(failures);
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
        world::CompensatedSum totalAbsolutePostFloatError{};
        double maximumColumnPostFloatError = 0.0;
        double column2196Error = 0.0;
        double column7076Error = 0.0;
        double column2196Requested = 0.0;
        double column7076Requested = 0.0;

        for (const auto& [columnIndex, requestedVolume] : requestedByColumn) {
            if (!(requestedVolume > 0.0)) {
                continue;
            }
            const std::uint32_t begin = mapping->surfaceChildrenOffsetsByMantleColumn[columnIndex];
            const std::uint32_t end = mapping->surfaceChildrenOffsetsByMantleColumn[columnIndex + 1U];
            world::CompensatedSum columnDeposited{};
            for (std::uint32_t slot = begin; slot < end; ++slot) {
                const std::uint32_t child = mapping->surfaceChildrenByMantleColumn[slot];
                const double area = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[child];
                const double deltaLower =
                    static_cast<double>(
                        surfaceAfter.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][child]) -
                    static_cast<double>(
                        surfaceBefore->layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][child]);
                const double deltaUpper =
                    static_cast<double>(
                        surfaceAfter.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][child]) -
                    static_cast<double>(
                        surfaceBefore->layerThicknessMeters[crustalSurface::upperCrustLayerIndex][child]);
                world::accumulate(columnDeposited, (deltaLower + deltaUpper) * area);
            }
            const double deposited = world::combined(columnDeposited);
            const double relativeError = std::abs(deposited - requestedVolume) / requestedVolume;
            world::accumulate(totalRequested, requestedVolume);
            world::accumulate(totalDepositedPostFloat, deposited);
            world::accumulate(totalAbsolutePostFloatError, std::abs(deposited - requestedVolume));
            maximumColumnPostFloatError = std::max(maximumColumnPostFloatError, relativeError);
            if (columnIndex == 2196U) {
                column2196Requested = requestedVolume;
                column2196Error = relativeError;
            }
            if (columnIndex == 7076U) {
                column7076Requested = requestedVolume;
                column7076Error = relativeError;
            }
        }

        const double requestedGlobal = world::combined(totalRequested);
        const double depositedGlobal = world::combined(totalDepositedPostFloat);
        const double signedGlobalError =
            requestedGlobal > 0.0 ? ((depositedGlobal - requestedGlobal) / requestedGlobal) : 0.0;
        const double absoluteGlobalError =
            requestedGlobal > 0.0 ? (world::combined(totalAbsolutePostFloatError) / requestedGlobal) : 0.0;
        const double preFloatGlobalError =
            requestedGlobal > 0.0
                ? (std::abs(depositSummary.depositedVolumeBeforeFloatStorageCubicMeters - requestedGlobal) /
                   requestedGlobal)
                : 0.0;

        if (currentTest.verbose) {
            std::printf("[Fix #1 Seed 42 L5/L7 %u-%u Myr] requested=%.5e m^3 deposited=%.5e m^3 "
                        "preFloatError=%.3e signed=%.6f%% L1=%.6f%% maxColumn=%.6f%% "
                        "column2196(requested=%.3e,error=%.6f%%) column7076(requested=%.3e,error=%.6f%%) "
                        "speciesCount=%zu\n",
                        step, step + 1U, requestedGlobal, depositedGlobal, preFloatGlobalError,
                        signedGlobalError * 100.0, absoluteGlobalError * 100.0, maximumColumnPostFloatError * 100.0,
                        column2196Requested, column2196Error * 100.0, column7076Requested, column7076Error * 100.0,
                        requestedBySpecies.size());
        }
        requireSimulationCondition(
            failures,
            requestedGlobal > 0.0 && preFloatGlobalError < 1.0e-12 &&
                depositSummary.maximumSourceRelativeErrorBeforeFloat < 1.0e-12 && absoluteGlobalError < 1.0e-6 &&
                std::abs(signedGlobalError) < 1.0e-6 && column2196Error < 1.0e-6 && column7076Error < 1.0e-6,
            "Fix #1: Seed 42 L=5/L=7 differentiated crust remapping achieves <1e-12 pre-float and <1e-4% L1 "
            "post-float volume conservation (including columns 2196 and 7076)");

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
