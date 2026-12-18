#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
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
        const std::uint32_t mantleCellTwo = world::columnCellIndex(2U, layerCount - 2U, layerCount);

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
        const double mantleTwoEnergyBefore = beforeFields.internalEnergyJoules[mantleCellTwo];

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
            familyAudit.has_value() && energyRelativeError < 1.0e-13 && mantleZeroBasaltAfter > 0.0 &&
                surfaceOneBasaltAfter > 0.0 && fields.internalEnergyJoules[mantleCellTwo] < mantleTwoEnergyBefore &&
                feedback->appliedColdSlabCoolingEnergyJoules > 0.0,
            "Krok 3: Two-way delamination root return, ridge basalt conversion, and cold-slab upper-mantle cooling "
            "conserve chemical-family mass (<1e-13) and exact planetary internal energy (<1e-13)");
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

} // namespace

void runCrustalTectonicsPhysicsAuditCoreTests(int& failures) {
    checkMultiProductThreeDimensionalPetrologyAccumulation(failures);
    checkVolumeWeightedSubstepRemainingCoolingDuration(failures);
    checkSeparateCoarseAndCrustalReliefDiagnostics(failures);
    checkPhase4g6b2PetrologySyncAndTwoWayMantleFeedback(failures);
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
