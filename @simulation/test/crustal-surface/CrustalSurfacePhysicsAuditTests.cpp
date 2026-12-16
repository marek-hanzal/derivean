#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-tectonics/fn/VolcanicPetrologyHelpers.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <map>
#include <tuple>
#include <vector>

namespace derivean::simulation::test {
namespace {

constexpr double auditStefanBoltzmannConstant = 5.670374419e-8;

[[nodiscard]] crustalSurface::CrustalSurfaceState makeFlatAuditSurfaceState(std::uint32_t mantleLevel,
                                                                            std::uint32_t surfaceLevel,
                                                                            std::uint32_t cellCount) {
    crustalSurface::CrustalSurfaceState state{};
    state.subdivisionLevel = surfaceLevel;
    state.mantleSubdivisionLevel = mantleLevel;
    state.cellCount = cellCount;
    state.planetRadiusMeters = 6.371e6;
    for (std::uint32_t layer = 0U; layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
        state.layerThicknessMeters[layer].assign(cellCount, layer == 0U ? 20000.0F : 0.0F);
        state.layerPrimarySpeciesKeys[layer].assign(cellCount,
                                                    static_cast<std::uint8_t>(thermodynamics::forsteriteComponent));
        state.layerSecondarySpeciesKeys[layer].assign(cellCount, 0U);
        state.layerSecondaryFractionBytes[layer].assign(cellCount, 0U);
    }
    state.surfaceElevationMeters.assign(cellCount, 0.0F);
    state.plateVelocityEastMetersPerSecond.assign(cellCount, 0.0F);
    state.plateVelocityNorthMetersPerSecond.assign(cellCount, 0.0F);
    state.plasticDamage.assign(cellCount, 0.0F);
    state.strainRateInvariantPerSecond.assign(cellCount, 0.0F);
    state.surfaceSkinTemperatureKelvin.assign(cellCount, 260.0F);
    state.emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0F);
    state.surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0F);
    return state;
}

void checkFixOneRemappingConstantImpulseAndMultiProduct(int& failures) {
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(7U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(5U, 7U);
    requireSimulationCondition(failures, hierarchy && mapping && hierarchy->gridsByLevel.size() >= 7U,
                               "Fix #1: acquires L=5 -> L=7 Voronoi hierarchy and mapping");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.size() < 7U) {
        return;
    }
    const auto& mantleGrid = *hierarchy->gridsByLevel[4U];
    const auto& surfaceGrid = *hierarchy->gridsByLevel[6U];

    const std::uint32_t surfaceCellCount = surfaceGrid.totalCellCount;
    const double planetRadius = 6.371e6;
    const double radiusSquared = planetRadius * planetRadius;

    // 1. Single-column impulse remapping on audit columns 2196 and 7076 (L=5 -> L=7).
    for (const std::uint32_t targetColumn : {2196U, 7076U}) {
        auto state = makeFlatAuditSurfaceState(5U, 7U, surfaceCellCount);
        const double impulseVolume = 3.69656e14;
        const std::array<crustalSurface::ColumnCrustDifferentiationIncrement, 1> increments{{
            {
                .mantleColumnIndex = targetColumn,
                .targetLayerIndex = crustalSurface::lowerCrustLayerIndex,
                .productSpeciesKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent),
                .productVolumeCubicMeters = impulseVolume,
                .productReferenceDensityKilogramsPerCubicMeter = 2950.0,
            },
        }};
        crustalSurface::StratigraphyEvolutionInputs inputs{};
        inputs.columnDifferentiatedCrustIncrements = increments;
        const auto depositSummary =
            crustalSurface::depositNewlyDifferentiatedColumnCrust(surfaceGrid, *mapping, inputs, state);

        world::CompensatedSum actualDepositedVolume{};
        for (std::uint32_t cell = 0U; cell < surfaceCellCount; ++cell) {
            const double thickness =
                static_cast<double>(state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell]);
            if (thickness > 0.0) {
                world::accumulate(actualDepositedVolume,
                                  thickness * radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell]);
            }
        }
        const double postFloatError = std::abs(world::combined(actualDepositedVolume) - impulseVolume) / impulseVolume;
        if (currentTest.verbose) {
            std::printf("[Fix #1 impulse L5->L7 column=%u] requested=%.5e m^3 preFloatError=%.3e "
                        "postFloatError=%.3e (%.6f%%)\n",
                        targetColumn, impulseVolume, depositSummary.maximumSourceRelativeErrorBeforeFloat,
                        postFloatError, postFloatError * 100.0);
        }
        requireSimulationCondition(
            failures, depositSummary.maximumSourceRelativeErrorBeforeFloat < 1.0e-13 && postFloatError < 1.0e-6,
            "Fix #1: single-column L5->L7 impulse conserves volume (<1e-13 pre-float, "
            "<1e-4% post-float)");
    }

    // 2. Constant-field conservative remapping across all 10,242 L=5 columns -> 163,842 L=7 cells.
    {
        auto state = makeFlatAuditSurfaceState(5U, 7U, surfaceCellCount);
        std::vector<crustalSurface::ColumnCrustDifferentiationIncrement> increments;
        increments.reserve(mapping->mantleColumnCount);
        constexpr double constantThicknessMeters = 500.0;
        world::CompensatedSum totalRequested{};
        for (std::uint32_t column = 0U; column < mapping->mantleColumnCount; ++column) {
            const double coarseArea = radiusSquared * mantleGrid.cellSolidAnglesSteradians[column];
            const double columnVolume = constantThicknessMeters * coarseArea;
            world::accumulate(totalRequested, columnVolume);
            increments.push_back(crustalSurface::ColumnCrustDifferentiationIncrement{
                .mantleColumnIndex = column,
                .targetLayerIndex = crustalSurface::lowerCrustLayerIndex,
                .productSpeciesKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent),
                .productVolumeCubicMeters = columnVolume,
                .productReferenceDensityKilogramsPerCubicMeter = 2950.0,
            });
        }
        crustalSurface::StratigraphyEvolutionInputs inputs{};
        inputs.columnDifferentiatedCrustIncrements = increments;
        const auto summary =
            crustalSurface::depositNewlyDifferentiatedColumnCrust(surfaceGrid, *mapping, inputs, state);

        world::CompensatedSum globalDeposited{};
        world::CompensatedSum globalAbsoluteColumnError{};
        double maximumColumnPostFloatError = 0.0;
        for (std::uint32_t column = 0U; column < mapping->mantleColumnCount; ++column) {
            const std::uint32_t begin = mapping->surfaceChildrenOffsetsByMantleColumn[column];
            const std::uint32_t end = mapping->surfaceChildrenOffsetsByMantleColumn[column + 1U];
            world::CompensatedSum columnDeposited{};
            for (std::uint32_t slot = begin; slot < end; ++slot) {
                const std::uint32_t child = mapping->surfaceChildrenByMantleColumn[slot];
                const double area = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[child];
                world::accumulate(
                    columnDeposited,
                    static_cast<double>(state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][child]) *
                        area);
            }
            const double deposited = world::combined(columnDeposited);
            const double requested = increments[column].productVolumeCubicMeters;
            world::accumulate(globalDeposited, deposited);
            world::accumulate(globalAbsoluteColumnError, std::abs(deposited - requested));
            maximumColumnPostFloatError =
                std::max(maximumColumnPostFloatError, std::abs(deposited - requested) / requested);
        }
        const double requestedSum = world::combined(totalRequested);
        const double globalSignedRelativeError = (world::combined(globalDeposited) - requestedSum) / requestedSum;
        const double globalAbsoluteRelativeError = world::combined(globalAbsoluteColumnError) / requestedSum;
        const double preFloatGlobalError =
            std::abs(summary.depositedVolumeBeforeFloatStorageCubicMeters - requestedSum) / requestedSum;
        if (currentTest.verbose) {
            std::printf("[Fix #1 constant-field L5->L7] preFloatGlobal=%.3e preFloatMaxSource=%.3e "
                        "postFloatSigned=%+.3e postFloatL1=%.6f%% postFloatMaxSource=%.3e\n",
                        preFloatGlobalError, summary.maximumSourceRelativeErrorBeforeFloat, globalSignedRelativeError,
                        globalAbsoluteRelativeError * 100.0, maximumColumnPostFloatError);
        }
        requireSimulationCondition(failures,
                                   preFloatGlobalError < 1.0e-13 &&
                                       summary.maximumSourceRelativeErrorBeforeFloat < 1.0e-13 &&
                                       globalAbsoluteRelativeError < 1.0e-6 && maximumColumnPostFloatError < 1.0e-6,
                                   "Fix #1: constant-field L5->L7 remap conserves per-source and global volume "
                                   "(<1e-13 pre-float, <1e-4% L1 post-float)");
    }

    // 3. Two simultaneous distinct reaction products into the same column/layer without species overwrite (order-free).
    {
        auto stateForward = makeFlatAuditSurfaceState(5U, 7U, surfaceCellCount);
        auto stateReverse = stateForward;
        const crustalSurface::ColumnCrustDifferentiationIncrement basaltProduct{
            .mantleColumnIndex = 2196U,
            .targetLayerIndex = crustalSurface::lowerCrustLayerIndex,
            .productSpeciesKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent),
            .productVolumeCubicMeters = 6.0e14,
            .productReferenceDensityKilogramsPerCubicMeter = 2950.0,
        };
        const crustalSurface::ColumnCrustDifferentiationIncrement felsicProduct{
            .mantleColumnIndex = 2196U,
            .targetLayerIndex = crustalSurface::lowerCrustLayerIndex,
            .productSpeciesKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent),
            .productVolumeCubicMeters = 4.0e14,
            .productReferenceDensityKilogramsPerCubicMeter = 2680.0,
        };
        const std::array<crustalSurface::ColumnCrustDifferentiationIncrement, 2> forward{basaltProduct, felsicProduct};
        const std::array<crustalSurface::ColumnCrustDifferentiationIncrement, 2> reverse{felsicProduct, basaltProduct};
        crustalSurface::StratigraphyEvolutionInputs forwardInputs{.columnDifferentiatedCrustIncrements = forward};
        crustalSurface::StratigraphyEvolutionInputs reverseInputs{.columnDifferentiatedCrustIncrements = reverse};
        const auto forwardSummary =
            crustalSurface::depositNewlyDifferentiatedColumnCrust(surfaceGrid, *mapping, forwardInputs, stateForward);
        static_cast<void>(
            crustalSurface::depositNewlyDifferentiatedColumnCrust(surfaceGrid, *mapping, reverseInputs, stateReverse));

        const std::uint32_t sampleChild =
            mapping->surfaceChildrenByMantleColumn[mapping->surfaceChildrenOffsetsByMantleColumn[2196U]];
        const std::uint8_t primaryKey =
            stateForward.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][sampleChild];
        const std::uint8_t secondaryKey =
            stateForward.layerSecondarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][sampleChild];
        const double secondaryFraction =
            static_cast<double>(
                stateForward.layerSecondaryFractionBytes[crustalSurface::lowerCrustLayerIndex][sampleChild]) /
            255.0;
        requireSimulationCondition(
            failures,
            stateForward == stateReverse && forwardSummary.maximumSourceRelativeErrorBeforeFloat < 1.0e-13 &&
                primaryKey == static_cast<std::uint8_t>(thermodynamics::basaltComponent) &&
                secondaryKey == static_cast<std::uint8_t>(thermodynamics::felsicComponent) &&
                std::abs(secondaryFraction - 0.40) < 0.01,
            "Fix #1: two distinct simultaneous products into same column/layer preserve both species without "
            "overwrite and are bitwise order-independent");
    }
}

void checkFixTwoHeatFluxOrderingAndEosProperties(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);

    // 1. Verify decayResidualSurfaceFluidHeatFlux uses exact EOS emissivity & rho*cp of surfaceCap (zero 0.92/3.3e6).
    {
        auto state = makeFlatAuditSurfaceState(2U, 4U, 3U);
        const std::array<std::uint8_t, 3> cellSpecies{
            static_cast<std::uint8_t>(thermodynamics::ironComponent),
            static_cast<std::uint8_t>(thermodynamics::sulfurComponent),
            static_cast<std::uint8_t>(thermodynamics::basaltComponent),
        };
        constexpr double initialFlux = 1000.0;
        constexpr double ambientSkin = 400.0;
        constexpr double thicknessMeters = 1.0;
        constexpr double stepSeconds = 10000.0;
        for (std::uint32_t cell = 0U; cell < 3U; ++cell) {
            state.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex][cell] =
                static_cast<float>(thicknessMeters);
            state.layerPrimarySpeciesKeys[crustalSurface::surfaceCapLayerIndex][cell] = cellSpecies[cell];
            state.emplacedSurfaceFluidThicknessMeters[cell] = static_cast<float>(thicknessMeters);
            state.surfaceSkinTemperatureKelvin[cell] = static_cast<float>(ambientSkin);
            state.surfaceFluidHeatFluxWattsPerSquareMeter[cell] = static_cast<float>(initialFlux);
        }
        crustalSurface::decayResidualSurfaceFluidHeatFlux(lookup, stepSeconds, state);

        bool allMatchExactEquationOfState = true;
        for (std::uint32_t cell = 0U; cell < 3U; ++cell) {
            const auto* equation = thermodynamics::findMaterialEquationOfState(laws, cellSpecies[cell]);
            const double linearizedRadiation = 4.0 * equation->surfaceThermalEmissivity * auditStefanBoltzmannConstant *
                                               ambientSkin * ambientSkin * ambientSkin;
            const double volumetricHeatCapacity = equation->referenceDensityKilogramsPerCubicMeter *
                                                  equation->specificHeatCapacityJoulesPerKilogramKelvin;
            const double expectedTimescale = (volumetricHeatCapacity * thicknessMeters) / linearizedRadiation;
            const double expectedFlux = initialFlux * std::exp(-stepSeconds / expectedTimescale);
            const double actualFlux = static_cast<double>(state.surfaceFluidHeatFluxWattsPerSquareMeter[cell]);
            const double relativeError = std::abs(actualFlux - expectedFlux) / std::max(expectedFlux, 1.0e-12);
            allMatchExactEquationOfState = allMatchExactEquationOfState && (relativeError < 1.0e-5);
        }
        const double ironRetained = static_cast<double>(state.surfaceFluidHeatFluxWattsPerSquareMeter[0]);
        const double sulfurRetained = static_cast<double>(state.surfaceFluidHeatFluxWattsPerSquareMeter[1]);
        const double basaltRetained = static_cast<double>(state.surfaceFluidHeatFluxWattsPerSquareMeter[2]);
        if (currentTest.verbose) {
            std::printf("[Fix #2 EOS flux decay 10ks] iron=%.3f W/m^2 basalt=%.3f W/m^2 sulfur=%.3f W/m^2\n",
                        ironRetained, basaltRetained, sulfurRetained);
        }
        requireSimulationCondition(
            failures, allMatchExactEquationOfState && ironRetained > basaltRetained && basaltRetained > sulfurRetained,
            "Fix #2: residual heat-flux decay matches exact EOS emissivity & rho*cp per "
            "species (iron > basalt > sulfur, zero hardcoded 0.92/3.3e6)");
    }

    // 2. Verify stale prior-step heat flux decays BEFORE stratigraphic metamorphism runs inside evolveCrustalSurface.
    {
        planetInitialization::PlanetInitializationConfiguration planetConfiguration{};
        planetConfiguration.seed = 42U;
        planetConfiguration.subdivisionLevel = 2U;
        planetConfiguration.radialLayerCount = 8U;
        planetConfiguration.potentialTemperatureKelvin = 1650.0;
        planetConfiguration.mixingAmplitude = 0.0;
        auto initialized = planetInitialization::initializePlanet(planetConfiguration);
        requireSimulationCondition(failures, initialized.has_value(), "Fix #2 ordering planet fixture initializes");
        if (!initialized) {
            return;
        }
        const auto& fields = *initialized->matter->fields;
        const auto& states = initialized->material;
        const std::uint32_t columnCount = fields.grid->totalCellCount;
        const std::vector<core::Vector3Double> zeroVelocities(columnCount, core::Vector3Double{0.0, 0.0, 0.0});
        const std::vector<double> viscosity(columnCount, 1.0e21);
        const std::vector<double> shearThickness(columnCount, 1.0e5);
        const std::vector<double> conductiveCrust(columnCount, 4.0e4);
        const std::vector<double> yieldStress(columnCount, 2.0e8);
        const std::vector<double> creepViscosity(columnCount, 1.0e23);
        const std::vector<double> zeroMobility(columnCount, 0.0);
        const std::vector<double> coolSkins(columnCount, 260.0);

        auto cleanPrior = crustalSurface::initializeCrustalSurface(fields, states, laws, coolSkins);
        requireSimulationCondition(failures, cleanPrior.has_value(), "Fix #2 ordering surface initializes");
        if (!cleanPrior) {
            return;
        }
        for (std::uint32_t cell = 0U; cell < cleanPrior->cellCount; ++cell) {
            cleanPrior->layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 28000.0F;
            cleanPrior->layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] =
                static_cast<std::uint8_t>(thermodynamics::basaltComponent);
            cleanPrior->layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 5000.0F;
            cleanPrior->layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][cell] =
                static_cast<std::uint8_t>(thermodynamics::felsicComponent);
            cleanPrior->surfaceSkinTemperatureKelvin[cell] = 260.0F;
            cleanPrior->surfaceFluidHeatFluxWattsPerSquareMeter[cell] = 0.0F;
            cleanPrior->emplacedSurfaceFluidThicknessMeters[cell] = 0.1F;
        }
        auto staleHotPrior = *cleanPrior;
        for (std::uint32_t cell = 0U; cell < staleHotPrior.cellCount; ++cell) {
            staleHotPrior.surfaceFluidHeatFluxWattsPerSquareMeter[cell] = 5.0e5F;
            staleHotPrior.surfaceSkinTemperatureKelvin[cell] = 2200.0F;
        }

        const crustalSurface::MantleColumnCouplingInputs mantleInputs{
            .basalVelocitiesMetersPerSecond = zeroVelocities,
            .upperMantleViscositiesPascalSeconds = viscosity,
            .basalShearThicknessesMeters = shearThickness,
            .conductiveCrustThicknessesMeters = conductiveCrust,
            .intactYieldStressPascals = yieldStress,
            .lithosphereCreepViscositiesPascalSeconds = creepViscosity,
            .surfaceFluidMobilityFactors = zeroMobility,
            .columnRadiatingSurfaceTemperaturesKelvin = coolSkins,
        };
        crustalSurface::CrustalSurfaceConfiguration surfaceConfiguration{};
        surfaceConfiguration.enablePlateSolver = false;
        surfaceConfiguration.enableStratigraphyAdvection = true;
        surfaceConfiguration.enableSurfaceFluidTransport = true;
        surfaceConfiguration.enableImpactBombardment = false;
        const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;

        auto evolvedClean = crustalSurface::evolveCrustalSurface(fields, states, laws, mantleInputs, oneMegayearSeconds,
                                                                 surfaceConfiguration, &(*cleanPrior));
        auto evolvedStale = crustalSurface::evolveCrustalSurface(fields, states, laws, mantleInputs, oneMegayearSeconds,
                                                                 surfaceConfiguration, &staleHotPrior);
        requireSimulationCondition(
            failures,
            evolvedClean.has_value() && evolvedStale.has_value() &&
                evolvedClean->state.layerThicknessMeters == evolvedStale->state.layerThicknessMeters &&
                evolvedClean->state.layerPrimarySpeciesKeys == evolvedStale->state.layerPrimarySpeciesKeys &&
                evolvedClean->state.layerSecondaryFractionBytes == evolvedStale->state.layerSecondaryFractionBytes &&
                evolvedClean->state.surfaceSkinTemperatureKelvin == evolvedStale->state.surfaceSkinTemperatureKelvin,
            "Fix #2: stale prior-step heat flux decays and refreshes skin temperature BEFORE stratigraphic "
            "metamorphism (zero stratigraphy perturbation vs clean reference)");
    }
}

void checkFixThreeMultiSpeciesContinuityAndConcurrentVolatiles(int& failures) {
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
    requireSimulationCondition(failures, hierarchy && mapping && hierarchy->gridsByLevel.size() >= 4U,
                               "Fix #3 acquires L=2 -> L=4 mapping");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.size() < 4U) {
        return;
    }
    const auto& mantleGrid = *hierarchy->gridsByLevel[1U];
    const auto& surfaceGrid = *hierarchy->gridsByLevel[3U];
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const std::vector<double> gravity(cellCount, 9.81);
    const crustalSurface::CrustalSurfaceConfiguration configuration{};
    const double stepDurationSeconds = 1.0e4 * chronology::secondsPerJulianYear;

    // 1. Audit Table #3 reproduction: 49.9999% / 50.0% / 50.0001% basalt/felsic mass AND volume mixtures!
    const auto runMassMixtureCase = [&](double basaltMassFraction) {
        auto state = makeFlatAuditSurfaceState(2U, 4U, cellCount);
        constexpr double totalMass = 2.815e12;
        constexpr double totalVolume = 1.0e9;
        const std::map<std::uint32_t, double> depositedMasses{
            {thermodynamics::basaltComponent, totalMass * basaltMassFraction},
            {thermodynamics::felsicComponent, totalMass * (1.0 - basaltMassFraction)},
        };
        crustalSurface::SurfaceFluidSourceRecord record{};
        crustalTectonics::populateSurfaceFluidSourceRecord(record, 0U, depositedMasses, laws, totalVolume, 0.0, 0.0,
                                                           1500.0, 60.0);
        const auto summary = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&record, 1U}, gravity, stepDurationSeconds, configuration, state);
        const std::uint32_t sampleCell =
            mapping->surfaceChildrenByMantleColumn[mapping->surfaceChildrenOffsetsByMantleColumn[0U]];
        const double layerDensity = crustalSurface::computeLayerDensityKilogramsPerCubicMeter(
            state, lookup, crustalSurface::surfaceCapLayerIndex, sampleCell);
        const double airyElevation = crustalSurface::computeCellAiryElevationMeters(state, lookup, sampleCell, 3300.0);
        return std::tuple{summary, state, layerDensity, airyElevation};
    };

    const auto [summaryLow, stateLow, densityLow, airyLow] = runMassMixtureCase(0.499999);
    const auto [summaryMid, stateMid, densityMid, airyMid] = runMassMixtureCase(0.500000);
    const auto [summaryHigh, stateHigh, densityHigh, airyHigh] = runMassMixtureCase(0.500001);
    const double basaltVolumeLow = summaryLow.emplacedVolumeBySpeciesCubicMeters[thermodynamics::basaltComponent];
    const double basaltVolumeHigh = summaryHigh.emplacedVolumeBySpeciesCubicMeters[thermodynamics::basaltComponent];
    const double felsicVolumeLow = summaryLow.emplacedVolumeBySpeciesCubicMeters[thermodynamics::felsicComponent];
    const double felsicVolumeHigh = summaryHigh.emplacedVolumeBySpeciesCubicMeters[thermodynamics::felsicComponent];
    if (currentTest.verbose) {
        std::printf("[Fix #3 49.9999/50/50.0001%% mass] basaltVolume=%.4e->%.4e felsicVolume=%.4e->%.4e "
                    "density=%.3f/%.3f/%.3f kg/m^3 airy=%.6f/%.6f m\n",
                    basaltVolumeLow, basaltVolumeHigh, felsicVolumeLow, felsicVolumeHigh, densityLow, densityMid,
                    densityHigh, airyLow, airyHigh);
    }
    requireSimulationCondition(
        failures,
        summaryLow.relativeVolumeConservationError < 1.0e-12 && summaryHigh.relativeVolumeConservationError < 1.0e-12 &&
            basaltVolumeLow > 4.0e8 && felsicVolumeLow > 4.0e8 && basaltVolumeHigh > 4.0e8 &&
            felsicVolumeHigh > 4.0e8 && std::abs(basaltVolumeHigh - basaltVolumeLow) / 1.0e9 < 1.0e-4 &&
            std::abs(densityHigh - densityLow) < 2.0 && std::abs(airyHigh - airyLow) < 1.0e-4,
        "Fix #3: 49.9999%/50%/50.0001% mass basalt/felsic mixture deposits continuously without 50/50 cliff");

    // 1b. Right across the 50/50 VOLUME primary/secondary swap point + species-key swap invariance.
    const auto runVolumeMixtureCase = [&](double basaltVolumeFraction, bool swapInputOrder) {
        auto state = makeFlatAuditSurfaceState(2U, 4U, cellCount);
        crustalSurface::SurfaceFluidSourceRecord record{};
        record.mantleColumnIndex = 0U;
        record.emergingFluidVolumeCubicMeters = 1.0e13;
        record.sourceFluidTemperatureKelvin = 1500.0;
        record.remainingCoolingDurationSeconds = 0.0;
        record.refractorySpeciesCount = 2U;
        const crustalSurface::SurfaceFluidSpeciesComponent basaltEntry{
            .speciesKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent),
            .volumeFraction = basaltVolumeFraction,
        };
        const crustalSurface::SurfaceFluidSpeciesComponent felsicEntry{
            .speciesKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent),
            .volumeFraction = 1.0 - basaltVolumeFraction,
        };
        record.refractorySpecies[0] = swapInputOrder ? felsicEntry : basaltEntry;
        record.refractorySpecies[1] = swapInputOrder ? basaltEntry : felsicEntry;
        const auto summary = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&record, 1U}, gravity, stepDurationSeconds, configuration, state);
        const std::uint32_t sampleCell =
            mapping->surfaceChildrenByMantleColumn[mapping->surfaceChildrenOffsetsByMantleColumn[0U]];
        return std::tuple{
            summary,
            state,
            crustalSurface::computeLayerDensityKilogramsPerCubicMeter(state, lookup,
                                                                      crustalSurface::surfaceCapLayerIndex, sampleCell),
            crustalSurface::computeCellAiryElevationMeters(state, lookup, sampleCell, 3300.0),
        };
    };

    const auto [volumeSummaryLow, volumeStateLow, volumeDensityLow, volumeAiryLow] =
        runVolumeMixtureCase(0.499999, false);
    const auto [volumeSummaryMidFirst, volumeStateMidFirst, volumeDensityMid, volumeAiryMid] =
        runVolumeMixtureCase(0.500000, false);
    const auto [volumeSummaryMidSecond, volumeStateMidSecond, volumeDensityMidSecond, volumeAiryMidSecond] =
        runVolumeMixtureCase(0.500000, true);
    const auto [volumeSummaryHigh, volumeStateHigh, volumeDensityHigh, volumeAiryHigh] =
        runVolumeMixtureCase(0.500001, false);
    requireSimulationCondition(
        failures,
        volumeStateMidFirst == volumeStateMidSecond && std::abs(volumeDensityHigh - volumeDensityLow) < 2.0 &&
            std::abs(volumeAiryHigh - volumeAiryLow) / std::max(std::abs(volumeAiryMid), 1.0e-6) < 0.01,
        "Fix #3: 49.9999%/50%/50.0001% VOLUME crossover stays continuous within 1 quantization LSB and is "
        "bitwise invariant to species ordering");

    // 2. Three-species mixture (45% basalt, 35% felsic, 20% forsterite): exact per-species transport + 6-permutation
    // bitwise invariance.
    {
        std::array<crustalSurface::SurfaceFluidSpeciesComponent, 3> trio{{
            {.speciesKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent), .volumeFraction = 0.45},
            {.speciesKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent), .volumeFraction = 0.35},
            {.speciesKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent), .volumeFraction = 0.20},
        }};
        std::array<std::uint32_t, 3> permutation{0U, 1U, 2U};
        crustalSurface::CrustalSurfaceState referenceState{};
        bool hasReference = false;
        bool allPermutationsIdentical = true;
        bool allSpeciesConserved = true;
        do {
            auto state = makeFlatAuditSurfaceState(2U, 4U, cellCount);
            crustalSurface::SurfaceFluidSourceRecord record{};
            record.mantleColumnIndex = 0U;
            record.emergingFluidVolumeCubicMeters = 5.0e13;
            record.sourceFluidTemperatureKelvin = 1600.0;
            record.remainingCoolingDurationSeconds = 60.0;
            record.refractorySpeciesCount = 3U;
            for (std::uint32_t slot = 0U; slot < 3U; ++slot) {
                record.refractorySpecies[slot] = trio[permutation[slot]];
            }
            const auto summary =
                crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, std::span{&record, 1U},
                                                            gravity, stepDurationSeconds, configuration, state);
            for (const auto& entry : trio) {
                const double expected = 5.0e13 * entry.volumeFraction;
                const double actual = summary.emplacedVolumeBySpeciesCubicMeters[entry.speciesKey];
                allSpeciesConserved = allSpeciesConserved && (std::abs(actual - expected) / expected < 1.0e-12);
            }
            if (!hasReference) {
                referenceState = state;
                hasReference = true;
            } else {
                allPermutationsIdentical = allPermutationsIdentical && (state == referenceState);
            }
        } while (std::next_permutation(permutation.begin(), permutation.end()));

        requireSimulationCondition(failures, allSpeciesConserved && allPermutationsIdentical,
                                   "Fix #3: 3-species mix conserves every species volume to <1e-12 and is bitwise "
                                   "identical across all 6 species permutations");
    }

    // 3. Concurrent adjacent volatile condensation: A->B vs B->A MUST be bitwise identical (0.0 m^3 diff) with exact
    // requested == condensed + uncondensed accounting!
    {
        const std::uint32_t columnFirst = 0U;
        const std::uint32_t columnSecond = mantleGrid.cellNeighborIndices[0U][0U];
        const auto* sulfur = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::sulfurComponent);

        crustalSurface::SurfaceFluidSourceRecord recordFirst{};
        recordFirst.mantleColumnIndex = columnFirst;
        recordFirst.emergingFluidVolumeCubicMeters = 2.0e13;
        recordFirst.sourceFluidTemperatureKelvin = 1600.0;
        recordFirst.remainingCoolingDurationSeconds = 60.0;
        recordFirst.dominantFluidComponent = thermodynamics::basaltComponent;
        recordFirst.condensableVolatileComponent = thermodynamics::sulfurComponent;
        recordFirst.exsolvedVolatileVolumeCubicMeters = 1.0e10;
        recordFirst.volatileCondensationTemperatureKelvin = sulfur->volatileCondensationTemperatureKelvin;

        crustalSurface::SurfaceFluidSourceRecord recordSecond = recordFirst;
        recordSecond.mantleColumnIndex = columnSecond;
        recordSecond.emergingFluidVolumeCubicMeters = 3.0e13;
        recordSecond.dominantFluidComponent = thermodynamics::felsicComponent;
        recordSecond.exsolvedVolatileVolumeCubicMeters = 4.0e9;

        auto baseState = makeFlatAuditSurfaceState(2U, 4U, cellCount);
        const std::uint32_t beginFirst = mapping->surfaceChildrenOffsetsByMantleColumn[columnFirst];
        const std::uint32_t endFirst = mapping->surfaceChildrenOffsetsByMantleColumn[columnFirst + 1U];
        for (std::uint32_t slot = beginFirst; slot < endFirst; ++slot) {
            baseState.surfaceSkinTemperatureKelvin[mapping->surfaceChildrenByMantleColumn[slot]] = 900.0F;
        }
        auto stateForward = baseState;
        auto stateReverse = baseState;
        const std::array<crustalSurface::SurfaceFluidSourceRecord, 2> orderForward{recordFirst, recordSecond};
        const std::array<crustalSurface::SurfaceFluidSourceRecord, 2> orderReverse{recordSecond, recordFirst};
        const auto summaryForward = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, orderForward, gravity, stepDurationSeconds, configuration, stateForward);
        const auto summaryReverse = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, orderReverse, gravity, stepDurationSeconds, configuration, stateReverse);

        const double volatileAccountError = std::abs((summaryForward.totalCondensedVolatileVolumeCubicMeters +
                                                      summaryForward.totalUncondensedVolatileVolumeCubicMeters) -
                                                     summaryForward.totalRequestedVolatileVolumeCubicMeters) /
                                            std::max(summaryForward.totalRequestedVolatileVolumeCubicMeters, 1.0);
        requireSimulationCondition(
            failures,
            stateForward == stateReverse &&
                summaryForward.totalCondensedVolatileVolumeCubicMeters ==
                    summaryReverse.totalCondensedVolatileVolumeCubicMeters &&
                summaryForward.totalCondensedVolatileVolumeCubicMeters > 0.0 && volatileAccountError < 1.0e-13,
            "Fix #3: simultaneous adjacent volatile condensation A->B == B->A bitwise (0.0 m^3 diff) with exact "
            "requested == condensed + uncondensed balance");
    }
}

void checkFixFourZeroSpreadContinuityAndSplitInvariance(int& failures) {
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
    requireSimulationCondition(failures, hierarchy && mapping && hierarchy->gridsByLevel.size() >= 4U,
                               "Fix #4 acquires L=2 -> L=4 mapping");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.size() < 4U) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel[3U];
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto* basalt = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::basaltComponent);
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const std::vector<double> gravity(cellCount, 9.81);
    const crustalSurface::CrustalSurfaceConfiguration configuration{};
    const double stepDurationSeconds = 5.0e4 * chronology::secondsPerJulianYear;

    const std::uint32_t column = 0U;
    const std::uint32_t childBegin = mapping->surfaceChildrenOffsetsByMantleColumn[column];
    const std::uint32_t childEnd = mapping->surfaceChildrenOffsetsByMantleColumn[column + 1U];
    const std::uint32_t parentChildCount = childEnd - childBegin;
    const std::uint32_t damagedChild = mapping->surfaceChildrenByMantleColumn[childBegin];

    const auto runDurationCase = [&](double explicitSpreadSeconds) {
        auto state = makeFlatAuditSurfaceState(2U, 4U, cellCount);
        state.plasticDamage[damagedChild] = 0.9F;
        state.strainRateInvariantPerSecond[damagedChild] = 1.0e-14F;
        crustalSurface::SurfaceFluidSourceRecord record{
            .mantleColumnIndex = column,
            .emergingFluidVolumeCubicMeters = 2.0e14,
            .sourceFluidTemperatureKelvin = 1600.0,
            .remainingCoolingDurationSeconds = explicitSpreadSeconds,
            .dominantFluidComponent = thermodynamics::basaltComponent,
            .liquidViscosityPascalSeconds = basalt->liquidViscosityPascalSeconds,
            .solidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin,
            .liquidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin + basalt->meltingBandKelvin,
            .fluidDensityKilogramsPerCubicMeter = basalt->referenceDensityKilogramsPerCubicMeter,
            .specificHeatCapacityJoulesPerKilogramKelvin = basalt->specificHeatCapacityJoulesPerKilogramKelvin,
            .latentHeatOfFusionJoulesPerKilogram = basalt->latentHeatOfFusionJoulesPerKilogram,
            .thermalEmissivity = basalt->surfaceThermalEmissivity,
        };
        const auto summary = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&record, 1U}, gravity, stepDurationSeconds, configuration, state);
        const double peakThickness =
            static_cast<double>(*std::ranges::max_element(state.emplacedSurfaceFluidThicknessMeters));
        return std::tuple{summary.wettedCellCount, peakThickness, summary.relativeVolumeConservationError};
    };

    const auto [wettedZero, peakZero, errorZero] = runDurationCase(0.0);
    const auto [wettedMillisecond, peakMillisecond, errorMillisecond] = runDurationCase(0.001);
    const auto [wettedOneSecond, peakOneSecond, errorOneSecond] = runDurationCase(1.0);
    const auto [wettedMinute, peakMinute, errorMinute] = runDurationCase(60.0);
    const auto [wettedHour, peakHour, errorHour] = runDurationCase(3600.0);
    if (currentTest.verbose) {
        std::printf("[Fix #4 spread time] 0s:(%u,%.2fm) 0.001s:(%u,%.2fm) 1s:(%u,%.2fm) 60s:(%u,%.2fm) "
                    "3600s:(%u,%.2fm)\n",
                    wettedZero, peakZero, wettedMillisecond, peakMillisecond, wettedOneSecond, peakOneSecond,
                    wettedMinute, peakMinute, wettedHour, peakHour);
    }
    requireSimulationCondition(
        failures,
        wettedZero == parentChildCount && std::abs(peakMillisecond - peakZero) < 1.0 &&
            peakMillisecond <= peakZero + 1.0e-5 && peakOneSecond <= peakMillisecond + 1.0e-4 &&
            peakMinute < peakOneSecond && peakHour <= peakMinute + 1.0e-4 && wettedMinute >= wettedOneSecond &&
            wettedHour >= wettedMinute && errorZero < 1.0e-12 && errorMillisecond < 1.0e-12 &&
            errorOneSecond < 1.0e-12 && errorMinute < 1.0e-12 && errorHour < 1.0e-12,
        "Fix #4: 0.0 s gives zero spreading and smooth monotonic transition 0.0s -> 0.001s -> 1s -> 60s -> 3600s "
        "(no 253 m cliff)");

    // 2. Splitting one identical dose into 1 / 2 / 4 / 8 simultaneous records produces identical wetted cells & peak!
    std::uint32_t referenceWetted = 0U;
    double referencePeak = 0.0;
    bool splitInvariant = true;
    for (const std::uint32_t splitCount : {1U, 2U, 4U, 8U}) {
        auto state = makeFlatAuditSurfaceState(2U, 4U, cellCount);
        state.plasticDamage[damagedChild] = 0.9F;
        state.strainRateInvariantPerSecond[damagedChild] = 1.0e-14F;
        crustalSurface::SurfaceFluidSourceRecord piece{
            .mantleColumnIndex = column,
            .emergingFluidVolumeCubicMeters = 2.0e14 / static_cast<double>(splitCount),
            .sourceFluidTemperatureKelvin = 1600.0,
            .remainingCoolingDurationSeconds = 3600.0,
            .dominantFluidComponent = thermodynamics::basaltComponent,
            .liquidViscosityPascalSeconds = basalt->liquidViscosityPascalSeconds,
            .solidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin,
            .liquidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin + basalt->meltingBandKelvin,
            .fluidDensityKilogramsPerCubicMeter = basalt->referenceDensityKilogramsPerCubicMeter,
            .specificHeatCapacityJoulesPerKilogramKelvin = basalt->specificHeatCapacityJoulesPerKilogramKelvin,
            .latentHeatOfFusionJoulesPerKilogram = basalt->latentHeatOfFusionJoulesPerKilogram,
            .thermalEmissivity = basalt->surfaceThermalEmissivity,
        };
        std::vector<crustalSurface::SurfaceFluidSourceRecord> records(splitCount, piece);
        const auto summary = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, records, gravity, stepDurationSeconds, configuration, state);
        const double peakThickness =
            static_cast<double>(*std::ranges::max_element(state.emplacedSurfaceFluidThicknessMeters));
        if (splitCount == 1U) {
            referenceWetted = summary.wettedCellCount;
            referencePeak = peakThickness;
        } else {
            splitInvariant = splitInvariant && (summary.wettedCellCount == referenceWetted) &&
                             (std::abs(peakThickness - referencePeak) < 1.0e-3) &&
                             (summary.relativeVolumeConservationError < 1.0e-12);
        }
    }
    requireSimulationCondition(failures, splitInvariant,
                               "Fix #4: splitting one dose into 1 / 2 / 4 / 8 simultaneous records yields identical "
                               "wetted cell count and peak thickness");

    // 3. Sub-second CFL stability (< 1.0 s) on fast low-viscosity aqueous fluid over a steep topographic slope,
    // plus simultaneous heterogeneous (basalt + felsic) permutation invariance on the shared pre-commit elevation.
    {
        const auto runShortAqueous = [&](double spreadSeconds) {
            auto state = makeFlatAuditSurfaceState(2U, 4U, cellCount);
            state.surfaceSkinTemperatureKelvin.assign(cellCount, 285.0F);
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                state.surfaceElevationMeters[cell] =
                    static_cast<float>(20000.0 * surfaceGrid.cellDirections[cell].coordinateX);
            }
            crustalSurface::SurfaceFluidSourceRecord aqueousRecord{
                .mantleColumnIndex = column,
                .emergingFluidVolumeCubicMeters = 5.0e13,
                .sourceFluidTemperatureKelvin = 290.0,
                .remainingCoolingDurationSeconds = spreadSeconds,
                .dominantFluidComponent = thermodynamics::basaltComponent,
                .liquidViscosityPascalSeconds = 1.0e-3,
                .solidusTemperatureKelvin = 273.15,
                .liquidusTemperatureKelvin = 273.15,
                .fluidDensityKilogramsPerCubicMeter = 1000.0,
                .specificHeatCapacityJoulesPerKilogramKelvin = 4184.0,
                .latentHeatOfFusionJoulesPerKilogram = 3.34e5,
                .thermalEmissivity = 0.96,
            };
            const auto summary = crustalSurface::evolveSurfaceFluidTransport(
                surfaceGrid, *mapping, lookup, std::span{&aqueousRecord, 1U}, gravity, 1.0, configuration, state);
            const double peakThickness =
                static_cast<double>(*std::ranges::max_element(state.emplacedSurfaceFluidThicknessMeters));
            double weightedCoordinateX = 0.0;
            double totalVolumeWeight = 0.0;
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const double cellVolumeWeight = static_cast<double>(state.emplacedSurfaceFluidThicknessMeters[cell]) *
                                                surfaceGrid.cellSolidAnglesSteradians[cell];
                if (cellVolumeWeight > 0.0) {
                    weightedCoordinateX += cellVolumeWeight * surfaceGrid.cellDirections[cell].coordinateX;
                    totalVolumeWeight += cellVolumeWeight;
                }
            }
            const double centerCoordinateX = totalVolumeWeight > 0.0 ? (weightedCoordinateX / totalVolumeWeight) : 0.0;
            return std::tuple{summary.wettedCellCount, peakThickness, centerCoordinateX,
                              summary.relativeVolumeConservationError};
        };
        const auto [aqueousWettedZero, aqueousPeakZero, aqueousCenterZero, aqueousErrorZero] = runShortAqueous(0.0);
        const auto [aqueousWettedTenMilliseconds, aqueousPeakTenMilliseconds, aqueousCenterTenMilliseconds,
                    aqueousErrorTenMilliseconds] = runShortAqueous(0.01);
        const auto [aqueousWettedTenthSecond, aqueousPeakTenthSecond, aqueousCenterTenthSecond,
                    aqueousErrorTenthSecond] = runShortAqueous(0.1);
        const double deltaPeakTenMilliseconds = std::abs(aqueousPeakTenMilliseconds - aqueousPeakZero);
        const double deltaPeakTenthSecond = std::abs(aqueousPeakTenthSecond - aqueousPeakZero);
        requireSimulationCondition(
            failures,
            aqueousWettedZero == parentChildCount && aqueousErrorZero < 1.0e-12 &&
                aqueousErrorTenMilliseconds < 1.0e-12 && aqueousErrorTenthSecond < 1.0e-12 &&
                aqueousCenterTenthSecond < aqueousCenterTenMilliseconds &&
                aqueousCenterTenMilliseconds < aqueousCenterZero && deltaPeakTenMilliseconds < deltaPeakTenthSecond &&
                deltaPeakTenMilliseconds < 1.0,
            "Fix #4: sub-second (<1.0 s) gravity-current CFL integration flows smoothly downhill and conserves "
            "volume to <1e-12");

        const auto& mantleGrid = *hierarchy->gridsByLevel[1U];
        const auto* felsic = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::felsicComponent);
        crustalSurface::SurfaceFluidSourceRecord basaltSource{
            .mantleColumnIndex = column,
            .emergingFluidVolumeCubicMeters = 1.0e14,
            .sourceFluidTemperatureKelvin = 1600.0,
            .remainingCoolingDurationSeconds = 60.0,
            .dominantFluidComponent = thermodynamics::basaltComponent,
            .liquidViscosityPascalSeconds = basalt->liquidViscosityPascalSeconds,
            .solidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin,
            .liquidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin + basalt->meltingBandKelvin,
            .fluidDensityKilogramsPerCubicMeter = basalt->referenceDensityKilogramsPerCubicMeter,
            .specificHeatCapacityJoulesPerKilogramKelvin = basalt->specificHeatCapacityJoulesPerKilogramKelvin,
            .latentHeatOfFusionJoulesPerKilogram = basalt->latentHeatOfFusionJoulesPerKilogram,
            .thermalEmissivity = basalt->surfaceThermalEmissivity,
        };
        crustalSurface::SurfaceFluidSourceRecord felsicSource = basaltSource;
        felsicSource.mantleColumnIndex = mantleGrid.cellNeighborIndices[column][0U];
        felsicSource.dominantFluidComponent = thermodynamics::felsicComponent;
        felsicSource.sourceFluidTemperatureKelvin = 1300.0;
        felsicSource.liquidViscosityPascalSeconds = felsic->liquidViscosityPascalSeconds;
        felsicSource.solidusTemperatureKelvin = felsic->solidus.referenceTemperatureKelvin;
        felsicSource.liquidusTemperatureKelvin = felsic->solidus.referenceTemperatureKelvin + felsic->meltingBandKelvin;
        felsicSource.fluidDensityKilogramsPerCubicMeter = felsic->referenceDensityKilogramsPerCubicMeter;

        auto stateForward = makeFlatAuditSurfaceState(2U, 4U, cellCount);
        auto stateReverse = stateForward;
        const std::array<crustalSurface::SurfaceFluidSourceRecord, 2> forwardPair{basaltSource, felsicSource};
        const std::array<crustalSurface::SurfaceFluidSourceRecord, 2> reversePair{felsicSource, basaltSource};
        static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, forwardPair, gravity, stepDurationSeconds, configuration, stateForward));
        static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, reversePair, gravity, stepDurationSeconds, configuration, stateReverse));
        requireSimulationCondition(failures, stateForward == stateReverse,
                                   "Fix #4: simultaneous heterogeneous basalt + felsic sources share pre-commit "
                                   "topography and are bitwise order-independent");
    }
}

void checkFixFiveUniformCompactionAndDelaminationLedger(int& failures) {
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
    requireSimulationCondition(failures, hierarchy && mapping && hierarchy->gridsByLevel.size() >= 4U,
                               "Fix #5 acquires L=2 -> L=4 mapping");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.size() < 4U) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel[3U];
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const std::vector<double> gravity(cellCount, 9.81);
    const crustalSurface::CrustalSurfaceConfiguration configuration{};
    const double stepDurationSeconds = 1.0e5 * chronology::secondsPerJulianYear;

    // 1. Uniform Surface Cap compaction: 3,000 m surfaceCap with 0.0 m vs 1e-13 m deposit has ZERO jump!
    {
        const std::uint32_t targetCell =
            mapping->surfaceChildrenByMantleColumn[mapping->surfaceChildrenOffsetsByMantleColumn[0U]];
        auto makeThickCapState = [&]() {
            auto state = makeFlatAuditSurfaceState(2U, 4U, cellCount);
            state.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex][targetCell] = 3000.0F;
            state.layerPrimarySpeciesKeys[crustalSurface::surfaceCapLayerIndex][targetCell] =
                static_cast<std::uint8_t>(thermodynamics::basaltComponent);
            return state;
        };
        auto zeroDepositState = makeThickCapState();
        auto tinyDepositState = makeThickCapState();
        const double airyBefore =
            crustalSurface::computeCellAiryElevationMeters(zeroDepositState, lookup, targetCell, 3300.0);

        const auto zeroSummary = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, {}, gravity, stepDurationSeconds, configuration, zeroDepositState);
        const double targetCellArea = zeroDepositState.planetRadiusMeters * zeroDepositState.planetRadiusMeters *
                                      surfaceGrid.cellSolidAnglesSteradians[targetCell];
        crustalSurface::SurfaceFluidSourceRecord tinyRecord{};
        tinyRecord.mantleColumnIndex = 0U;
        tinyRecord.emergingFluidVolumeCubicMeters = 1.0e-13 * targetCellArea;
        tinyRecord.sourceFluidTemperatureKelvin = 1500.0;
        tinyRecord.remainingCoolingDurationSeconds = 0.0;
        tinyRecord.dominantFluidComponent = thermodynamics::basaltComponent;
        static_cast<void>(
            crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, std::span{&tinyRecord, 1U},
                                                        gravity, stepDurationSeconds, configuration, tinyDepositState));

        const double capZero = zeroDepositState.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex][targetCell];
        const double capTiny = tinyDepositState.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex][targetCell];
        const double lowerZero =
            zeroDepositState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][targetCell];
        const double lowerTiny =
            tinyDepositState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][targetCell];
        const double airyAfterZero =
            crustalSurface::computeCellAiryElevationMeters(zeroDepositState, lookup, targetCell, 3300.0);
        const double airyAfterTiny =
            crustalSurface::computeCellAiryElevationMeters(tinyDepositState, lookup, targetCell, 3300.0);
        requireSimulationCondition(
            failures,
            zeroSummary.anySurfaceCapCompacted && std::abs(capZero - 2000.0) < 1.0e-3 &&
                std::abs(lowerZero - 1000.0) < 1.0e-3 && std::abs(capTiny - capZero) < 1.0e-3 &&
                std::abs(lowerTiny - lowerZero) < 1.0e-3 && std::abs(airyAfterZero - airyBefore) < 1.0e-3 &&
                std::abs(airyAfterTiny - airyBefore) < 1.0e-3,
            "Fix #5: 3,000 m surfaceCap compacts uniformly for both 0.0 m and 1e-13 m deposits with zero "
            "discontinuity and conserved Airy buoyancy");
    }

    // 2. Delamination and thermal asthenospheric ablation ledger accounting (+ 1T == 4T bitwise determinism).
    {
        auto stateSingle = makeFlatAuditSurfaceState(2U, 4U, cellCount);
        std::vector<double> lithosphereThickness(cellCount, 20000.0);
        const std::vector<double> asthenosphereViscosity(cellCount, 1.0e19);
        std::vector<double> mantleTemperature(cellCount, 1850.0);
        const std::vector<double> mantleDensity(cellCount, 3300.0);
        const std::vector<double> zeroDynamic(cellCount, 0.0);

        // Keep cell 0 cool enough (< 780 K midpoint) to isolate pure Rayleigh-Taylor delamination without retrograde
        // metamorphism expanding eclogite back into basalt before delamination runs.
        lithosphereThickness[0] = 40000.0;
        mantleTemperature[0] = 1100.0;
        stateSingle.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][0] = 15000.0F;
        stateSingle.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][0] =
            static_cast<std::uint8_t>(thermodynamics::eclogiteComponent);
        stateSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][0] = 4000.0F;
        stateSingle.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][0] =
            static_cast<std::uint8_t>(thermodynamics::felsicComponent);
        stateSingle.surfaceSkinTemperatureKelvin[0] = 260.0F;

        stateSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][1] = 30000.0F;
        stateSingle.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][1] =
            static_cast<std::uint8_t>(thermodynamics::felsicComponent);
        stateSingle.surfaceSkinTemperatureKelvin[1] = 260.0F;

        auto stateFour = stateSingle;
        const crustalSurface::StratigraphyEvolutionInputs inputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphereThickness,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
        };
        const double durationSeconds = 5.0e5 * chronology::secondsPerJulianYear;
        core::WorkQueue fourQueue(4U);
        const auto summarySingle = crustalSurface::applyStratigraphicMetamorphismAndAnatexis(
            surfaceGrid, lookup, inputs, durationSeconds, stateSingle, nullptr);
        const auto summaryFour = crustalSurface::applyStratigraphicMetamorphismAndAnatexis(
            surfaceGrid, lookup, inputs, durationSeconds, stateFour, &fourQueue);

        const double radiusSquared = stateSingle.planetRadiusMeters * stateSingle.planetRadiusMeters;
        const double cellZeroArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[0];
        const double cellOneArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[1];
        const double expectedDelaminatedVolume =
            (15000.0 - static_cast<double>(stateSingle.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][0])) *
            cellZeroArea;
        const double expectedAblatedVolume =
            (30000.0 - static_cast<double>(stateSingle.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][1])) *
            cellOneArea;
        const double delaminationRelativeError =
            std::abs(summarySingle.delaminatedCrustVolumeCubicMeters - expectedDelaminatedVolume) /
            std::max(expectedDelaminatedVolume, 1.0);
        const double ablationRelativeError =
            std::abs(summarySingle.thermallyAblatedCrustVolumeCubicMeters - expectedAblatedVolume) /
            std::max(expectedAblatedVolume, 1.0);
        if (currentTest.verbose) {
            std::printf(
                "[Fix #5 delamination ledger] delaminated=%.3e m^3 (error=%.2e) ablated=%.3e m^3 (error=%.2e)\n",
                summarySingle.delaminatedCrustVolumeCubicMeters, delaminationRelativeError,
                summarySingle.thermallyAblatedCrustVolumeCubicMeters, ablationRelativeError);
        }
        requireSimulationCondition(
            failures,
            expectedDelaminatedVolume > 0.0 && expectedAblatedVolume > 0.0 && delaminationRelativeError < 1.0e-5 &&
                ablationRelativeError < 1.0e-5 && summarySingle.delaminatedCrustMassKilograms > 0.0 &&
                summarySingle.thermallyAblatedCrustMassKilograms > 0.0 && stateSingle == stateFour &&
                summarySingle.delaminatedCrustVolumeCubicMeters == summaryFour.delaminatedCrustVolumeCubicMeters &&
                summarySingle.thermallyAblatedCrustVolumeCubicMeters ==
                    summaryFour.thermallyAblatedCrustVolumeCubicMeters,
            "Fix #5: Rayleigh-Taylor delamination and thermal ablation record exact recycled volume/mass with "
            "1T == 4T bitwise determinism");
    }
}

} // namespace

void runCrustalSurfacePhysicsAuditTests(int& failures) {
    checkFixOneRemappingConstantImpulseAndMultiProduct(failures);
    checkFixTwoHeatFluxOrderingAndEosProperties(failures);
    checkFixThreeMultiSpeciesContinuityAndConcurrentVolatiles(failures);
    checkFixFourZeroSpreadContinuityAndSplitInvariance(failures);
    checkFixFiveUniformCompactionAndDelaminationLedger(failures);
}

} // namespace derivean::simulation::test
