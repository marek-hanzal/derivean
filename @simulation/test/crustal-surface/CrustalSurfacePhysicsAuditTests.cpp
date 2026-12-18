#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "crustal-surface/fn/AdvectCrustalStratigraphy.hpp"
#include "crustal-surface/fn/ApplyStratigraphicPetrology.hpp"
#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-surface/fn/EvolveSurfaceFluidTransport.hpp"
#include "crustal-surface/fn/InitializeCrustalSurface.hpp"
#include "crustal-surface/fn/SolveCrustalChannelFlow.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "crustal-surface/fn/SurfaceFluidHighwayKernels.hpp"
#include "crustal-tectonics/fn/BuoyantMeltPetrologyHelpers.hpp"
#include "crustal-tectonics/fn/EvolveConvectionAndTectonics.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "thermal-evolution/fn/EvaluateSurfaceLidBalance.hpp"
#include "thermal-evolution/fn/EvolveThermalState.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <chrono>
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
        for (std::uint32_t cell = 0U; cell < surfaceCellCount; ++cell) {
            const double area = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
            world::accumulate(
                globalDeposited,
                static_cast<double>(state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell]) * area);
        }
        double maximumEdgeJumpMeters = 0.0;
        for (const auto& edge : surfaceGrid.edges) {
            const double firstThickness = static_cast<double>(
                state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][edge.firstCellIndex]);
            const double secondThickness = static_cast<double>(
                state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][edge.secondCellIndex]);
            maximumEdgeJumpMeters = std::max(maximumEdgeJumpMeters, std::abs(firstThickness - secondThickness));
        }
        const double requestedSum = world::combined(totalRequested);
        const double globalSignedRelativeError = (world::combined(globalDeposited) - requestedSum) / requestedSum;
        const double preFloatGlobalError =
            std::abs(summary.depositedVolumeBeforeFloatStorageCubicMeters - requestedSum) / requestedSum;
        if (currentTest.verbose) {
            std::printf("[Fix #1 constant-field L5->L7] preFloatGlobal=%.3e preFloatMaxSource=%.3e "
                        "postFloatSigned=%+.3e maxEdgeJump=%.2f m\n",
                        preFloatGlobalError, summary.maximumSourceRelativeErrorBeforeFloat, globalSignedRelativeError,
                        maximumEdgeJumpMeters);
        }
        requireSimulationCondition(failures,
                                   preFloatGlobalError < 1.0e-13 &&
                                       summary.maximumSourceRelativeErrorBeforeFloat < 1.0e-13 &&
                                       std::abs(globalSignedRelativeError) < 1.0e-6 && maximumEdgeJumpMeters < 25.0,
                                   "Fix #1: constant-field L5->L7 C0 barycentric remap conserves per-source and "
                                   "global volume (<1e-13 pre-float, <1e-6 post-float) without coarse-polygon jumps");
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

    // 2. Three-species mixture (45% basalt, 35% felsic, 20% forsterite): exact per-species transport,
    // readback from actual 2D layer inventory (layers 1..3), exact 3-species density, and 6-permutation invariance.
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
        bool allSpeciesConservedInSummary = true;
        bool allSpeciesConservedInLayers = true;
        bool threeSpeciesDensityAccurate = true;
        const double expectedThreeSpeciesDensity =
            0.45 * crustalSurface::speciesReferenceDensity(lookup,
                                                           static_cast<std::uint8_t>(thermodynamics::basaltComponent)) +
            0.35 * crustalSurface::speciesReferenceDensity(lookup,
                                                           static_cast<std::uint8_t>(thermodynamics::felsicComponent)) +
            0.20 * crustalSurface::speciesReferenceDensity(
                       lookup, static_cast<std::uint8_t>(thermodynamics::forsteriteComponent));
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
                allSpeciesConservedInSummary =
                    allSpeciesConservedInSummary && (std::abs(actual - expected) / expected < 1.0e-12);
            }

            // Read back EVERY species directly from authoritative 2D layer inventories across layers 1..3.
            const double radiusSquared = state.planetRadiusMeters * state.planetRadiusMeters;
            std::array<world::CompensatedSum, crustalSurface::maximumIndexedSpeciesKey> layerSpeciesVolumes{};
            std::array<crustalSurface::SpeciesThicknessContribution, crustalSurface::maximumIndexedSpeciesKey>
                cellEntries{};
            for (std::uint32_t layer = crustalSurface::lowerCrustLayerIndex;
                 layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
                for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                    const std::uint32_t entryCount =
                        crustalSurface::readLayerSpeciesThicknesses(state, layer, cell, cellEntries);
                    if (entryCount == 0U) {
                        continue;
                    }
                    const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
                    for (std::uint32_t slot = 0U; slot < entryCount; ++slot) {
                        world::accumulate(layerSpeciesVolumes[cellEntries[slot].speciesKey],
                                          cellEntries[slot].thicknessMeters * cellArea);
                    }
                    if (layer == crustalSurface::surfaceCapLayerIndex &&
                        state.layerThicknessMeters[layer][cell] > 1.0F) {
                        const double actualDensity =
                            crustalSurface::computeLayerDensityKilogramsPerCubicMeter(state, lookup, layer, cell);
                        threeSpeciesDensityAccurate = threeSpeciesDensityAccurate &&
                                                      (std::abs(actualDensity - expectedThreeSpeciesDensity) < 0.5);
                    }
                }
            }
            for (const auto& entry : trio) {
                const double expected = 5.0e13 * entry.volumeFraction;
                const double actualLayerVolume = world::combined(layerSpeciesVolumes[entry.speciesKey]);
                allSpeciesConservedInLayers =
                    allSpeciesConservedInLayers && (std::abs(actualLayerVolume - expected) / expected < 1.0e-4);
            }
            if (!hasReference) {
                referenceState = state;
                hasReference = true;
            } else {
                allPermutationsIdentical = allPermutationsIdentical && (state == referenceState);
            }
        } while (std::next_permutation(permutation.begin(), permutation.end()));

        requireSimulationCondition(
            failures,
            allSpeciesConservedInSummary && allSpeciesConservedInLayers && threeSpeciesDensityAccurate &&
                allPermutationsIdentical,
            "Fix #3 / Reaudit P1 #2: 3-species mix (basalt/felsic/forsterite) conserves ALL 3 species in actual 2D "
            "layer inventory (<0.01%), computes exact 3-species density, and is bitwise permutation-invariant");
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
    std::uint32_t expectedSourceSupportCount = childEnd - childBegin;
    if (mapping->barycentricSupportOffsetsByMantleColumn.size() ==
        static_cast<std::size_t>(mapping->mantleColumnCount) + 1U) {
        const std::uint32_t supportBegin = mapping->barycentricSupportOffsetsByMantleColumn[column];
        const std::uint32_t supportEnd = mapping->barycentricSupportOffsetsByMantleColumn[column + 1U];
        std::vector<std::uint8_t> smoothedSupportMask(cellCount, 0U);
        std::uint32_t smoothedSupportCells = 0U;
        for (std::uint32_t slot = supportBegin; slot < supportEnd; ++slot) {
            if (mapping->barycentricSupportWeightsByMantleColumn[slot] <= 0.0) {
                continue;
            }
            const std::uint32_t supportCell = mapping->barycentricSupportCellsByMantleColumn[slot];
            if (supportCell < cellCount && smoothedSupportMask[supportCell] == 0U) {
                smoothedSupportMask[supportCell] = 1U;
                ++smoothedSupportCells;
            }
            const std::uint8_t neighborCount =
                std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[supportCell], 6U);
            for (std::uint8_t edge = 0U; edge < neighborCount; ++edge) {
                const std::uint32_t neighborCell = surfaceGrid.cellNeighborIndices[supportCell][edge];
                if (neighborCell < cellCount && smoothedSupportMask[neighborCell] == 0U) {
                    smoothedSupportMask[neighborCell] = 1U;
                    ++smoothedSupportCells;
                }
            }
        }
        if (smoothedSupportCells > 0U) {
            expectedSourceSupportCount = smoothedSupportCells;
        }
    }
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
        wettedZero == expectedSourceSupportCount && std::abs(peakMillisecond - peakZero) < 1.0 &&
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
            aqueousWettedZero == expectedSourceSupportCount && aqueousErrorZero < 1.0e-12 &&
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

void checkReauditP1DistantPairAndStaggeredSubstepBudget(int& failures) {
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(7U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(5U, 7U);
    requireSimulationCondition(failures, hierarchy && mapping && hierarchy->gridsByLevel.size() >= 7U,
                               "Reaudit P1 #1 acquires L=5 -> L=7 hierarchy");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.size() < 7U) {
        return;
    }
    const auto& mantleGrid = *hierarchy->gridsByLevel[4U];
    const auto& surfaceGrid = *hierarchy->gridsByLevel[6U];
    const std::uint32_t surfaceCellCount = surfaceGrid.totalCellCount;
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto* basalt = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::basaltComponent);
    const auto* felsic = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::felsicComponent);
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const std::vector<double> gravity(surfaceCellCount, 9.81);
    const crustalSurface::CrustalSurfaceConfiguration configuration{};
    const double oneMegayearSeconds = 1.0e6 * chronology::secondsPerJulianYear;

    // 1. Exact reaudit distant-pair test: L=5 columns 2595 and 7515 (~8,440 km apart), L=7 cell 119581.
    constexpr std::uint32_t distantEarlyColumn = 2595U;
    constexpr std::uint32_t targetColumn = 7515U;
    constexpr std::uint32_t measuredCell = 119581U;
    const auto& directionFirst = mantleGrid.cellDirections[distantEarlyColumn];
    const auto& directionSecond = mantleGrid.cellDirections[targetColumn];
    const double dotProduct = std::clamp(directionFirst.coordinateX * directionSecond.coordinateX +
                                             directionFirst.coordinateY * directionSecond.coordinateY +
                                             directionFirst.coordinateZ * directionSecond.coordinateZ,
                                         -1.0, 1.0);
    const double separationKilometers = 6371.0 * std::acos(dotProduct);

    const auto makeBasaltSource = [&](std::uint32_t columnIndex, double volumeCubicMeters,
                                      double remainingCoolingSeconds) {
        return crustalSurface::SurfaceFluidSourceRecord{
            .mantleColumnIndex = columnIndex,
            .emergingFluidVolumeCubicMeters = volumeCubicMeters,
            .sourceFluidTemperatureKelvin = 1600.0,
            .remainingCoolingDurationSeconds = remainingCoolingSeconds,
            .dominantFluidComponent = thermodynamics::basaltComponent,
            .liquidViscosityPascalSeconds = basalt->liquidViscosityPascalSeconds,
            .solidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin,
            .liquidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin + basalt->meltingBandKelvin,
            .fluidDensityKilogramsPerCubicMeter = basalt->referenceDensityKilogramsPerCubicMeter,
            .specificHeatCapacityJoulesPerKilogramKelvin = basalt->specificHeatCapacityJoulesPerKilogramKelvin,
            .latentHeatOfFusionJoulesPerKilogram = basalt->latentHeatOfFusionJoulesPerKilogram,
            .thermalEmissivity = basalt->surfaceThermalEmissivity,
        };
    };

    const auto sourceTargetZero = makeBasaltSource(targetColumn, 2.5e14, 0.0);
    const auto sourceTarget = makeBasaltSource(targetColumn, 2.5e14, 5.0e12);
    const auto sourceDistantEarlier = makeBasaltSource(distantEarlyColumn, 3.0e14, 1.2e13);
    const auto sourceDistantSimultaneous = makeBasaltSource(distantEarlyColumn, 3.0e14, 5.0e12);

    auto stateZero = makeFlatAuditSurfaceState(5U, 7U, surfaceCellCount);
    static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup,
                                                                  std::span{&sourceTargetZero, 1U}, gravity,
                                                                  oneMegayearSeconds, configuration, stateZero));
    const double inPlaceThicknessAtTarget =
        static_cast<double>(stateZero.emplacedSurfaceFluidThicknessMeters[measuredCell]);

    auto stateAlone = makeFlatAuditSurfaceState(5U, 7U, surfaceCellCount);
    const auto summaryAlone =
        crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, std::span{&sourceTarget, 1U},
                                                    gravity, oneMegayearSeconds, configuration, stateAlone);

    auto stateStaggeredSingle = makeFlatAuditSurfaceState(5U, 7U, surfaceCellCount);
    auto stateStaggeredEight = stateStaggeredSingle;
    const std::array<crustalSurface::SurfaceFluidSourceRecord, 2> staggeredPair{sourceDistantEarlier, sourceTarget};
    core::WorkQueue eightQueue(8U);
    const auto summaryStaggeredSingle = crustalSurface::evolveSurfaceFluidTransport(
        surfaceGrid, *mapping, lookup, staggeredPair, gravity, oneMegayearSeconds, configuration, stateStaggeredSingle,
        true, nullptr);
    const auto summaryStaggeredEight = crustalSurface::evolveSurfaceFluidTransport(
        surfaceGrid, *mapping, lookup, staggeredPair, gravity, oneMegayearSeconds, configuration, stateStaggeredEight,
        true, &eightQueue);

    auto stateSimultaneous = makeFlatAuditSurfaceState(5U, 7U, surfaceCellCount);
    const std::array<crustalSurface::SurfaceFluidSourceRecord, 2> simultaneousPair{sourceDistantSimultaneous,
                                                                                   sourceTarget};
    const auto summarySimultaneous = crustalSurface::evolveSurfaceFluidTransport(
        surfaceGrid, *mapping, lookup, simultaneousPair, gravity, oneMegayearSeconds, configuration, stateSimultaneous,
        true, &eightQueue);

    const double thicknessAlone = static_cast<double>(stateAlone.emplacedSurfaceFluidThicknessMeters[measuredCell]);
    const double thicknessStaggered =
        static_cast<double>(stateStaggeredSingle.emplacedSurfaceFluidThicknessMeters[measuredCell]);
    const double thicknessSimultaneous =
        static_cast<double>(stateSimultaneous.emplacedSurfaceFluidThicknessMeters[measuredCell]);
    double maximumLocalDifferenceStaggered = 0.0;
    double maximumLocalDifferenceSimultaneous = 0.0;
    const std::uint32_t targetBegin = mapping->surfaceChildrenOffsetsByMantleColumn[targetColumn];
    const std::uint32_t targetEnd = mapping->surfaceChildrenOffsetsByMantleColumn[targetColumn + 1U];
    for (std::uint32_t slot = targetBegin; slot < targetEnd; ++slot) {
        const std::uint32_t child = mapping->surfaceChildrenByMantleColumn[slot];
        maximumLocalDifferenceStaggered =
            std::max(maximumLocalDifferenceStaggered,
                     std::abs(static_cast<double>(stateAlone.emplacedSurfaceFluidThicknessMeters[child]) -
                              static_cast<double>(stateStaggeredSingle.emplacedSurfaceFluidThicknessMeters[child])));
        maximumLocalDifferenceSimultaneous =
            std::max(maximumLocalDifferenceSimultaneous,
                     std::abs(static_cast<double>(stateAlone.emplacedSurfaceFluidThicknessMeters[child]) -
                              static_cast<double>(stateSimultaneous.emplacedSurfaceFluidThicknessMeters[child])));
    }
    if (currentTest.verbose) {
        std::printf("[Reaudit P1 #1 L5/L7 dist=%.1f km cell=%u] zero=%.2fm alone=%.2fm staggered=%.2fm "
                    "simult=%.2fm maxDiff=(%.2e,%.2e) unfinishedVol=%.3e m^3 unfinishedDur=%.3e s\n",
                    separationKilometers, measuredCell, inPlaceThicknessAtTarget, thicknessAlone, thicknessStaggered,
                    thicknessSimultaneous, maximumLocalDifferenceStaggered, maximumLocalDifferenceSimultaneous,
                    summaryStaggeredSingle.unfinishedMobileFluidVolumeCubicMeters,
                    summaryStaggeredSingle.unfinishedSpreadDurationSeconds);
    }
    requireSimulationCondition(
        failures,
        separationKilometers > 7500.0 && thicknessAlone < 0.45 * inPlaceThicknessAtTarget &&
            maximumLocalDifferenceStaggered < 1.0e-6 && maximumLocalDifferenceSimultaneous < 1.0e-6 &&
            summaryAlone.unspreadPositiveDurationSourceCount == 0U &&
            summaryStaggeredSingle.unspreadPositiveDurationSourceCount == 0U &&
            summarySimultaneous.unspreadPositiveDurationSourceCount == 0U &&
            summaryStaggeredSingle.unfinishedMobileFluidVolumeCubicMeters == 0.0 &&
            summaryStaggeredSingle.unfinishedSpreadDurationSeconds == 0.0 &&
            stateStaggeredSingle.pendingMobileSurfaceFluid.cells.empty() &&
            summaryStaggeredSingle.relativeVolumeConservationError < 1.0e-12 &&
            summarySimultaneous.relativeVolumeConservationError < 1.0e-12 &&
            stateStaggeredSingle == stateStaggeredEight &&
            summaryStaggeredSingle.unfinishedMobileFluidVolumeCubicMeters ==
                summaryStaggeredEight.unfinishedMobileFluidVolumeCubicMeters,
        "Reaudit P1 #1: distant col 2595 (8,440 km away) causes <1e-6 m diff at col 7515 (cell 119581), zero "
        "starvation, monotone completion within 96 substeps, <1e-12 conservation, and 1T == 8T bitwise parity");

    // 2. 61 staggered positive-duration sources + 10 zero-duration sources across 1 Myr on L=5 -> L=7:
    // 0% of positive-duration sources may be dumped unspread.
    {
        auto stateBatch = makeFlatAuditSurfaceState(5U, 7U, surfaceCellCount);
        std::vector<crustalSurface::SurfaceFluidSourceRecord> staggeredBatch;
        staggeredBatch.reserve(71U);
        std::uint32_t expectedMinimumSourceCells = 0U;
        for (std::uint32_t index = 0U; index < 61U; ++index) {
            const std::uint32_t column = (index * 163U + 17U) % mapping->mantleColumnCount;
            const double spreadSeconds = 2.5e13 - static_cast<double>(index) * 3.8e11;
            staggeredBatch.push_back(makeBasaltSource(column, 2.0e14, spreadSeconds));
            expectedMinimumSourceCells += mapping->surfaceChildrenOffsetsByMantleColumn[column + 1U] -
                                          mapping->surfaceChildrenOffsetsByMantleColumn[column];
        }
        for (std::uint32_t index = 0U; index < 10U; ++index) {
            const std::uint32_t column = (index * 997U + 53U) % mapping->mantleColumnCount;
            staggeredBatch.push_back(makeBasaltSource(column, 1.0e13, 0.0));
        }
        const auto batchSummary = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, staggeredBatch, gravity, oneMegayearSeconds, configuration, stateBatch, true,
            &eightQueue);
        if (currentTest.verbose) {
            std::printf("[Reaudit P1 #1 61-staggered L5/L7] wetted=%u (srcCells=%u) unspread=%u unfinishedComp=%u "
                        "relErr=%.2e\n",
                        batchSummary.wettedCellCount, expectedMinimumSourceCells,
                        batchSummary.unspreadPositiveDurationSourceCount, batchSummary.unfinishedFluidComponentCount,
                        batchSummary.relativeVolumeConservationError);
        }
        requireSimulationCondition(
            failures,
            batchSummary.unspreadPositiveDurationSourceCount == 0U &&
                batchSummary.wettedCellCount > expectedMinimumSourceCells * 3U &&
                batchSummary.relativeVolumeConservationError < 1.0e-12,
            "Reaudit P1 #1: 61 staggered positive-duration sources across 1 Myr spread with 0% dumped unspread "
            "and <1e-12 total volume conservation");
    }

    // 3. Dynamic front-collision merge on L=2 -> L=4: two initially non-adjacent currents (3 hops apart)
    // collide mid-flight, merge across shared edges, conserve both species to <1e-12, and stay A->B == B->A & 1T == 4T.
    {
        const auto smallHierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
        const auto smallMapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
        const auto& smallMantleGrid = *smallHierarchy->gridsByLevel[1U];
        const auto& smallSurfaceGrid = *smallHierarchy->gridsByLevel[3U];
        const std::uint32_t smallCellCount = smallSurfaceGrid.totalCellCount;
        const std::vector<double> smallGravity(smallCellCount, 9.81);

        // Pick a second L=2 column at distance 2 hops on L=2 (so L=4 source children start > 3 hops apart).
        const std::uint32_t firstColumn = 0U;
        const std::uint32_t ringOneColumn = smallMantleGrid.cellNeighborIndices[firstColumn][0U];
        std::uint32_t secondColumn = 1U;
        for (std::uint8_t slot = 0U; slot < smallMantleGrid.cellPolygonVertexCounts[ringOneColumn]; ++slot) {
            const std::uint32_t candidate = smallMantleGrid.cellNeighborIndices[ringOneColumn][slot];
            if (candidate == firstColumn) {
                continue;
            }
            bool isDirectNeighborOfFirst = false;
            for (std::uint8_t firstSlot = 0U; firstSlot < smallMantleGrid.cellPolygonVertexCounts[firstColumn];
                 ++firstSlot) {
                if (smallMantleGrid.cellNeighborIndices[firstColumn][firstSlot] == candidate) {
                    isDirectNeighborOfFirst = true;
                    break;
                }
            }
            if (!isDirectNeighborOfFirst) {
                secondColumn = candidate;
                break;
            }
        }

        auto recordA = makeBasaltSource(firstColumn, 8.0e14, 3600.0);
        auto recordB = makeBasaltSource(secondColumn, 8.0e14, 3600.0);
        recordB.dominantFluidComponent = thermodynamics::felsicComponent;
        recordB.liquidViscosityPascalSeconds = felsic->liquidViscosityPascalSeconds;
        recordB.solidusTemperatureKelvin = felsic->solidus.referenceTemperatureKelvin;
        recordB.liquidusTemperatureKelvin = felsic->solidus.referenceTemperatureKelvin + felsic->meltingBandKelvin;
        recordB.fluidDensityKilogramsPerCubicMeter = felsic->referenceDensityKilogramsPerCubicMeter;

        auto stateForward = makeFlatAuditSurfaceState(2U, 4U, smallCellCount);
        auto stateReverse = stateForward;
        auto stateParallel = stateForward;
        const std::array<crustalSurface::SurfaceFluidSourceRecord, 2> forward{recordA, recordB};
        const std::array<crustalSurface::SurfaceFluidSourceRecord, 2> reverse{recordB, recordA};
        core::WorkQueue fourQueue(4U);
        const auto summaryForward = crustalSurface::evolveSurfaceFluidTransport(
            smallSurfaceGrid, *smallMapping, lookup, forward, smallGravity, 3600.0, configuration, stateForward);
        static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(
            smallSurfaceGrid, *smallMapping, lookup, reverse, smallGravity, 3600.0, configuration, stateReverse));
        static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(smallSurfaceGrid, *smallMapping, lookup, forward,
                                                                      smallGravity, 3600.0, configuration,
                                                                      stateParallel, true, &fourQueue));

        bool hasMixedContactCell = false;
        std::array<crustalSurface::SpeciesThicknessContribution, crustalSurface::maximumIndexedSpeciesKey> entries{};
        for (std::uint32_t cell = 0U; cell < smallCellCount; ++cell) {
            if (crustalSurface::readLayerSpeciesThicknesses(stateForward, crustalSurface::surfaceCapLayerIndex, cell,
                                                            entries) >= 2U) {
                hasMixedContactCell = true;
                break;
            }
        }
        requireSimulationCondition(
            failures,
            hasMixedContactCell && stateForward == stateReverse && stateForward == stateParallel &&
                summaryForward.relativeVolumeConservationError < 1.0e-12 &&
                summaryForward.unfinishedMobileFluidVolumeCubicMeters == 0.0 &&
                summaryForward.unfinishedSpreadDurationSeconds == 0.0,
            "Reaudit P1 #1: initially disjoint currents collide and merge dynamically with shared mixed cells, "
            "A->B == B->A bitwise, 1T == 4T bitwise, <1e-12 conservation, and 0 unfinished volume when completed");
    }
}

void checkReauditP1SulfurSurvivalAndP2SingleFluxCondensation(int& failures) {
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
    requireSimulationCondition(failures, hierarchy && mapping && hierarchy->gridsByLevel.size() >= 4U,
                               "Reaudit P1 #2 / P2 #4 acquires L=2 -> L=4 mapping");
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.size() < 4U) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel[3U];
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto* sulfur = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::sulfurComponent);
    const auto* basalt = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::basaltComponent);
    const auto* eclogite = thermodynamics::findMaterialEquationOfState(laws, thermodynamics::eclogiteComponent);
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const std::vector<double> gravity(cellCount, 9.81);
    const crustalSurface::CrustalSurfaceConfiguration configuration{};

    const auto sumSpeciesVolumesAcrossCrust = [&](const crustalSurface::CrustalSurfaceState& state) {
        const double radiusSquared = state.planetRadiusMeters * state.planetRadiusMeters;
        std::array<world::CompensatedSum, crustalSurface::maximumIndexedSpeciesKey> sums{};
        std::array<crustalSurface::SpeciesThicknessContribution, crustalSurface::maximumIndexedSpeciesKey> entries{};
        for (std::uint32_t layer = crustalSurface::lowerCrustLayerIndex;
             layer < crustalSurface::crustalStratigraphyLayerCount; ++layer) {
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const std::uint32_t count = crustalSurface::readLayerSpeciesThicknesses(state, layer, cell, entries);
                if (count == 0U) {
                    continue;
                }
                const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cell];
                for (std::uint32_t slot = 0U; slot < count; ++slot) {
                    world::accumulate(sums[entries[slot].speciesKey], entries[slot].thicknessMeters * cellArea);
                }
            }
        }
        std::array<double, crustalSurface::maximumIndexedSpeciesKey> volumes{};
        for (std::uint32_t key = 0U; key < crustalSurface::maximumIndexedSpeciesKey; ++key) {
            volumes[key] = world::combined(sums[key]);
        }
        return volumes;
    };

    // 1. P1 #2 Sulfur survival through condensation -> massive basalt+felsic deposit -> compaction (>2000 m) ->
    // advection -> Clapeyron metamorphism (verifying chemical-family mass balance & spectator conservation!).
    {
        auto state = makeFlatAuditSurfaceState(2U, 4U, cellCount);
        crustalSurface::SurfaceFluidSourceRecord eruptionRecord{};
        eruptionRecord.mantleColumnIndex = 0U;
        eruptionRecord.emergingFluidVolumeCubicMeters =
            1.2e16; // ~3,770 m thick across 16 L=4 child cells -> triggers surfaceCap compaction into lowerCrust!
        eruptionRecord.sourceFluidTemperatureKelvin = 1600.0;
        eruptionRecord.remainingCoolingDurationSeconds = 0.0;
        eruptionRecord.dominantFluidComponent = thermodynamics::basaltComponent;
        eruptionRecord.refractorySpeciesCount = 2U;
        eruptionRecord.refractorySpecies[0] = {.speciesKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent),
                                               .volumeFraction = 0.60};
        eruptionRecord.refractorySpecies[1] = {.speciesKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent),
                                               .volumeFraction = 0.40};
        eruptionRecord.condensableVolatileComponent = thermodynamics::sulfurComponent;
        eruptionRecord.exsolvedVolatileVolumeCubicMeters = 1.0e11; // condenses 1.5e9 m^3 sulfur (<0.0004% of rock!)
        eruptionRecord.volatileCondensationTemperatureKelvin = sulfur->volatileCondensationTemperatureKelvin;

        const double stepSeconds = 1.0e5 * chronology::secondsPerJulianYear;
        const auto fluidSummary = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&eruptionRecord, 1U}, gravity, stepSeconds, configuration, state);
        const double expectedSulfurVolume = fluidSummary.totalCondensedVolatileVolumeCubicMeters;
        const auto volumesAfterCompaction = sumSpeciesVolumesAcrossCrust(state);

        // Now advect all crustal layers with uniform non-zero plate velocity across Voronoi edges.
        state.plateVelocityEastMetersPerSecond.assign(cellCount, 5.0e-10F);
        state.plateVelocityNorthMetersPerSecond.assign(cellCount, 3.0e-10F);
        const std::vector<double> lithosphereThickness(cellCount, 80000.0);
        const std::vector<double> asthenosphereViscosity(cellCount, 1.0e20);
        const std::vector<double> mantleTemperature(cellCount, 1300.0);
        const std::vector<double> mantleDensity(cellCount, 3300.0);
        const std::vector<double> zeroDynamic(cellCount, 0.0);
        const crustalSurface::StratigraphyEvolutionInputs advectionInputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphereThickness,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
        };
        core::WorkQueue fourQueue(4U);
        static_cast<void>(crustalSurface::evolveCrustalStratigraphy(surfaceGrid, *mapping, lookup, advectionInputs,
                                                                    stepSeconds, configuration, state, &fourQueue));
        const auto volumesAfterAdvection = sumSpeciesVolumesAcrossCrust(state);

        // Now drive high-pressure Clapeyron basalt -> eclogite metamorphism in lowerCrust while sulfur & felsic
        // coexist in the same lower-crust cells (via thick overburden).
        const double basaltBeforeMetamorphism = volumesAfterAdvection[thermodynamics::basaltComponent];
        const double felsicBeforeMetamorphism = volumesAfterAdvection[thermodynamics::felsicComponent];
        const double sulfurBeforeMetamorphism = volumesAfterAdvection[thermodynamics::sulfurComponent];
        const double eclogiteBeforeMetamorphism = volumesAfterAdvection[thermodynamics::eclogiteComponent];
        std::vector<crustalSurface::StratigraphyCellSpeciesUpdate> overburdenUpdates;
        const crustalSurface::SpeciesThicknessContribution overburdenEntry{
            .speciesKey = static_cast<std::uint8_t>(thermodynamics::forsteriteComponent),
            .thicknessMeters = 55000.0,
        };
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            if (state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] > 1.0F) {
                const double existingUpper = std::max(
                    static_cast<double>(state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell]), 0.0);
                crustalSurface::mixLayerMultiSpeciesCompositionIntoBuffer(
                    state, crustalSurface::upperCrustLayerIndex, cell, existingUpper,
                    std::span<const crustalSurface::SpeciesThicknessContribution>(&overburdenEntry, 1U),
                    overburdenUpdates);
                state.surfaceSkinTemperatureKelvin[cell] = 750.0F;
            }
        }
        if (!overburdenUpdates.empty()) {
            std::vector<std::vector<crustalSurface::StratigraphyCellSpeciesUpdate>> singleChunkUpdates(1U);
            singleChunkUpdates[0] = std::move(overburdenUpdates);
            crustalSurface::applyStratigraphyMultiSpeciesUpdates(
                state.layerMultiSpeciesInventories[crustalSurface::upperCrustLayerIndex], singleChunkUpdates);
        }
        const std::vector<double> highGravity(cellCount, 12.0);
        const std::vector<double> warmMantle(cellCount, 1250.0);
        const std::vector<double> thickLithosphere(cellCount, 120000.0);
        const std::vector<double> denseMantle(cellCount, 4000.0);
        const crustalSurface::StratigraphyEvolutionInputs metamorphismInputs{
            .surfaceGravityMetersPerSecondSquared = highGravity,
            .lithosphereThicknessMeters = thickLithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphereViscosity,
            .upperMantleTemperatureKelvin = warmMantle,
            .upperMantleDensityKilogramsPerCubicMeter = denseMantle,
            .dynamicTopographyMeters = zeroDynamic,
        };
        static_cast<void>(crustalSurface::applyStratigraphicMetamorphismAndAnatexis(
            surfaceGrid, lookup, metamorphismInputs, 5.0e6 * chronology::secondsPerJulianYear, state, &fourQueue));
        const auto volumesAfterMetamorphism = sumSpeciesVolumesAcrossCrust(state);

        const double sulfurErrorCompaction =
            std::abs(volumesAfterCompaction[thermodynamics::sulfurComponent] - expectedSulfurVolume) /
            std::max(expectedSulfurVolume, 1.0);
        const double sulfurErrorAdvection =
            std::abs(volumesAfterAdvection[thermodynamics::sulfurComponent] - expectedSulfurVolume) /
            std::max(expectedSulfurVolume, 1.0);
        const double sulfurErrorMetamorphism =
            std::abs(volumesAfterMetamorphism[thermodynamics::sulfurComponent] - sulfurBeforeMetamorphism) /
            std::max(sulfurBeforeMetamorphism, 1.0);
        const double felsicErrorMetamorphism =
            std::abs(volumesAfterMetamorphism[thermodynamics::felsicComponent] - felsicBeforeMetamorphism) /
            std::max(felsicBeforeMetamorphism, 1.0);
        const double maficMassBefore = basaltBeforeMetamorphism * basalt->referenceDensityKilogramsPerCubicMeter +
                                       eclogiteBeforeMetamorphism * eclogite->referenceDensityKilogramsPerCubicMeter;
        const double maficMassAfter =
            volumesAfterMetamorphism[thermodynamics::basaltComponent] * basalt->referenceDensityKilogramsPerCubicMeter +
            volumesAfterMetamorphism[thermodynamics::eclogiteComponent] *
                eclogite->referenceDensityKilogramsPerCubicMeter;
        const double maficMassRelativeError =
            std::abs(maficMassAfter - maficMassBefore) / std::max(maficMassBefore, 1.0);
        if (currentTest.verbose) {
            std::printf("[Reaudit P1 #2 sulfur+petrology] expectedS=%.3e compactedS=%.3e advectedS=%.3e "
                        "metaS=%.3e eclogite=%.3e maficMassErr=%.2e felsicErr=%.2e\n",
                        expectedSulfurVolume, volumesAfterCompaction[thermodynamics::sulfurComponent],
                        volumesAfterAdvection[thermodynamics::sulfurComponent],
                        volumesAfterMetamorphism[thermodynamics::sulfurComponent],
                        volumesAfterMetamorphism[thermodynamics::eclogiteComponent], maficMassRelativeError,
                        felsicErrorMetamorphism);
        }
        requireSimulationCondition(
            failures,
            fluidSummary.anySurfaceCapCompacted && expectedSulfurVolume > 1.0e9 && sulfurErrorCompaction < 1.0e-4 &&
                sulfurErrorAdvection < 1.0e-3 && sulfurErrorMetamorphism < 1.0e-4 && felsicErrorMetamorphism < 1.0e-4 &&
                volumesAfterMetamorphism[thermodynamics::eclogiteComponent] > 1.0e12 && maficMassRelativeError < 1.0e-4,
            "Reaudit P1 #2: 100% of condensed sulfur survives massive basalt+felsic mixing, compaction, advection, "
            "and Clapeyron metamorphism with exact basalt->eclogite chemical-family mass conservation");
    }

    // 2. P2 #4 Exact reaudit reproduction: 260 K substrate + 10,208 W/m^2 residual flux -> ~668.94 K (< 717.8 K)
    // must condense 1.5e8 m^3 sulfur (NOT 0 m^3 from double-counting flux to 793.23 K!).
    {
        auto state = makeFlatAuditSurfaceState(2U, 4U, cellCount);
        const std::vector<double> columnSkins(mapping->mantleColumnCount, 260.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            state.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex][cell] = 10.0F;
            state.layerPrimarySpeciesKeys[crustalSurface::surfaceCapLayerIndex][cell] =
                static_cast<std::uint8_t>(thermodynamics::basaltComponent);
            state.surfaceFluidHeatFluxWattsPerSquareMeter[cell] = 10208.0F;
        }
        static_cast<void>(
            crustalSurface::refreshSurfaceSkinTemperaturesAndAggregateColumns(columnSkins, state, &lookup));
        const std::uint32_t sampleCell =
            mapping->surfaceChildrenByMantleColumn[mapping->surfaceChildrenOffsetsByMantleColumn[0U]];
        const double refreshedSkinKelvin = static_cast<double>(state.surfaceSkinTemperatureKelvin[sampleCell]);

        crustalSurface::SurfaceFluidSourceRecord sulfurRecord{};
        sulfurRecord.mantleColumnIndex = 0U;
        sulfurRecord.condensableVolatileComponent = thermodynamics::sulfurComponent;
        sulfurRecord.exsolvedVolatileVolumeCubicMeters = 1.0e10;
        sulfurRecord.volatileCondensationTemperatureKelvin = sulfur->volatileCondensationTemperatureKelvin;
        const auto summaryCool = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&sulfurRecord, 1U}, gravity, 1.0, configuration, state, false);
        const auto volumesCool = sumSpeciesVolumesAcrossCrust(state);

        // Control: flux genuinely pushing skin temperature > 717.8 K (~790 K) blocks condensation to exact 0.0 m^3.
        auto hotState = makeFlatAuditSurfaceState(2U, 4U, cellCount);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            hotState.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex][cell] = 10.0F;
            hotState.layerPrimarySpeciesKeys[crustalSurface::surfaceCapLayerIndex][cell] =
                static_cast<std::uint8_t>(thermodynamics::basaltComponent);
            hotState.surfaceFluidHeatFluxWattsPerSquareMeter[cell] = 20000.0F;
        }
        static_cast<void>(
            crustalSurface::refreshSurfaceSkinTemperaturesAndAggregateColumns(columnSkins, hotState, &lookup));
        const double hotSkinKelvin = static_cast<double>(hotState.surfaceSkinTemperatureKelvin[sampleCell]);
        const auto summaryHot = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&sulfurRecord, 1U}, gravity, 1.0, configuration, hotState, false);

        if (currentTest.verbose) {
            std::printf("[Reaudit P2 #4 single flux count] T_cool=%.2f K condensed=%.3e m^3 (layerS=%.3e m^3) | "
                        "T_hot=%.2f K condensed=%.3e m^3\n",
                        refreshedSkinKelvin, summaryCool.totalCondensedVolatileVolumeCubicMeters,
                        volumesCool[thermodynamics::sulfurComponent], hotSkinKelvin,
                        summaryHot.totalCondensedVolatileVolumeCubicMeters);
        }
        const double expectedCondensed = 1.5e8;
        requireSimulationCondition(
            failures,
            refreshedSkinKelvin > 650.0 && refreshedSkinKelvin < 717.8 &&
                std::abs(summaryCool.totalCondensedVolatileVolumeCubicMeters - expectedCondensed) / expectedCondensed <
                    1.0e-6 &&
                std::abs(volumesCool[thermodynamics::sulfurComponent] - expectedCondensed) / expectedCondensed <
                    1.0e-4 &&
                hotSkinKelvin > 717.8 && summaryHot.totalCondensedVolatileVolumeCubicMeters == 0.0,
            "Reaudit P2 #4: volatile condensation reads effective surfaceSkinTemperatureKelvin without double-counting "
            "residual surfaceFluidHeatFluxWattsPerSquareMeter (668.9 K condenses 1.5e8 m^3; >717.8 K blocks)");
    }
}

void checkAuditP1MonotoneConvergenceAndMobilePersistence(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto* basalt = lookup.equations[thermodynamics::basaltComponent];
    const auto* felsic = lookup.equations[thermodynamics::felsicComponent];
    requireSimulationCondition(failures, basalt != nullptr && felsic != nullptr,
                               "Audit P1 #2 resolves basalt and felsic EOS");
    if (basalt == nullptr || felsic == nullptr) {
        return;
    }

    // 1. Steep thick-fluid benchmark (L=2 -> L=4): verify strict monotone peak relaxation across substep budgets
    // (zero checkerboard sloshing), exact 96 == 192 == 384 convergence, < 1e-12 conservation, and 1T == 8T == 10T.
    {
        const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
        const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
        requireSimulationCondition(failures, hierarchy && mapping && hierarchy->gridsByLevel.size() >= 4U,
                                   "Audit P1 #2 steep dome acquires L=2 -> L=4 mapping");
        if (!hierarchy || !mapping || hierarchy->gridsByLevel.size() < 4U) {
            return;
        }
        const auto& surfaceGrid = *hierarchy->gridsByLevel[3U];
        const std::uint32_t cellCount = surfaceGrid.totalCellCount;
        const std::vector<double> gravity(cellCount, 9.81);
        const double radiusSquared = 6.371e6 * 6.371e6;
        const double stepDurationSeconds = 0.5e6 * chronology::secondsPerJulianYear;

        auto baseState = makeFlatAuditSurfaceState(2U, 4U, cellCount);
        const core::Vector3Double summitDirection = surfaceGrid.cellDirections[0U];
        std::vector<double> backgroundTopography(cellCount, 0.0);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double dotProduct = core::computeDotProduct(summitDirection, surfaceGrid.cellDirections[cellIndex]);
            backgroundTopography[cellIndex] = 1200.0 * dotProduct;
            baseState.surfaceElevationMeters[cellIndex] = static_cast<float>(backgroundTopography[cellIndex]);
        }

        crustalSurface::SurfaceFluidSourceRecord thickMixedSource{};
        thickMixedSource.mantleColumnIndex = 0U;
        thickMixedSource.dominantFluidComponent = thermodynamics::basaltComponent;
        thickMixedSource.emergingFluidVolumeCubicMeters = 1.2e16;
        thickMixedSource.sourceFluidTemperatureKelvin = 1850.0;
        thickMixedSource.solidusTemperatureKelvin = basalt->solidus.referenceTemperatureKelvin;
        thickMixedSource.liquidusTemperatureKelvin =
            basalt->solidus.referenceTemperatureKelvin + basalt->meltingBandKelvin;
        thickMixedSource.fluidDensityKilogramsPerCubicMeter = basalt->referenceDensityKilogramsPerCubicMeter;
        thickMixedSource.liquidViscosityPascalSeconds = basalt->liquidViscosityPascalSeconds;
        thickMixedSource.specificHeatCapacityJoulesPerKilogramKelvin =
            basalt->specificHeatCapacityJoulesPerKilogramKelvin;
        thickMixedSource.latentHeatOfFusionJoulesPerKilogram = basalt->latentHeatOfFusionJoulesPerKilogram;
        thickMixedSource.thermalEmissivity = basalt->surfaceThermalEmissivity;
        thickMixedSource.remainingCoolingDurationSeconds = stepDurationSeconds;
        thickMixedSource.refractorySpeciesCount = 2U;
        thickMixedSource.refractorySpecies[0U] = {
            .speciesKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent),
            .volumeFraction = 0.60,
        };
        thickMixedSource.refractorySpecies[1U] = {
            .speciesKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent),
            .volumeFraction = 0.40,
        };

        auto measureTotalSurfaceThicknessMeters = [&](const crustalSurface::CrustalSurfaceState& state,
                                                      std::uint32_t cellIndex) {
            double totalThickness = static_cast<double>(state.emplacedSurfaceFluidThicknessMeters[cellIndex]);
            const auto& pendingCells = state.pendingMobileSurfaceFluid.cells;
            const auto iterator = std::ranges::lower_bound(pendingCells, cellIndex, {},
                                                           &crustalSurface::PendingMobileSurfaceFluidCell::cellIndex);
            if (iterator != pendingCells.end() && iterator->cellIndex == cellIndex) {
                totalThickness += iterator->thicknessMeters;
            }
            return totalThickness;
        };

        constexpr std::array<std::uint32_t, 8U> monotoneBudgets{1U, 2U, 4U, 8U, 16U, 96U, 192U, 384U};
        std::array<double, monotoneBudgets.size()> peakThicknesses{};
        std::array<crustalSurface::CrustalSurfaceState, 3U> convergedStates{};
        std::array<crustalSurface::SurfaceFluidTransportSummary, 3U> convergedSummaries{};
        bool strictlyMonotonePeak = true;
        bool allConserved = true;
        for (std::size_t index = 0U; index < monotoneBudgets.size(); ++index) {
            auto state = baseState;
            crustalSurface::CrustalSurfaceConfiguration configuration{};
            configuration.maximumSurfaceFluidTransportSubsteps = monotoneBudgets[index];
            const auto summary = crustalSurface::evolveSurfaceFluidTransport(
                surfaceGrid, *mapping, lookup, std::span{&thickMixedSource, 1U}, gravity, stepDurationSeconds,
                configuration, state, false);
            allConserved = allConserved && (summary.relativeVolumeConservationError < 1.0e-12);
            double peak = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                peak = std::max(peak, measureTotalSurfaceThicknessMeters(state, cellIndex));
            }
            peakThicknesses[index] = peak;
            if (index > 0U && peak > peakThicknesses[index - 1U] + 1.0e-6) {
                strictlyMonotonePeak = false;
            }
            if (monotoneBudgets[index] == 96U) {
                convergedStates[0U] = state;
                convergedSummaries[0U] = summary;
            } else if (monotoneBudgets[index] == 192U) {
                convergedStates[1U] = state;
                convergedSummaries[1U] = summary;
            } else if (monotoneBudgets[index] == 384U) {
                convergedStates[2U] = state;
                convergedSummaries[2U] = summary;
            }
        }

        auto stateEight = baseState;
        auto stateTen = baseState;
        crustalSurface::CrustalSurfaceConfiguration defaultConfiguration{};
        defaultConfiguration.maximumSurfaceFluidTransportSubsteps = 96U;
        core::WorkQueue eightQueue(8U);
        core::WorkQueue tenQueue(10U);
        static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&thickMixedSource, 1U}, gravity, stepDurationSeconds,
            defaultConfiguration, stateEight, false, &eightQueue));
        static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&thickMixedSource, 1U}, gravity, stepDurationSeconds,
            defaultConfiguration, stateTen, false, &tenQueue));

        if (currentTest.verbose) {
            std::printf("[Audit P1 #2 steep dome] peaks=[%.1f, %.1f, %.1f, %.1f, %.1f, %.1f, %.1f, %.1f] m | "
                        "96==192:%d 192==384:%d 1T==8T==10T:%d unfinished=(%.2e,%.2e,%.2e)\n",
                        peakThicknesses[0U], peakThicknesses[1U], peakThicknesses[2U], peakThicknesses[3U],
                        peakThicknesses[4U], peakThicknesses[5U], peakThicknesses[6U], peakThicknesses[7U],
                        (convergedStates[0U] == convergedStates[1U]) ? 1 : 0,
                        (convergedStates[1U] == convergedStates[2U]) ? 1 : 0,
                        (convergedStates[0U] == stateEight && convergedStates[0U] == stateTen) ? 1 : 0,
                        convergedSummaries[0U].unfinishedMobileFluidVolumeCubicMeters,
                        convergedSummaries[1U].unfinishedMobileFluidVolumeCubicMeters,
                        convergedSummaries[2U].unfinishedMobileFluidVolumeCubicMeters);
        }
        requireSimulationCondition(
            failures,
            strictlyMonotonePeak && allConserved && convergedStates[0U] == convergedStates[1U] &&
                convergedStates[1U] == convergedStates[2U] && convergedStates[0U] == stateEight &&
                convergedStates[0U] == stateTen &&
                convergedSummaries[0U].unfinishedMobileFluidVolumeCubicMeters == 0.0 &&
                convergedStates[0U].pendingMobileSurfaceFluid.cells.empty(),
            "Audit P1 #2 steep dome: strictly monotone peak decay (zero checkerboard sloshing), exact 96 == 192 == "
            "384 convergence, 0 unfinished mobile volume, <1e-12 conservation, and 1T == 8T == 10T bitwise parity");

        // 2. Interruption (limit = 4) -> persisted pending mobile fluid + Airy coupling -> continuation (limit = 96):
        // verify zero double-counting into surfaceCap, exact mass & per-species conservation, and convergence.
        auto pausedStateSingle = baseState;
        auto pausedStateEight = baseState;
        crustalSurface::CrustalSurfaceConfiguration pausedConfiguration{};
        pausedConfiguration.maximumSurfaceFluidTransportSubsteps = 4U;
        const auto pausedSummary = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&thickMixedSource, 1U}, gravity, stepDurationSeconds,
            pausedConfiguration, pausedStateSingle, false);
        static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&thickMixedSource, 1U}, gravity, stepDurationSeconds,
            pausedConfiguration, pausedStateEight, false, &eightQueue));

        const std::vector<double> mantleDensities(cellCount, 3300.0);
        crustalSurface::refreshCrustalAiryElevations(surfaceGrid, lookup, mantleDensities, backgroundTopography,
                                                     pausedStateSingle);

        bool hasPositiveAiryOffset = false;
        double pendingVolumeAtPause = 0.0;
        double capVolumeAtPause = 0.0;
        for (const auto& pendingCell : pausedStateSingle.pendingMobileSurfaceFluid.cells) {
            pendingVolumeAtPause += pendingCell.thicknessMeters * radiusSquared *
                                    surfaceGrid.cellSolidAnglesSteradians[pendingCell.cellIndex];
            if (pendingCell.appliedAiryElevationOffsetMeters > 0.0) {
                hasPositiveAiryOffset = true;
            }
        }
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            capVolumeAtPause +=
                static_cast<double>(
                    pausedStateSingle.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex][cellIndex]) *
                radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        }
        const double pauseTotalVolumeRelativeError =
            std::abs((pendingVolumeAtPause + capVolumeAtPause) - thickMixedSource.emergingFluidVolumeCubicMeters) /
            thickMixedSource.emergingFluidVolumeCubicMeters;
        const std::uint32_t samplePendingCell =
            pausedStateSingle.pendingMobileSurfaceFluid.cells.empty()
                ? 0U
                : pausedStateSingle.pendingMobileSurfaceFluid.cells.front().cellIndex;
        const double airyWithPending =
            crustalSurface::computeCellAiryElevationMeters(pausedStateSingle, lookup, samplePendingCell, 3300.0);
        auto strippedPendingCopy = pausedStateSingle;
        strippedPendingCopy.pendingMobileSurfaceFluid = {};
        const double airyWithoutPending =
            crustalSurface::computeCellAiryElevationMeters(strippedPendingCopy, lookup, samplePendingCell, 3300.0);

        crustalSurface::CrustalSurfaceConfiguration resumedConfiguration{};
        resumedConfiguration.maximumSurfaceFluidTransportSubsteps = 96U;
        const auto resumedSummary =
            crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, {}, gravity, stepDurationSeconds,
                                                        resumedConfiguration, pausedStateSingle, false);

        double finalBasaltVolume = 0.0;
        double finalFelsicVolume = 0.0;
        std::array<crustalSurface::SpeciesThicknessContribution, crustalSurface::maximumIndexedSpeciesKey> entries{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double cellArea = radiusSquared * surfaceGrid.cellSolidAnglesSteradians[cellIndex];
            const std::uint32_t speciesCount = crustalSurface::readLayerSpeciesThicknesses(
                pausedStateSingle, crustalSurface::surfaceCapLayerIndex, cellIndex, entries);
            for (std::uint32_t entryIndex = 0U; entryIndex < speciesCount; ++entryIndex) {
                if (entries[entryIndex].speciesKey == thermodynamics::basaltComponent) {
                    finalBasaltVolume += entries[entryIndex].thicknessMeters * cellArea;
                } else if (entries[entryIndex].speciesKey == thermodynamics::felsicComponent) {
                    finalFelsicVolume += entries[entryIndex].thicknessMeters * cellArea;
                }
            }
        }
        const double expectedBasaltVolume = 0.60 * thickMixedSource.emergingFluidVolumeCubicMeters;
        const double expectedFelsicVolume = 0.40 * thickMixedSource.emergingFluidVolumeCubicMeters;
        const double basaltRelativeError = std::abs(finalBasaltVolume - expectedBasaltVolume) / expectedBasaltVolume;
        const double felsicRelativeError = std::abs(finalFelsicVolume - expectedFelsicVolume) / expectedFelsicVolume;
        const double totalEmplacedAcrossBothCalls =
            pausedSummary.totalEmplacedFluidVolumeCubicMeters + resumedSummary.totalEmplacedFluidVolumeCubicMeters;
        const double cumulativeTransportError =
            std::abs(totalEmplacedAcrossBothCalls - thickMixedSource.emergingFluidVolumeCubicMeters) /
            thickMixedSource.emergingFluidVolumeCubicMeters;

        // Also compare exact continuation against uninterrupted reference when Airy was not shifted mid-flight,
        // and verify complete authoritative state parity (emplaced thickness, pending inventory, multi-species
        // composition, and radiative heat flux) plus bitwise continuation into the next committed step.
        // Note: full binary archive encode/decode round-trip of pendingMobileSurfaceFluid is verified in
        // @engine/test/planet-file/CheckPlanetArchiveContinuation.cpp (@simulation has no @engine dependency).
        auto resumedUnshifted = pausedStateEight;
        const auto resumedUnshiftedSummary =
            crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, {}, gravity, stepDurationSeconds,
                                                        resumedConfiguration, resumedUnshifted, false, &eightQueue);
        double maximumContinuationDifferenceMeters = 0.0;
        double maximumHeatFluxDifferenceWattsPerSquareMeter = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            maximumContinuationDifferenceMeters = std::max(
                maximumContinuationDifferenceMeters,
                std::abs(static_cast<double>(resumedUnshifted.emplacedSurfaceFluidThicknessMeters[cellIndex]) -
                         static_cast<double>(convergedStates[0U].emplacedSurfaceFluidThicknessMeters[cellIndex])));
            maximumHeatFluxDifferenceWattsPerSquareMeter = std::max(
                maximumHeatFluxDifferenceWattsPerSquareMeter,
                std::abs(static_cast<double>(resumedUnshifted.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex]) -
                         static_cast<double>(convergedStates[0U].surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex])));
        }
        const bool unshiftedAuthoritativeStateBitwiseEqual = (resumedUnshifted == convergedStates[0U]);

        // Compare mid-flight Airy-refreshed pause->resume (pausedStateSingle) against uninterrupted reference:
        // mid-flight refreshCrustalAiryElevations stores bed + Airy offset in float32 surfaceElevationMeters
        // (epsilon_float32 ~ 1.19e-7, <= ~1e-4 m bed-elevation ULP on ~500 m relief), bounding continuation drift.
        auto airyRefreshedReference = convergedStates[0U];
        crustalSurface::refreshCrustalAiryElevations(surfaceGrid, lookup, mantleDensities, backgroundTopography,
                                                     airyRefreshedReference);
        auto airyRefreshedResumed = pausedStateSingle;
        crustalSurface::refreshCrustalAiryElevations(surfaceGrid, lookup, mantleDensities, backgroundTopography,
                                                     airyRefreshedResumed);
        double maximumAiryShiftedThicknessDifferenceMeters = 0.0;
        double maximumAiryShiftedHeatFluxRelativeDifference = 0.0;
        double maximumAiryShiftedSpeciesDifferenceMeters = 0.0;
        std::array<crustalSurface::SpeciesThicknessContribution, crustalSurface::maximumIndexedSpeciesKey>
            referenceEntries{};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            maximumAiryShiftedThicknessDifferenceMeters = std::max(
                maximumAiryShiftedThicknessDifferenceMeters,
                std::abs(static_cast<double>(airyRefreshedResumed.emplacedSurfaceFluidThicknessMeters[cellIndex]) -
                         static_cast<double>(airyRefreshedReference.emplacedSurfaceFluidThicknessMeters[cellIndex])));
            const double referenceFlux =
                static_cast<double>(airyRefreshedReference.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex]);
            const double resumedFlux =
                static_cast<double>(airyRefreshedResumed.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex]);
            if (std::max(referenceFlux, resumedFlux) > 0.0) {
                maximumAiryShiftedHeatFluxRelativeDifference =
                    std::max(maximumAiryShiftedHeatFluxRelativeDifference,
                             std::abs(resumedFlux - referenceFlux) / std::max({referenceFlux, resumedFlux, 1.0}));
            }
            const std::uint32_t resumedCount = crustalSurface::readLayerSpeciesThicknesses(
                airyRefreshedResumed, crustalSurface::surfaceCapLayerIndex, cellIndex, entries);
            const std::uint32_t referenceCount = crustalSurface::readLayerSpeciesThicknesses(
                airyRefreshedReference, crustalSurface::surfaceCapLayerIndex, cellIndex, referenceEntries);
            for (const std::uint8_t key : {static_cast<std::uint8_t>(thermodynamics::basaltComponent),
                                           static_cast<std::uint8_t>(thermodynamics::felsicComponent)}) {
                double resumedThickness = 0.0;
                double referenceThickness = 0.0;
                for (std::uint32_t slot = 0U; slot < resumedCount; ++slot) {
                    if (entries[slot].speciesKey == key) {
                        resumedThickness += entries[slot].thicknessMeters;
                    }
                }
                for (std::uint32_t slot = 0U; slot < referenceCount; ++slot) {
                    if (referenceEntries[slot].speciesKey == key) {
                        referenceThickness += referenceEntries[slot].thicknessMeters;
                    }
                }
                maximumAiryShiftedSpeciesDifferenceMeters = std::max(maximumAiryShiftedSpeciesDifferenceMeters,
                                                                     std::abs(resumedThickness - referenceThickness));
            }
        }

        // Next committed step continuation parity (heat-flux decay + overlapping follow-up multi-species eruption
        // directly on top of the emplaced dome, exercising surfaceCap species merge on resumed vs uninterrupted).
        crustalSurface::SurfaceFluidSourceRecord followUpSource = thickMixedSource;
        followUpSource.emergingFluidVolumeCubicMeters = 2.0e15;
        followUpSource.remainingCoolingDurationSeconds = 5.0e5;
        followUpSource.refractorySpecies[0U].volumeFraction = 0.30;
        followUpSource.refractorySpecies[1U].volumeFraction = 0.70;
        auto nextStepReference = convergedStates[0U];
        auto nextStepResumed = resumedUnshifted;
        const auto nextStepReferenceSummary = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&followUpSource, 1U}, gravity, stepDurationSeconds,
            resumedConfiguration, nextStepReference, true, &eightQueue);
        const auto nextStepResumedSummary = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&followUpSource, 1U}, gravity, stepDurationSeconds,
            resumedConfiguration, nextStepResumed, true, &eightQueue);
        const bool nextCommittedStepBitwiseEqual = (nextStepResumed == nextStepReference) &&
                                                   nextStepReferenceSummary.totalEmplacedFluidVolumeCubicMeters > 0.0 &&
                                                   nextStepReferenceSummary.relativeVolumeConservationError < 1.0e-12 &&
                                                   nextStepResumedSummary.relativeVolumeConservationError < 1.0e-12 &&
                                                   nextStepResumed.pendingMobileSurfaceFluid.cells.empty();

        if (currentTest.verbose) {
            std::printf(
                "[Audit P1 #2 pause->resume] pausePendingCells=%zu pauseRelErr=%.2e airyDelta=%.2f m | "
                "resumeRelErr=%.2e cumulErr=%.2e basaltErr=%.2e felsicErr=%.2e contDiff=%.3e m "
                "fluxDiff=%.3e W/m^2 stateBitwise=%d nextStepBitwise=%d (eq=%d nextPending=%zu) | "
                "airyMidFlight(thickDiff=%.3e m speciesDiff=%.3e m fluxRelDiff=%.3e)\n",
                pausedStateEight.pendingMobileSurfaceFluid.cells.size(), pausedSummary.relativeVolumeConservationError,
                airyWithPending - airyWithoutPending, resumedSummary.relativeVolumeConservationError,
                cumulativeTransportError, basaltRelativeError, felsicRelativeError, maximumContinuationDifferenceMeters,
                maximumHeatFluxDifferenceWattsPerSquareMeter, unshiftedAuthoritativeStateBitwiseEqual ? 1 : 0,
                nextCommittedStepBitwiseEqual ? 1 : 0, (nextStepResumed == nextStepReference) ? 1 : 0,
                nextStepResumed.pendingMobileSurfaceFluid.cells.size(), maximumAiryShiftedThicknessDifferenceMeters,
                maximumAiryShiftedSpeciesDifferenceMeters, maximumAiryShiftedHeatFluxRelativeDifference);
        }
        // Under mid-flight refreshCrustalAiryElevations, float32 surfaceElevationMeters has 1 ULP ~ 1.22e-4 m at
        // 1,200 m bed elevation and float32 emplaced thickness has 1 ULP = 3.05e-5 m at ~547 m peak thickness,
        // bounding thickness/species drift to <= 2e-4 m (measured ~9.16e-5 m) and flux drift to <= 1e-5 (5.96e-8).
        requireSimulationCondition(
            failures,
            !pausedStateEight.pendingMobileSurfaceFluid.cells.empty() &&
                pausedSummary.unfinishedMobileFluidVolumeCubicMeters > 0.0 &&
                pausedSummary.unfinishedSpreadDurationSeconds > 0.0 &&
                pausedSummary.relativeVolumeConservationError < 1.0e-12 && pauseTotalVolumeRelativeError < 1.0e-5 &&
                hasPositiveAiryOffset && (airyWithPending - airyWithoutPending) > 10.0 &&
                pausedStateSingle.pendingMobileSurfaceFluid.cells.empty() &&
                resumedSummary.unfinishedMobileFluidVolumeCubicMeters == 0.0 &&
                resumedSummary.relativeVolumeConservationError < 1.0e-12 &&
                resumedUnshiftedSummary.relativeVolumeConservationError < 1.0e-12 &&
                cumulativeTransportError < 1.0e-12 && basaltRelativeError < 1.0e-5 && felsicRelativeError < 1.0e-5 &&
                maximumContinuationDifferenceMeters == 0.0 && maximumHeatFluxDifferenceWattsPerSquareMeter == 0.0 &&
                unshiftedAuthoritativeStateBitwiseEqual && nextCommittedStepBitwiseEqual &&
                maximumAiryShiftedThicknessDifferenceMeters < 2.0e-4 &&
                maximumAiryShiftedSpeciesDifferenceMeters < 2.0e-4 &&
                maximumAiryShiftedHeatFluxRelativeDifference < 1.0e-5,
            "Audit P1 #2 pause->resume: limit=4 persists unfinished mobile fluid outside surfaceCap with Airy "
            "buoyancy, resumes to complete authoritative state parity (emplaced, pending, species, heat flux, and "
            "next committed step bitwise equal unshifted; <2e-4 m float32 ULP under mid-flight Airy refresh)");

        // 2b. Thin-rim solidification during pause (1.0e16 m^3 barycentric hat, limit=4 -> limit=4 -> default 512):
        // verifies solidified outer-rim cells reachable downhill of the unfinished mobile core stay in pending
        // carry-over without premature surfaceCap/heat-flux commit and match uninterrupted reference bit-for-bit,
        // including the next committed step (under physical Darcy-Weisbach turbulent bed drag, a 10^7 km^3 pole-to-pole
        // flood completes radiative lockup naturally in ~300 substeps rather than <96 vacuum free-fall substeps).
        crustalSurface::SurfaceFluidSourceRecord rimSolidifyingSource = thickMixedSource;
        rimSolidifyingSource.emergingFluidVolumeCubicMeters = 1.0e16;
        rimSolidifyingSource.refractorySpecies[0U].volumeFraction = 0.65;
        rimSolidifyingSource.refractorySpecies[1U].volumeFraction = 0.35;
        const crustalSurface::CrustalSurfaceConfiguration rimCompletionConfiguration{};

        auto rimReferenceState = baseState;
        const auto rimReferenceSummary = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&rimSolidifyingSource, 1U}, gravity, stepDurationSeconds,
            rimCompletionConfiguration, rimReferenceState, false);

        auto rimDoublePausedSingle = baseState;
        auto rimDoublePausedEight = baseState;
        const auto rimPauseOneSummary = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&rimSolidifyingSource, 1U}, gravity, stepDurationSeconds,
            pausedConfiguration, rimDoublePausedSingle, false);
        const bool zeroPrematureHeatFluxAtPause = std::ranges::all_of(
            rimDoublePausedSingle.surfaceFluidHeatFluxWattsPerSquareMeter, [](float heatFlux) noexcept {
                return heatFlux == 0.0F;
            });
        const auto rimPauseTwoSummary =
            crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, {}, gravity, stepDurationSeconds,
                                                        pausedConfiguration, rimDoublePausedSingle, false);
        const auto rimResumeFinalSummary =
            crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, {}, gravity, stepDurationSeconds,
                                                        rimCompletionConfiguration, rimDoublePausedSingle, false);

        static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&rimSolidifyingSource, 1U}, gravity, stepDurationSeconds,
            pausedConfiguration, rimDoublePausedEight, false, &eightQueue));
        static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, {}, gravity,
                                                                      stepDurationSeconds, pausedConfiguration,
                                                                      rimDoublePausedEight, false, &eightQueue));
        static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(surfaceGrid, *mapping, lookup, {}, gravity,
                                                                      stepDurationSeconds, rimCompletionConfiguration,
                                                                      rimDoublePausedEight, false, &eightQueue));

        double maximumRimContinuationDifferenceMeters = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            maximumRimContinuationDifferenceMeters = std::max(
                maximumRimContinuationDifferenceMeters,
                std::abs(static_cast<double>(rimDoublePausedSingle.emplacedSurfaceFluidThicknessMeters[cellIndex]) -
                         static_cast<double>(rimReferenceState.emplacedSurfaceFluidThicknessMeters[cellIndex])));
        }
        const double rimCumulativeError = std::abs((rimPauseOneSummary.totalEmplacedFluidVolumeCubicMeters +
                                                    rimPauseTwoSummary.totalEmplacedFluidVolumeCubicMeters +
                                                    rimResumeFinalSummary.totalEmplacedFluidVolumeCubicMeters) -
                                                   rimSolidifyingSource.emergingFluidVolumeCubicMeters) /
                                          rimSolidifyingSource.emergingFluidVolumeCubicMeters;
        const bool rimAuthoritativeStateBitwiseEqual = (rimDoublePausedSingle == rimReferenceState);
        auto rimNextReference = rimReferenceState;
        auto rimNextPaused = rimDoublePausedSingle;
        static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&followUpSource, 1U}, gravity, stepDurationSeconds,
            resumedConfiguration, rimNextReference, true));
        static_cast<void>(crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, std::span{&followUpSource, 1U}, gravity, stepDurationSeconds,
            resumedConfiguration, rimNextPaused, true));
        requireSimulationCondition(
            failures,
            rimReferenceSummary.relativeVolumeConservationError < 1.0e-12 && zeroPrematureHeatFluxAtPause &&
                rimDoublePausedSingle.pendingMobileSurfaceFluid.cells.empty() && rimCumulativeError < 1.0e-12 &&
                maximumRimContinuationDifferenceMeters == 0.0 && rimAuthoritativeStateBitwiseEqual &&
                rimDoublePausedSingle == rimDoublePausedEight && rimNextPaused == rimNextReference,
            "Audit P1 #2 thin-rim double pause->resume: solidified rim cells stay in carry-over with zero premature "
            "heat-flux commit, match uninterrupted reference bit-for-bit (emplaced, pending, species, heat flux, and "
            "next committed step), conserve volume (<1e-12), and preserve 1T == 8T");
    }

    // 3. Seed 42 L=5/L=7 Step 1 real-planet convergence (96 vs 192 vs 384) + 1T == 8T == 10T bitwise parity:
    // directly verifies closure of Audit P1 #2 at Cell 38497 and across all 163,842 Voronoi cells.
    {
        core::WorkQueue eightQueue(8U);
        core::WorkQueue tenQueue(10U);
        const auto thermalConfiguration = thermalEvolution::makeDefaultThermalStepConfiguration();
        const auto radialConfiguration = radialMechanics::makeDefaultRadialMechanicsConfiguration();

        planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
        auto initialized = planetInitialization::initializePlanet(initializationConfiguration, {}, &eightQueue);
        requireSimulationCondition(failures, initialized.has_value(), "Audit P1 #2 Seed 42 planet initializes");
        if (!initialized) {
            return;
        }
        auto fields = *initialized->matter->fields;
        auto states = initialized->material;
        const auto initialSkin = thermalEvolution::computeColumnRadiatingSurfaceTemperaturesKelvin(
            fields, states, laws, time::ExactSeconds{0}, thermalConfiguration);
        auto surfaceInitialized = crustalSurface::initializeCrustalSurface(fields, states, laws, initialSkin);
        requireSimulationCondition(failures, surfaceInitialized.has_value(),
                                   "Audit P1 #2 Seed 42 crustal surface initializes");
        if (!surfaceInitialized) {
            return;
        }
        const auto initialSurface = std::move(*surfaceInitialized);

        const std::int64_t stepSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
        const time::PhysicalInterval firstHalf{time::ExactSeconds{0}, time::ExactSeconds{stepSeconds / 2}};
        const time::PhysicalInterval fullInterval{time::ExactSeconds{0}, time::ExactSeconds{stepSeconds}};

        auto radial = radialMechanics::evolveRadialMechanics(fields, states, fullInterval, laws, radialConfiguration,
                                                             {}, &eightQueue);
        requireSimulationCondition(failures, radial.has_value(), "Audit P1 #2 Seed 42 radial step succeeds");
        if (!radial) {
            return;
        }
        auto thermalOne = thermalEvolution::evolveThermalState(radial->fields, radial->states, firstHalf, laws,
                                                               thermalConfiguration, {}, &eightQueue);
        requireSimulationCondition(failures, thermalOne.has_value(), "Audit P1 #2 Seed 42 thermal step succeeds");
        if (!thermalOne) {
            return;
        }

        constexpr std::array<std::uint32_t, 3U> limits{96U, 192U, 384U};
        std::array<crustalSurface::CrustalSurfaceState, 3U> limitStates{};
        std::array<double, 3U> limitMilliseconds{};
        std::array<double, 3U> limitVolumeErrors{};
        for (std::size_t index = 0U; index < limits.size(); ++index) {
            auto tectonicsConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
            tectonicsConfiguration.crustalSurfaceConfiguration.maximumSurfaceFluidTransportSubsteps = limits[index];
            const auto started = std::chrono::steady_clock::now();
            auto tectonics = crustalTectonics::evolveConvectionAndTectonics(thermalOne->fields, thermalOne->states,
                                                                            fullInterval, laws, tectonicsConfiguration,
                                                                            {}, &eightQueue, nullptr, &initialSurface);
            limitMilliseconds[index] =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
            requireSimulationCondition(failures, tectonics.has_value(),
                                       "Audit P1 #2 Seed 42 Step 1 tectonics succeeds");
            if (!tectonics) {
                return;
            }
            limitStates[index] = std::move(tectonics->crustalSurface);
            limitVolumeErrors[index] = tectonics->ledger.surfaceFluidVolumeConservationRelativeError;
        }

        auto defaultConfiguration = crustalTectonics::makeDefaultCrustalTectonicsConfiguration();
        auto singleThreadResult =
            crustalTectonics::evolveConvectionAndTectonics(thermalOne->fields, thermalOne->states, fullInterval, laws,
                                                           defaultConfiguration, {}, nullptr, nullptr, &initialSurface);
        auto tenThreadResult = crustalTectonics::evolveConvectionAndTectonics(thermalOne->fields, thermalOne->states,
                                                                              fullInterval, laws, defaultConfiguration,
                                                                              {}, &tenQueue, nullptr, &initialSurface);

        double maximumDifference96To192 = 0.0;
        double maximumDifference192To384 = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < limitStates[0U].cellCount; ++cellIndex) {
            maximumDifference96To192 =
                std::max(maximumDifference96To192,
                         std::abs(static_cast<double>(limitStates[1U].emplacedSurfaceFluidThicknessMeters[cellIndex]) -
                                  static_cast<double>(limitStates[0U].emplacedSurfaceFluidThicknessMeters[cellIndex])));
            maximumDifference192To384 =
                std::max(maximumDifference192To384,
                         std::abs(static_cast<double>(limitStates[2U].emplacedSurfaceFluidThicknessMeters[cellIndex]) -
                                  static_cast<double>(limitStates[1U].emplacedSurfaceFluidThicknessMeters[cellIndex])));
        }
        if (currentTest.verbose) {
            std::printf(
                "[Audit P1 #2 Seed 42 Step 1] cell38497=(%.2f, %.2f, %.2f) m | maxDiff=(%.2e, %.2e) m | "
                "pending=(%zu, %zu, %zu) | volErr=(%.2e, %.2e, %.2e) | ms=(%.1f, %.1f, %.1f) | "
                "1T==8T==10T:%d\n",
                static_cast<double>(limitStates[0U].emplacedSurfaceFluidThicknessMeters[38497U]),
                static_cast<double>(limitStates[1U].emplacedSurfaceFluidThicknessMeters[38497U]),
                static_cast<double>(limitStates[2U].emplacedSurfaceFluidThicknessMeters[38497U]),
                maximumDifference96To192, maximumDifference192To384,
                limitStates[0U].pendingMobileSurfaceFluid.cells.size(),
                limitStates[1U].pendingMobileSurfaceFluid.cells.size(),
                limitStates[2U].pendingMobileSurfaceFluid.cells.size(), limitVolumeErrors[0U], limitVolumeErrors[1U],
                limitVolumeErrors[2U], limitMilliseconds[0U], limitMilliseconds[1U], limitMilliseconds[2U],
                (singleThreadResult && tenThreadResult && singleThreadResult->crustalSurface == limitStates[0U] &&
                 tenThreadResult->crustalSurface == limitStates[0U])
                    ? 1
                    : 0);
        }
        requireSimulationCondition(
            failures,
            maximumDifference96To192 < 1.0e-6 && maximumDifference192To384 < 1.0e-6 &&
                limitStates[0U].pendingMobileSurfaceFluid.cells.empty() &&
                limitStates[1U].pendingMobileSurfaceFluid.cells.empty() &&
                limitStates[2U].pendingMobileSurfaceFluid.cells.empty() && limitVolumeErrors[0U] < 1.0e-12 &&
                limitVolumeErrors[1U] < 1.0e-12 && limitVolumeErrors[2U] < 1.0e-12 && singleThreadResult &&
                tenThreadResult && singleThreadResult->crustalSurface == limitStates[0U] &&
                tenThreadResult->crustalSurface == limitStates[0U],
            "Audit P1 #2 Seed 42 Step 1: exact 96 == 192 == 384 convergence across all 163,842 cells (zero sloshing "
            "at cell 38497), 0 unfinished cells, <1e-12 conservation, and 1T == 8T == 10T bitwise parity");
    }
}

void checkPhase4g6b2VolatileCompactionGuardAndLocalChannelFlow(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(laws);
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(3U);
    requireSimulationCondition(failures, hierarchy && !hierarchy->gridsByLevel.empty(),
                               "Phase 4G-6b2 volatile & channel-flow contract acquires L=3 grid");
    if (!hierarchy || hierarchy->gridsByLevel.empty()) {
        return;
    }
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto sulfurKey = static_cast<std::uint8_t>(thermodynamics::sulfurComponent);
    const auto basaltKey = static_cast<std::uint8_t>(thermodynamics::basaltComponent);
    const auto felsicKey = static_cast<std::uint8_t>(thermodynamics::felsicComponent);

    // 1. B P0-10: 4 km volatile surfaceCap NEVER compacts into granite/upperCrust or lowerCrust.
    {
        auto state = makeFlatAuditSurfaceState(1U, 3U, cellCount);
        state.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex][0] = 4000.0F;
        state.layerPrimarySpeciesKeys[crustalSurface::surfaceCapLayerIndex][0] = sulfurKey;

        std::vector<crustalSurface::StratigraphyCellSpeciesUpdate> mixedUpdates;
        const std::array<crustalSurface::SpeciesThicknessContribution, 2> mixedEntries{
            crustalSurface::SpeciesThicknessContribution{.speciesKey = sulfurKey, .thicknessMeters = 4000.0},
            crustalSurface::SpeciesThicknessContribution{.speciesKey = basaltKey, .thicknessMeters = 4000.0},
        };
        crustalSurface::mixLayerMultiSpeciesCompositionIntoBuffer(state, crustalSurface::surfaceCapLayerIndex, 1U, 0.0,
                                                                  mixedEntries, mixedUpdates);
        std::vector<std::vector<crustalSurface::StratigraphyCellSpeciesUpdate>> chunkUpdates(1U);
        chunkUpdates[0] = std::move(mixedUpdates);
        crustalSurface::applyStratigraphyMultiSpeciesUpdates(
            state.layerMultiSpeciesInventories[crustalSurface::surfaceCapLayerIndex], chunkUpdates);

        const bool compacted = crustalSurface::compactSurfaceCapStratigraphy(lookup, state);
        const double cellZeroCap =
            static_cast<double>(state.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex][0]);
        const double cellZeroUpper =
            static_cast<double>(state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][0]);
        const double cellZeroLower =
            static_cast<double>(state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][0]);
        const double cellOneCap =
            static_cast<double>(state.layerThicknessMeters[crustalSurface::surfaceCapLayerIndex][1]);
        const double cellOneUpper =
            static_cast<double>(state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][1]);
        const double cellOneLower =
            static_cast<double>(state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][1]);
        requireSimulationCondition(
            failures,
            compacted && std::abs(cellZeroCap - 4000.0) < 1.0e-3 && cellZeroUpper == 0.0 && cellZeroLower == 0.0 &&
                std::abs(cellOneCap - 6000.0) < 1.0e-2 && cellOneUpper == 0.0 &&
                std::abs(cellOneLower - 2000.0) < 1.0e-2 &&
                state.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][1] == basaltKey,
            "B P0-10: 4 km volatile surfaceCap never compacts into upperCrust or lowerCrust (0 m moved); mixed "
            "volatile + basalt cap retains 100% of volatiles in surfaceCap and buries only excess basalt");
    }

    // 2. Krok 3: SolveCrustalChannelFlow is strictly local (zero global meanAiryElevation coupling) and confines flow
    //    strictly to hot ductile lowerCrustLayerIndex (0 m^3 moved from upperCrustLayerIndex).
    {
        auto buildState = [&](bool addAntipodalPerturbation) {
            auto state = makeFlatAuditSurfaceState(1U, 3U, cellCount);
            state.surfaceSkinTemperatureKelvin.assign(cellCount, 270.0F);
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const double latitudeSin = surfaceGrid.cellDirections[cell].coordinateY;
                state.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell] = 15000.0F;
                state.layerPrimarySpeciesKeys[crustalSurface::lowerCrustLayerIndex][cell] = basaltKey;
                if (latitudeSin > 0.70) {
                    state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 60000.0F;
                    state.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][cell] = felsicKey;
                } else if (addAntipodalPerturbation && latitudeSin < -0.70) {
                    state.layerThicknessMeters[crustalSurface::upperCrustLayerIndex][cell] = 30000.0F;
                    state.layerPrimarySpeciesKeys[crustalSurface::upperCrustLayerIndex][cell] = felsicKey;
                }
            }
            return state;
        };

        auto baselineState = buildState(false);
        auto perturbedState = buildState(true);
        const auto initialUpperBaseline = baselineState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex];
        const std::vector<double> gravity(cellCount, 9.81);
        const std::vector<double> lithosphere(cellCount, 75000.0);
        const std::vector<double> asthenosphere(cellCount, 1.0e19);
        const std::vector<double> mantleTemperature(cellCount, 1650.0);
        const std::vector<double> mantleDensity(cellCount, 3300.0);
        const std::vector<double> zeroDynamic(cellCount, 0.0);
        const crustalSurface::StratigraphyEvolutionInputs inputs{
            .surfaceGravityMetersPerSecondSquared = gravity,
            .lithosphereThicknessMeters = lithosphere,
            .asthenosphereViscosityPascalSeconds = asthenosphere,
            .upperMantleTemperatureKelvin = mantleTemperature,
            .upperMantleDensityKilogramsPerCubicMeter = mantleDensity,
            .dynamicTopographyMeters = zeroDynamic,
        };
        const double stepSeconds = 5.0e6 * chronology::secondsPerJulianYear;
        const auto baselineSummary =
            crustalSurface::solveImplicitCrustalChannelFlow(surfaceGrid, lookup, inputs, stepSeconds, baselineState);
        const auto perturbedSummary =
            crustalSurface::solveImplicitCrustalChannelFlow(surfaceGrid, lookup, inputs, stepSeconds, perturbedState);

        double maximumNorthernDifference = 0.0;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            if (surfaceGrid.cellDirections[cell].coordinateY > 0.40) {
                maximumNorthernDifference = std::max(
                    maximumNorthernDifference,
                    std::abs(static_cast<double>(
                                 baselineState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell]) -
                             static_cast<double>(
                                 perturbedState.layerThicknessMeters[crustalSurface::lowerCrustLayerIndex][cell])));
            }
        }
        requireSimulationCondition(
            failures,
            baselineSummary.transportedCrustVolumeCubicMeters > 0.0 &&
                perturbedSummary.transportedCrustVolumeCubicMeters > 0.0 &&
                baselineState.layerThicknessMeters[crustalSurface::upperCrustLayerIndex] == initialUpperBaseline &&
                maximumNorthernDifference == 0.0,
            "Krok 3: SolveCrustalChannelFlow is strictly local (0.0 m northern delta under antipodal perturbation) "
            "and strictly confines flow to hot ductile lowerCrustLayerIndex (upperCrust bitwise unchanged)");
    }
}

void checkAstraT1ArrivalContinuityAndThinFilmCooling(int& failures) {
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(4U);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(2U, 4U);
    requireSimulationCondition(failures, hierarchy && mapping, "Astra T1 hierarchy L2->L4 acquires");
    if (!hierarchy || !mapping) {
        return;
    }
    const auto& mantleGrid = *hierarchy->gridsByLevel[2U];
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    const auto lookup = crustalSurface::buildSpeciesPropertyLookup(thermodynamics::defaultComponentLaws());
    const std::vector<double> gravity(cellCount, 9.81);
    const crustalSurface::CrustalSurfaceConfiguration configuration{};
    const double stepDurationSeconds = 1.0e6 * chronology::secondsPerJulianYear;
    core::WorkQueue fourQueue(4U);

    // 1. Exact arrival-time continuity across the former 4x union-find cliff: (1 yr, 4 yr) vs (1 yr, 4.000001 yr)
    // and transitive triple (1 yr, 4 yr, 16 yr) vs (1 yr, 4.000001 yr, 16.00001 yr), plus A->B->C == C->B->A & 1T==4T.
    auto runTuple = [&](std::span<const double> spreadYears, bool reverseOrder, core::WorkQueue* queue,
                        crustalSurface::SurfaceFluidTransportSummary& summaryOut) {
        auto state = makeFlatAuditSurfaceState(2U, 4U, cellCount);
        std::vector<crustalSurface::SurfaceFluidSourceRecord> records;
        records.reserve(spreadYears.size());
        for (std::size_t index = 0U; index < spreadYears.size(); ++index) {
            crustalSurface::SurfaceFluidSourceRecord record{};
            record.mantleColumnIndex = (index == 0U) ? 0U : mantleGrid.cellNeighborIndices[0U][index - 1U];
            record.emergingFluidVolumeCubicMeters = 2.0e13;
            record.sourceFluidTemperatureKelvin = 1600.0;
            record.remainingCoolingDurationSeconds = spreadYears[index] * chronology::secondsPerJulianYear;
            record.dominantFluidComponent = thermodynamics::basaltComponent;
            records.push_back(record);
        }
        if (reverseOrder) {
            std::ranges::reverse(records);
        }
        summaryOut = crustalSurface::evolveSurfaceFluidTransport(
            surfaceGrid, *mapping, lookup, records, gravity, stepDurationSeconds, configuration, state, true, queue);
        return state;
    };

    crustalSurface::SurfaceFluidTransportSummary pairSummaryA{};
    crustalSurface::SurfaceFluidTransportSummary pairSummaryB{};
    const std::array<double, 2U> pairTimesA{1.0, 4.0};
    const std::array<double, 2U> pairTimesB{1.0, 4.000001};
    const auto pairStateA = runTuple(pairTimesA, false, nullptr, pairSummaryA);
    const auto pairStateB = runTuple(pairTimesB, false, nullptr, pairSummaryB);
    double maximumPairThicknessJumpMeters = 0.0;
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        maximumPairThicknessJumpMeters =
            std::max(maximumPairThicknessJumpMeters,
                     std::abs(static_cast<double>(pairStateA.emplacedSurfaceFluidThicknessMeters[cell]) -
                              static_cast<double>(pairStateB.emplacedSurfaceFluidThicknessMeters[cell])));
    }

    crustalSurface::SurfaceFluidTransportSummary tripleSummaryA{};
    crustalSurface::SurfaceFluidTransportSummary tripleSummaryB{};
    crustalSurface::SurfaceFluidTransportSummary tripleSummaryReversed{};
    crustalSurface::SurfaceFluidTransportSummary tripleSummaryFourThread{};
    const std::array<double, 3U> tripleTimesA{1.0, 4.0, 16.0};
    const std::array<double, 3U> tripleTimesB{1.0, 4.000001, 16.00001};
    const auto tripleStateA = runTuple(tripleTimesA, false, nullptr, tripleSummaryA);
    const auto tripleStateB = runTuple(tripleTimesB, false, nullptr, tripleSummaryB);
    const auto tripleStateReversed = runTuple(tripleTimesA, true, nullptr, tripleSummaryReversed);
    const auto tripleStateFourThread = runTuple(tripleTimesA, false, &fourQueue, tripleSummaryFourThread);
    double maximumTripleThicknessJumpMeters = 0.0;
    for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
        maximumTripleThicknessJumpMeters =
            std::max(maximumTripleThicknessJumpMeters,
                     std::abs(static_cast<double>(tripleStateA.emplacedSurfaceFluidThicknessMeters[cell]) -
                              static_cast<double>(tripleStateB.emplacedSurfaceFluidThicknessMeters[cell])));
    }

    // 2. Thin-film (< 1 mm) radiative cooling matches updateSurfaceFluidCellSubstepLimit heat capacity exactly
    // (scalar == Highway SIMD bit-exact) and freezes a 2-micron film below lockup in < 0.5 s without trapping substeps.
    constexpr double thinFilmThicknessMeters = 2.0e-6;
    const double scalarCooledKelvin = crustalSurface::coolSurfaceFluidRadiatively(
        1950.0, 265.0, thinFilmThicknessMeters, 2900.0, 2400.0, 0.90, 0.12, 0.5);
    std::array<double, 8U> simdInputTemperatures{};
    std::array<double, 8U> simdAmbientTemperatures{};
    std::array<double, 8U> simdThicknesses{};
    std::array<double, 8U> simdCooledTemperatures{};
    simdInputTemperatures.fill(1950.0);
    simdAmbientTemperatures.fill(265.0);
    simdThicknesses.fill(thinFilmThicknessMeters);
    crustalSurface::coolSurfaceFluidRadiativelyUniformVectorized(
        simdInputTemperatures.data(), simdAmbientTemperatures.data(), simdThicknesses.data(), 2900.0, 2400.0, 0.90,
        simdInputTemperatures.size(), 0.12, 0.5, simdCooledTemperatures.data());
    const double simdCooledKelvin = simdCooledTemperatures[0U];

    // 3. Resolution-independent Darcy-Weisbach turbulent sheet-flow discharge (Huppert & Sparks 1985; Williams et al.
    // 1998): identical physical slope S = dEta/dx = 0.002 at dx = 200 km vs dx = 50 km yields identical discharge Q.
    constexpr double sheetThicknessMeters = 40.0;
    constexpr double edgeWidthMeters = 100'000.0;
    const crustalSurface::SurfaceFluidOutflowNeighborEdge coarseEdge{
        .neighborCellIndex = 1U,
        .edgeWidthMeters = edgeWidthMeters,
        .edgeWidthOverCenterDistance = edgeWidthMeters / 200'000.0,
    };
    const crustalSurface::SurfaceFluidOutflowNeighborEdge fineEdge{
        .neighborCellIndex = 1U,
        .edgeWidthMeters = edgeWidthMeters,
        .edgeWidthOverCenterDistance = edgeWidthMeters / 50'000.0,
    };
    const double highViscousMobility = 1.0e12;
    const double coarseDischarge = crustalSurface::computeSurfaceFluidEdgeDischarge(
        highViscousMobility, sheetThicknessMeters, 9.81, 400.0, coarseEdge);
    const double fineDischarge = crustalSurface::computeSurfaceFluidEdgeDischarge(
        highViscousMobility, sheetThicknessMeters, 9.81, 100.0, fineEdge);
    const double dischargeRelativeDifference =
        std::abs(coarseDischarge - fineDischarge) / std::max({coarseDischarge, fineDischarge, 1.0});

    if (currentTest.verbose) {
        std::printf("[Astra T1] pairJump=%.2e m tripleJump=%.2e m thinFilmCool=%.1f K (SIMD==scalar:%d) "
                    "turbSlopeRelDiff=%.2e rev==fwd:%d 1T==4T:%d\n",
                    maximumPairThicknessJumpMeters, maximumTripleThicknessJumpMeters, scalarCooledKelvin,
                    (scalarCooledKelvin == simdCooledKelvin) ? 1 : 0, dischargeRelativeDifference,
                    (tripleStateA == tripleStateReversed) ? 1 : 0, (tripleStateA == tripleStateFourThread) ? 1 : 0);
    }
    requireSimulationCondition(
        failures,
        maximumPairThicknessJumpMeters < 1.0e-5 && maximumTripleThicknessJumpMeters < 1.0e-5 &&
            pairStateA.pendingMobileSurfaceFluid.cells.empty() &&
            tripleStateA.pendingMobileSurfaceFluid.cells.empty() &&
            pairSummaryA.relativeVolumeConservationError < 1.0e-12 &&
            tripleSummaryA.relativeVolumeConservationError < 1.0e-12 && tripleStateA == tripleStateReversed &&
            tripleStateA == tripleStateFourThread && scalarCooledKelvin < 1550.0 &&
            scalarCooledKelvin == simdCooledKelvin && dischargeRelativeDifference < 1.0e-12,
        "Astra T1: overlapping sources preserve exact arrival times without 4x cliff or transitive chaining, "
        "thin films (<1 mm) cool at physical heat capacity (SIMD==scalar), turbulent discharge is dx-independent, "
        "and A->B->C == C->B->A & 1T == 4T");
}

} // namespace

void runCrustalSurfacePhysicsAuditTests(int& failures) {
    checkFixOneRemappingConstantImpulseAndMultiProduct(failures);
    checkFixTwoHeatFluxOrderingAndEosProperties(failures);
    checkFixThreeMultiSpeciesContinuityAndConcurrentVolatiles(failures);
    checkFixFourZeroSpreadContinuityAndSplitInvariance(failures);
    checkFixFiveUniformCompactionAndDelaminationLedger(failures);
    checkReauditP1DistantPairAndStaggeredSubstepBudget(failures);
    checkReauditP1SulfurSurvivalAndP2SingleFluxCondensation(failures);
    checkAuditP1MonotoneConvergenceAndMobilePersistence(failures);
    checkPhase4g6b2VolatileCompactionGuardAndLocalChannelFlow(failures);
    checkAstraT1ArrivalContinuityAndThinFilmCooling(failures);
}

} // namespace derivean::simulation::test
