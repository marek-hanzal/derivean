#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "mantle-convection/constant/MantleConvectionConstants.hpp"
#include "mantle-convection/fn/AdvectConvectionField.hpp"
#include "mantle-convection/fn/BuildConvectionNetwork.hpp"
#include "mantle-convection/fn/EvaluateConvectionBuoyancy.hpp"
#include "mantle-convection/fn/EvolveMantleConvection.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/ComputeCellMobility.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MaterialEvaluation.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

namespace derivean::simulation::test {
namespace {

[[nodiscard]] time::PhysicalInterval makeMillionYearInterval() {
    return time::PhysicalInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
}

void checkZeroBuoyancyQuiescence(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 7U;
    initializationConfiguration.subdivisionLevel = 2U; // 162 columns
    initializationConfiguration.radialLayerCount = 4U;
    initializationConfiguration.mixingAmplitude = 0.0; // Strictly spherically symmetric: zero lateral density anomaly.

    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "Symmetric zero-mixing sphere initializes");
    if (!initialized) {
        return;
    }

    auto evolved = mantleConvection::evolveMantleConvection(*initialized->matter->fields, initialized->material,
                                                            makeMillionYearInterval());
    requireSimulationCondition(failures, evolved.has_value(), "Zero-buoyancy mantle convection step succeeds");
    if (!evolved) {
        std::fprintf(stderr, "  error: %s\n", evolved.error().c_str());
        return;
    }

    requireSimulationCondition(failures, evolved->ledger.maximumConvectiveVelocityMetersPerSecond == 0.0,
                               "Zero-buoyancy symmetric sphere produces exact 0.0 m/s velocity");
    requireSimulationCondition(failures, !evolved->ledger.massTransferred,
                               "Zero-buoyancy symmetric sphere transfers exact 0.0 kg mass");
    requireSimulationCondition(failures, evolved->ledger.viscousDissipationEnergyJoules == 0.0,
                               "Zero-buoyancy symmetric sphere has exact 0.0 J viscous dissipation");
    requireSimulationCondition(failures, evolved->fields.components == initialized->matter->fields->components,
                               "Zero-buoyancy components remain bitwise unchanged");
}

void checkThreeDimensionalPlumeAndObliqueDownwelling(int& failures) {
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 42U;
    initializationConfiguration.subdivisionLevel = 2U; // 162 columns x 6 layers
    initializationConfiguration.radialLayerCount = 6U;
    // Archean solid-state creeping mantle potential temperature (1,800 K; Herzberg et al. 2010) so solid silicate
    // mantle cells are genuinely solid while any 100%-liquid core/magma cells receive true liquid-phase rheology.
    initializationConfiguration.potentialTemperatureKelvin = 1800.0;
    initializationConfiguration.mixingAmplitude = 0.0;

    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(), "3D plume control sphere initializes");
    if (!initialized) {
        return;
    }

    // Inject a localized hot deep anomaly (+600 K in lower mantle at +Y pole) and cold shallow anomaly (-500 K at -Y),
    // updating cell volumes at constant hydrostatic pressure so thermal buoyancy Delta_rho = -rho * alpha * Delta_T
    // acts.
    world::MaterialFields fields = *initialized->matter->fields;
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;
    const auto laws = thermodynamics::defaultComponentLaws();

    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const double poleAlignment = grid.cellDirections[column].coordinateY;
        const bool hotPlumeColumn = poleAlignment > 0.75;
        const bool coldSlabColumn = poleAlignment < -0.75;
        if (!hotPlumeColumn && !coldSlabColumn) {
            continue;
        }
        const std::uint32_t targetLayer = hotPlumeColumn ? 2U : (layerCount - 2U);
        const std::uint32_t targetCell = world::columnCellIndex(column, targetLayer, layerCount);
        const auto& baseState = initialized->material[targetCell];
        const double perturbedTemperature = hotPlumeColumn ? (baseState.temperatureKelvin + 600.0)
                                                           : std::max(500.0, baseState.temperatureKelvin - 500.0);
        const auto evaluated = thermodynamics::evaluateAtPressureAndTemperature(
            world::componentsAt(fields, targetCell), laws, baseState.pressurePascals, perturbedTemperature);
        requireSimulationCondition(failures, evaluated.has_value(), "Perturbed EOS evaluation succeeds");
        if (!evaluated) {
            return;
        }
        fields.internalEnergyJoules[targetCell] = evaluated->internalEnergyJoules;
        // Re-stack column radii from targetLayer outward so volumes match perturbed thermal density.
        const double solidAngle = grid.cellSolidAnglesSteradians[column];
        double runningRadius = fields.innerRadiusMeters[targetCell];
        double runningRadiusCubed = runningRadius * runningRadius * runningRadius;
        for (std::uint32_t layer = targetLayer; layer < layerCount; ++layer) {
            const std::uint32_t cell = world::columnCellIndex(column, layer, layerCount);
            const double cellVolume =
                (layer == targetLayer) ? evaluated->volumeCubicMeters : fields.volumeCubicMeters[cell];
            runningRadiusCubed += (3.0 * cellVolume) / solidAngle;
            const double outerRadius = std::cbrt(runningRadiusCubed);
            fields.innerRadiusMeters[cell] = runningRadius;
            fields.outerRadiusMeters[cell] = outerRadius;
            fields.volumeCubicMeters[cell] = world::columnCellVolumeCubicMeters(solidAngle, runningRadius, outerRadius);
            fields.centroidMeters[cell] = core::scaleVector(
                grid.cellDirections[column], world::columnCellCentroidRadiusMeters(runningRadius, outerRadius));
            runningRadius = outerRadius;
        }
        fields.surfaceRadiusMeters[column] = runningRadius;
    }

    auto recoveredStates = thermodynamics::recoverMaterialStates(fields, laws);
    requireSimulationCondition(failures, recoveredStates.has_value(), "Perturbed 3D plume sphere recovers EOS states");
    if (!recoveredStates) {
        return;
    }

    auto evolved = mantleConvection::evolveMantleConvection(fields, *recoveredStates, makeMillionYearInterval(), laws);
    requireSimulationCondition(failures, evolved.has_value(), "3D plume convection step succeeds");
    if (!evolved) {
        std::fprintf(stderr, "  error: %s\n", evolved.error().c_str());
        return;
    }

    requireSimulationCondition(failures, evolved->ledger.massTransferred, "3D thermal plume drives active mass flow");
    requireSimulationCondition(failures, evolved->ledger.maximumConvectiveVelocityMetersPerSecond > 1.0e-11,
                               "3D plume develops realistic convective velocity (> 0.3 mm/yr)");
    requireSimulationCondition(failures, evolved->ledger.maximumDivergenceRelativeResidual < 1.0e-9,
                               "3D pressure projection enforces div v == 0 to < 1e-9");
    requireSimulationCondition(failures, evolved->ledger.convectiveHeatTransportWatts > 0.0,
                               "3D plume + downwelling transports net convective heat upward (> 0 W)");
    requireSimulationCondition(failures, evolved->ledger.viscousDissipationEnergyJoules > 0.0,
                               "3D overturning flow deposits positive viscous shear heating (S11)");
    requireSimulationCondition(failures, evolved->ledger.maximumSpeciesMassRelativeError < 1.0e-14,
                               "3D convection conserves every species mass to < 1e-14");

    // Verify closed 3D overturning: upward flow at +Y plume, downward flow at -Y slab, AND nonzero lateral flow!
    double maximumUpwelling = 0.0;
    double minimumDownwelling = 0.0;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const double verticalSpeed = evolved->upperMantleRadialVelocitiesMetersPerSecond[column];
        maximumUpwelling = std::max(maximumUpwelling, verticalSpeed);
        minimumDownwelling = std::min(minimumDownwelling, verticalSpeed);
    }
    double maximumLateralSpeed = 0.0;
    for (double speed : evolved->upperMantleEdgeVelocitiesMetersPerSecond) {
        maximumLateralSpeed = std::max(maximumLateralSpeed, std::abs(speed));
    }
    requireSimulationCondition(failures, maximumUpwelling > 0.0 && minimumDownwelling < 0.0,
                               "3D convection simultaneously drives buoyant upwelling and dense downwelling");
    requireSimulationCondition(failures, maximumLateralSpeed > 0.0,
                               "3D div v = 0 projection drives oblique lateral-radial mass flow");

    if (currentTest.verbose) {
        std::printf("[mantleConvection] plume v_max=%.3e m/s | divRes=%.3e | Q_conv=%.3e W | Q_visc=%.3e J | "
                    "substeps=%u scale=%.3f | visc[below=%llu interior=%llu above=%llu] | iters=%u\n",
                    evolved->ledger.maximumConvectiveVelocityMetersPerSecond,
                    evolved->ledger.maximumDivergenceRelativeResidual, evolved->ledger.convectiveHeatTransportWatts,
                    evolved->ledger.viscousDissipationEnergyJoules, evolved->ledger.advectionSubstepCount,
                    evolved->ledger.realizedVelocityScaleFactor,
                    static_cast<unsigned long long>(evolved->ledger.viscosityBelowFloorCellCount),
                    static_cast<unsigned long long>(evolved->ledger.viscosityInteriorCellCount),
                    static_cast<unsigned long long>(evolved->ledger.viscosityAboveCeilingCellCount),
                    evolved->ledger.pressureSolverIterations);
    }
    requireSimulationCondition(
        failures, evolved->ledger.viscosityInteriorCellCount > (fields.volumeCubicMeters.size() / 2U),
        "Majority of planetary cells live strictly inside unsaturated Karato & Wu viscosity range");
    requireSimulationCondition(failures,
                               evolved->ledger.realizedVelocityScaleFactor == 1.0 &&
                                   evolved->ledger.clippedMassTransferKilograms == 0.0,
                               "Mantle convection advection completes with zero silent velocity truncation");

    // Verify Karato & Wu (1993) thermal plume weakening, cold slab stiffening, AND pressure stiffening with depth.
    std::uint32_t hotPlumeCell = 0U;
    std::uint32_t ambientDeepCell = 0U;
    std::uint32_t coldSlabCell = 0U;
    std::uint32_t ambientUpperCell = 0U;
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const double poleAlignment = grid.cellDirections[column].coordinateY;
        if (poleAlignment > 0.85 && hotPlumeCell == 0U) {
            hotPlumeCell = world::columnCellIndex(column, 2U, layerCount);
        } else if (poleAlignment < -0.85 && coldSlabCell == 0U) {
            coldSlabCell = world::columnCellIndex(column, layerCount - 2U, layerCount);
        } else if (std::abs(poleAlignment) < 0.2 && ambientDeepCell == 0U) {
            ambientDeepCell = world::columnCellIndex(column, 2U, layerCount);
            ambientUpperCell = world::columnCellIndex(column, layerCount - 2U, layerCount);
        }
    }
    requireSimulationCondition(
        failures,
        hotPlumeCell > 0U && ambientDeepCell > 0U && coldSlabCell > 0U && ambientUpperCell > 0U &&
            evolved->cellCreepingViscositiesPascalSeconds[hotPlumeCell] <
                0.50 * evolved->cellCreepingViscositiesPascalSeconds[ambientDeepCell],
        "Hot deep mantle plume exhibits real Karato & Wu viscosity drop (>2x softer than ambient)");
    requireSimulationCondition(failures,
                               evolved->cellCreepingViscositiesPascalSeconds[coldSlabCell] >
                                   5.0 * evolved->cellCreepingViscositiesPascalSeconds[ambientUpperCell],
                               "Cold downwelling slab exhibits real Karato & Wu thermal stiffening (>5x stiffer)");
    requireSimulationCondition(failures,
                               evolved->cellCreepingViscositiesPascalSeconds[ambientDeepCell] >
                                   3.0 * evolved->cellCreepingViscositiesPascalSeconds[ambientUpperCell],
                               "Deep lower mantle stiffens via Karato & Wu activation volume V* (>3x upper mantle)");

    // Verify exact bitwise multi-thread determinism (1T == 4T).
    core::WorkQueue singleQueue{1U};
    core::WorkQueue fourQueue{4U};
    auto singleRun = mantleConvection::evolveMantleConvection(fields, *recoveredStates, makeMillionYearInterval(), laws,
                                                              {}, {}, &singleQueue);
    auto fourRun = mantleConvection::evolveMantleConvection(fields, *recoveredStates, makeMillionYearInterval(), laws,
                                                            {}, {}, &fourQueue);
    requireSimulationCondition(failures, singleRun.has_value() && fourRun.has_value(),
                               "1T and 4T mantle convection runs both succeed");
    if (singleRun && fourRun) {
        requireSimulationCondition(failures,
                                   singleRun->fields.internalEnergyJoules == fourRun->fields.internalEnergyJoules &&
                                       singleRun->fields.components == fourRun->fields.components &&
                                       singleRun->upperMantleEdgeVelocitiesMetersPerSecond ==
                                           fourRun->upperMantleEdgeVelocitiesMetersPerSecond,
                                   "Mantle convection is 100% bitwise identical across 1T and 4T");
    }
}

void checkSeriesFaceViscosityRheologyParityAndMeshConvergentDissipation(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();

    // 1. A P0-4 & Krok 3: High-contrast convection face uses series arithmetic viscosity (NOT harmonic 2e18 leak!)
    //    and exact eta^-1 face mobility scaling, while A P1-2 confirms ComputeCellMobility ==
    //    EvaluateConvectionBuoyancy.
    {
        planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
        initializationConfiguration.seed = 19U;
        initializationConfiguration.subdivisionLevel = 1U; // 42 columns x 6 layers
        initializationConfiguration.radialLayerCount = 6U;
        initializationConfiguration.potentialTemperatureKelvin = 1800.0;
        initializationConfiguration.mixingAmplitude = 0.0;

        auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
        requireSimulationCondition(failures, initialized.has_value(),
                                   "Series-viscosity & rheology-parity sphere initializes");
        if (!initialized) {
            return;
        }
        world::MaterialFields fields = *initialized->matter->fields;
        std::vector<thermodynamics::ThermodynamicState> states = initialized->material;
        const std::uint32_t layerCount = fields.radialLayerCount;
        const std::uint32_t surfaceCell = world::surfaceCellIndex(0U, layerCount);
        const std::uint32_t upperMantleCell = world::columnCellIndex(0U, layerCount - 2U, layerCount);

        // Enforce 1e18 Pa*s asthenosphere vs 1e26 Pa*s cold lithosphere directly across the LAB radial face.
        const auto coldSurface = thermodynamics::evaluateAtPressureAndTemperature(
            world::componentsAt(fields, surfaceCell), laws, states[surfaceCell].pressurePascals, 300.0);
        const auto hotAsthenosphere = thermodynamics::evaluateAtPressureAndTemperature(
            world::componentsAt(fields, upperMantleCell), laws, states[upperMantleCell].pressurePascals, 3000.0);
        requireSimulationCondition(failures, coldSurface.has_value() && hotAsthenosphere.has_value(),
                                   "High-contrast LAB test states evaluate cleanly");
        if (!coldSurface || !hotAsthenosphere) {
            return;
        }
        states[surfaceCell] = *coldSurface;
        states[upperMantleCell] = *hotAsthenosphere;

        const mantleConvection::MantleConvectionConfiguration configuration{};
        auto network = mantleConvection::buildConvectionNetwork(fields, states, laws, configuration);
        auto mobilities = radialMechanics::computeCellMobilities(states, laws);
        requireSimulationCondition(failures, network.has_value() && mobilities.has_value(),
                                   "Convection network and radial cell mobilities both build cleanly");
        if (!network || !mobilities) {
            return;
        }

        const double etaAsthenosphere = network->cellCreepingViscositiesPascalSeconds[upperMantleCell];
        const double etaLithosphere = network->cellCreepingViscositiesPascalSeconds[surfaceCell];
        double labFaceViscosity = 0.0;
        double expectedSeriesViscosity = 0.0;
        bool foundLabFace = false;
        double lateralFaceMobilityError = 1.0;
        bool foundLateralFace = false;
        for (const auto& face : network->faces) {
            if ((face.firstCellIndex == upperMantleCell && face.secondCellIndex == surfaceCell) ||
                (face.firstCellIndex == surfaceCell && face.secondCellIndex == upperMantleCell)) {
                labFaceViscosity = face.faceViscosityPascalSeconds;
                const double innerCentroid = world::columnCellCentroidRadiusMeters(
                    fields.innerRadiusMeters[upperMantleCell], fields.outerRadiusMeters[upperMantleCell]);
                const double outerCentroid = world::columnCellCentroidRadiusMeters(
                    fields.innerRadiusMeters[surfaceCell], fields.outerRadiusMeters[surfaceCell]);
                const double halfInner = std::max(fields.outerRadiusMeters[upperMantleCell] - innerCentroid, 1.0);
                const double halfOuter = std::max(outerCentroid - fields.innerRadiusMeters[surfaceCell], 1.0);
                expectedSeriesViscosity =
                    (halfInner * etaAsthenosphere + halfOuter * etaLithosphere) / (halfInner + halfOuter);
                foundLabFace = true;
            } else if (!foundLateralFace && !face.isRadialFace && face.layerIndex >= network->mantleBaseLayerIndex &&
                       face.faceViscosityPascalSeconds > 0.0) {
                const double expectedLateralMobility =
                    network->globalPermeabilityScaleSquareMeters / face.faceViscosityPascalSeconds;
                lateralFaceMobilityError =
                    std::abs(face.mobilityMetersSquaredPerPascalSecond - expectedLateralMobility) /
                    std::max(expectedLateralMobility, 1.0e-40);
                foundLateralFace = true;
            }
        }
        const double seriesRelativeError =
            std::abs(labFaceViscosity - expectedSeriesViscosity) / std::max(expectedSeriesViscosity, 1.0);
        const double mobilityRelativeError = lateralFaceMobilityError;

        // Verify A P1-2: ComputeCellMobility matches EvaluateConvectionBuoyancy on interior solid silicate cells
        // (including 660 km phase jump) and keeps 80% solid silicate + 20% liquid iron solid-dominated.
        const std::uint32_t deepMantleCell = world::columnCellIndex(1U, layerCount - 2U, layerCount);
        const double deepConvectionViscosity = network->cellCreepingViscositiesPascalSeconds[deepMantleCell];
        const double deepRadialViscosity = std::clamp((*mobilities)[deepMantleCell].effectiveViscosityPascalSeconds,
                                                      configuration.minimumCreepingViscosityPascalSeconds,
                                                      configuration.maximumCreepingViscosityPascalSeconds);
        const double parityRelativeError =
            std::abs(deepRadialViscosity - deepConvectionViscosity) / std::max(deepConvectionViscosity, 1.0);

        const std::array<world::ComponentMass, 2> mixedSilicateIron{
            world::ComponentMass{.component = thermodynamics::forsteriteComponent, .kilograms = 8.0e15},
            world::ComponentMass{.component = thermodynamics::ironComponent, .kilograms = 2.0e15},
        };
        const auto mixedState =
            thermodynamics::evaluateAtPressureAndTemperature(mixedSilicateIron, laws, 5.0e9, 1750.0);
        const std::array<world::ComponentMass, 1> pureSilicate{
            world::ComponentMass{.component = thermodynamics::forsteriteComponent, .kilograms = 1.0e16},
        };
        const auto shallowSilicate =
            thermodynamics::evaluateAtPressureAndTemperature(pureSilicate, laws, 20.0e9, 1900.0);
        const auto deepSilicate = thermodynamics::evaluateAtPressureAndTemperature(pureSilicate, laws, 30.0e9, 1900.0);
        requireSimulationCondition(failures, mixedState && shallowSilicate && deepSilicate,
                                   "Rheology parity probe states evaluate");
        if (mixedState && shallowSilicate && deepSilicate) {
            const std::array<thermodynamics::ThermodynamicState, 3> probeStates{*mixedState, *shallowSilicate,
                                                                                *deepSilicate};
            const auto probeMobilities = radialMechanics::computeCellMobilities(probeStates, laws);
            if (currentTest.verbose && probeMobilities) {
                std::printf("[A P0-4 / P1-2] eta_lith=%.3e eta_asth=%.3e eta_face=%.3e expected=%.3e mobErr=%.2e "
                            "parityErr=%.2e mixedEta=%.3e jump=%.2fx D_mantle=%.1f km\n",
                            etaLithosphere, etaAsthenosphere, labFaceViscosity, expectedSeriesViscosity,
                            mobilityRelativeError, parityRelativeError,
                            (*probeMobilities)[0].effectiveViscosityPascalSeconds,
                            (*probeMobilities)[2].effectiveViscosityPascalSeconds /
                                std::max((*probeMobilities)[1].effectiveViscosityPascalSeconds, 1.0),
                            network->silicateMantleThicknessMeters * 1.0e-3);
            }
            requireSimulationCondition(
                failures,
                foundLabFace && foundLateralFace && etaLithosphere >= 1.0e24 && etaAsthenosphere <= 1.0e20 &&
                    labFaceViscosity > 0.25 * etaLithosphere && seriesRelativeError < 1.0e-12 &&
                    mobilityRelativeError < 1.0e-12 && parityRelativeError < 1.0e-12 && probeMobilities &&
                    (*probeMobilities)[0].effectiveViscosityPascalSeconds > 1.0e18 &&
                    (*probeMobilities)[2].effectiveViscosityPascalSeconds >
                        5.0 * (*probeMobilities)[1].effectiveViscosityPascalSeconds &&
                    network->silicateMantleThicknessMeters > 0.0 &&
                    network->silicateMantleThicknessMeters < fields.surfaceRadiusMeters[0],
                "A P0-4 / A P1-2 / A P1-8: High-contrast LAB face uses series arithmetic viscosity (~5e24, NOT 2e18), "
                "exact eta^-1 mobility scaling, ComputeCellMobility matches mantle rheology (including 660 km jump and "
                "pooled Costa melt law), and silicate mantle thickness excludes metallic core");
        }
    }

    // 2. A P0-3: Mesh-consistent discrete Darcy viscous dissipation does NOT blow up by 4x from L=2 to L=3 on an
    //    identical smooth Y_20 buoyancy field, and satisfies exact energy conservation with negative adiabatic work.
    {
        auto runSmoothHarmonicConvection = [&](std::uint32_t subdivisionLevel) -> std::pair<double, double> {
            planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
            initializationConfiguration.seed = 23U;
            initializationConfiguration.subdivisionLevel = subdivisionLevel;
            initializationConfiguration.radialLayerCount = 4U;
            initializationConfiguration.potentialTemperatureKelvin = 1800.0;
            initializationConfiguration.mixingAmplitude = 0.0;
            auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
            if (!initialized) {
                return {0.0, 0.0};
            }
            world::MaterialFields fields = *initialized->matter->fields;
            const auto& grid = *fields.grid;
            const std::uint32_t columnCount = grid.totalCellCount;
            const std::uint32_t layerCount = fields.radialLayerCount;
            const std::uint32_t targetLayer = 2U;

            for (std::uint32_t column = 0U; column < columnCount; ++column) {
                const double y = grid.cellDirections[column].coordinateY;
                const double deltaTemperature = 250.0 * (3.0 * y * y - 1.0);
                const std::uint32_t targetCell = world::columnCellIndex(column, targetLayer, layerCount);
                const auto& baseState = initialized->material[targetCell];
                const double perturbedTemperature = std::max(500.0, baseState.temperatureKelvin + deltaTemperature);
                const auto evaluated = thermodynamics::evaluateAtPressureAndTemperature(
                    world::componentsAt(fields, targetCell), laws, baseState.pressurePascals, perturbedTemperature);
                if (!evaluated) {
                    return {0.0, 0.0};
                }
                fields.internalEnergyJoules[targetCell] = evaluated->internalEnergyJoules;
                const double solidAngle = grid.cellSolidAnglesSteradians[column];
                double runningRadius = fields.innerRadiusMeters[targetCell];
                double runningCubed = runningRadius * runningRadius * runningRadius;
                for (std::uint32_t layer = targetLayer; layer < layerCount; ++layer) {
                    const std::uint32_t cell = world::columnCellIndex(column, layer, layerCount);
                    const double cellVolume =
                        (layer == targetLayer) ? evaluated->volumeCubicMeters : fields.volumeCubicMeters[cell];
                    runningCubed += (3.0 * cellVolume) / solidAngle;
                    const double outerRadius = std::cbrt(runningCubed);
                    fields.innerRadiusMeters[cell] = runningRadius;
                    fields.outerRadiusMeters[cell] = outerRadius;
                    fields.volumeCubicMeters[cell] =
                        world::columnCellVolumeCubicMeters(solidAngle, runningRadius, outerRadius);
                    fields.centroidMeters[cell] = core::scaleVector(
                        grid.cellDirections[column], world::columnCellCentroidRadiusMeters(runningRadius, outerRadius));
                    runningRadius = outerRadius;
                }
                fields.surfaceRadiusMeters[column] = runningRadius;
            }
            auto states = thermodynamics::recoverMaterialStates(fields, laws);
            if (!states) {
                return {0.0, 0.0};
            }
            auto evolved = mantleConvection::evolveMantleConvection(fields, *states, makeMillionYearInterval(), laws);
            if (!evolved) {
                return {0.0, 0.0};
            }
            const double scale = std::max({std::abs(evolved->ledger.netInternalEnergyChangeJoules),
                                           std::abs(evolved->ledger.viscousDissipationEnergyJoules),
                                           std::abs(evolved->ledger.adiabaticAdvectionWorkJoules), 1.0});
            requireSimulationCondition(failures,
                                       std::abs(evolved->ledger.balanceResidualJoules) / scale <
                                           mantleConvection::defaultConvectionEnergyBalanceRelativeTolerance,
                                       "Mesh-consistent Darcy dissipation preserves exact convection energy balance");
            return {evolved->ledger.viscousDissipationEnergyJoules, evolved->ledger.adiabaticAdvectionWorkJoules};
        };

        const auto [dissipationLevelTwo, adiabaticLevelTwo] = runSmoothHarmonicConvection(2U);
        const auto [dissipationLevelThree, adiabaticLevelThree] = runSmoothHarmonicConvection(3U);
        const double refinementRatio = dissipationLevelTwo > 0.0 ? (dissipationLevelThree / dissipationLevelTwo) : 0.0;
        if (currentTest.verbose) {
            std::printf("[A P0-3 Darcy dissipation] Q_visc(L2)=%.3e J Q_visc(L3)=%.3e J ratio=%.3f | "
                        "W_adiab(L2)=%.3e J W_adiab(L3)=%.3e J\n",
                        dissipationLevelTwo, dissipationLevelThree, refinementRatio, adiabaticLevelTwo,
                        adiabaticLevelThree);
        }
        requireSimulationCondition(
            failures,
            dissipationLevelTwo > 0.0 && dissipationLevelThree > 0.0 && refinementRatio >= 0.5 &&
                refinementRatio <= 2.0 && adiabaticLevelTwo < 0.0 && adiabaticLevelThree < 0.0,
            "A P0-3: Discrete Darcy viscous dissipation is mesh-convergent from L=2 to L=3 (ratio in [0.5, 2.0], "
            "no 4x blowup) with negative adiabatic decompression work");
    }

    // 3. Turcotte & Schubert (2014) Ch. 6 Eqs. 6.271, 6.362, 6.369 boundary-layer permeability scaling (effective
    //    model prefactor c_u = 0.15, K = c_u * D^2 * Ra^(-1/3)): continuous across Ra_crit and exact Ra^(-1/3) decay.
    {
        constexpr double mantleThicknessMeters = 2.9e6;
        const double maximumPlumeDiameterMeters =
            mantleConvection::defaultConvectiveLengthFraction * mantleThicknessMeters;
        const double subcriticalPermeability = mantleConvection::computeGlobalMantlePermeabilityScaleSquareMeters(
            maximumPlumeDiameterMeters, mantleThicknessMeters, 1000.0,
            mantleConvection::defaultStokesConvectionDragCoefficient);
        const double highRayleighPermeability = mantleConvection::computeGlobalMantlePermeabilityScaleSquareMeters(
            maximumPlumeDiameterMeters, mantleThicknessMeters, 1.0e6,
            mantleConvection::defaultStokesConvectionDragCoefficient);
        const double ultraHighRayleighPermeability = mantleConvection::computeGlobalMantlePermeabilityScaleSquareMeters(
            maximumPlumeDiameterMeters, mantleThicknessMeters, 1.0e9,
            mantleConvection::defaultStokesConvectionDragCoefficient);
        const double expectedHighRayleighPermeability = (mantleConvection::boundaryLayerConvectionVelocityPrefactor *
                                                         mantleThicknessMeters * mantleThicknessMeters) /
                                                        100.0;
        const double expectedScalingRatio = highRayleighPermeability / std::max(ultraHighRayleighPermeability, 1.0);
        requireSimulationCondition(
            failures,
            std::abs(highRayleighPermeability - expectedHighRayleighPermeability) / expectedHighRayleighPermeability <
                    1.0e-12 &&
                std::abs(expectedScalingRatio - 10.0) < 1.0e-12 && highRayleighPermeability < subcriticalPermeability,
            "Turcotte & Schubert (2014) Eqs. 6.362/6.369 permeability matches c_u * D^2 * Ra^(-1/3) with exact 10x "
            "drop per 1000x Ra increase");
    }
}

void checkHighPressureIsentropicNeutralityAndCoreIsolation(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    planetInitialization::PlanetInitializationConfiguration initializationConfiguration{};
    initializationConfiguration.seed = 31U;
    initializationConfiguration.subdivisionLevel = 1U; // 42 columns x 8 layers
    initializationConfiguration.radialLayerCount = 8U;
    initializationConfiguration.potentialTemperatureKelvin = 1600.0;
    initializationConfiguration.mixingAmplitude = 0.0;

    auto initialized = planetInitialization::initializePlanet(initializationConfiguration);
    requireSimulationCondition(failures, initialized.has_value(),
                               "CEB-13/14 high-pressure mantle & core isolation sphere initializes");
    if (!initialized) {
        return;
    }

    world::MaterialFields fields = *initialized->matter->fields;
    std::vector<thermodynamics::ThermodynamicState> states = initialized->material;
    const auto& grid = *fields.grid;
    const std::uint32_t columnCount = grid.totalCellCount;
    const std::uint32_t layerCount = fields.radialLayerCount;
    const mantleConvection::MantleConvectionConfiguration configuration{};

    auto initialNetwork = mantleConvection::buildConvectionNetwork(fields, states, laws, configuration);
    requireSimulationCondition(failures, initialNetwork.has_value(), "Initial CEB-13/14 convection network builds");
    if (!initialNetwork) {
        return;
    }

    const std::uint32_t mantleBaseLayer = initialNetwork->mantleBaseLayerIndex;
    requireSimulationCondition(failures, mantleBaseLayer > 0U && mantleBaseLayer + 2U < layerCount,
                               "8-layer differentiated planet has metallic core layers and deep lower-mantle layers");
    if (mantleBaseLayer == 0U || mantleBaseLayer + 2U >= layerCount) {
        return;
    }

    // 1. CEB-13: Normalize the two deepest lower-mantle shells to uniform pure forsterite (isolating pure adiabatic
    //    neutrality from CMB compositional iron gradients), evaluate all silicate mantle layers along one exact EOS
    //    isentrope using Isentrope.cpp, then drive a divergence-free vertical overturning loop and verify exact
    //    isentropic neutral stability (both upwelling and downwelling preserve specific energy to < 1e-11).
    const std::uint32_t lowerLayer = mantleBaseLayer;
    const std::uint32_t upperLayer = mantleBaseLayer + 1U;
    {
        std::vector<world::ComponentMass> uniformComponents;
        std::vector<std::size_t> uniformOffsets(world::cellCount(fields) + 1U, 0U);
        for (std::size_t cellIndex = 0U; cellIndex < world::cellCount(fields); ++cellIndex) {
            uniformOffsets[cellIndex] = uniformComponents.size();
            const bool inUniformMantle = cellIndex > 0U && fields.layerIndexByCell[cellIndex] >= mantleBaseLayer;
            if (inUniformMantle) {
                uniformComponents.push_back(
                    {thermodynamics::forsteriteComponent, world::cellMassKilograms(fields, cellIndex)});
            } else {
                for (const auto& entry : world::componentsAt(fields, cellIndex)) {
                    uniformComponents.push_back(entry);
                }
            }
        }
        uniformOffsets.back() = uniformComponents.size();
        fields.components = std::move(uniformComponents);
        fields.componentOffsets = std::move(uniformOffsets);
    }
    const std::uint32_t referenceBaseCell = world::columnCellIndex(0U, lowerLayer, layerCount);
    const auto referenceBaseState = thermodynamics::evaluateAtPressureAndTemperature(
        world::componentsAt(fields, referenceBaseCell), laws, states[referenceBaseCell].pressurePascals,
        states[referenceBaseCell].temperatureKelvin);
    requireSimulationCondition(failures, referenceBaseState.has_value(),
                               "Reference uniform lower-mantle state evaluates cleanly");
    if (!referenceBaseState) {
        return;
    }
    const double mantleEntropy = referenceBaseState->specificEntropyJoulesPerKilogramKelvin;
    for (std::uint32_t layer = mantleBaseLayer; layer < layerCount; ++layer) {
        for (std::uint32_t column = 0U; column < columnCount; ++column) {
            const std::uint32_t cell = world::columnCellIndex(column, layer, layerCount);
            const auto isentropicState = thermodynamics::evaluateAtPressureAndEntropy(
                world::componentsAt(fields, cell), laws, states[cell].pressurePascals, mantleEntropy);
            requireSimulationCondition(failures, isentropicState.has_value(),
                                       "Exact EOS isentropic mantle state evaluates cleanly");
            if (!isentropicState) {
                return;
            }
            states[cell] = *isentropicState;
            fields.internalEnergyJoules[cell] = isentropicState->internalEnergyJoules;
        }
    }

    auto isentropicNetwork = mantleConvection::buildConvectionNetwork(fields, states, laws, configuration);
    requireSimulationCondition(failures, isentropicNetwork.has_value(), "Isentropic mantle network builds cleanly");
    if (!isentropicNetwork) {
        return;
    }

    const auto thermalProfiles = mantleConvection::computeCellThermalTransportProfiles(states, laws);
    const auto* forsteriteEquation =
        thermodynamics::findMaterialEquationOfState(laws, thermodynamics::forsteriteComponent);
    requireSimulationCondition(failures, forsteriteEquation != nullptr, "Forsterite EOS exists for CEB-13 check");
    if (forsteriteEquation == nullptr) {
        return;
    }

    const std::uint32_t columnA = grid.edges.front().firstCellIndex;
    const std::uint32_t columnB = grid.edges.front().secondCellIndex;
    const std::uint32_t lowerCellA = world::columnCellIndex(columnA, lowerLayer, layerCount);
    const std::uint32_t upperCellA = world::columnCellIndex(columnA, upperLayer, layerCount);
    const std::uint32_t lowerCellB = world::columnCellIndex(columnB, lowerLayer, layerCount);
    const std::uint32_t upperCellB = world::columnCellIndex(columnB, upperLayer, layerCount);
    const double lowerMantlePressurePascals = states[lowerCellA].pressurePascals;
    const double deepThermalExpansionPerKelvin = thermalProfiles.thermalExpansionsPerKelvin[lowerCellA];

    // Prescribe a strictly divergence-free 4-cell overturning loop across the high-pressure lower mantle.
    const double minimumLoopCellMassKilograms =
        std::min({world::cellMassKilograms(fields, lowerCellA), world::cellMassKilograms(fields, upperCellA),
                  world::cellMassKilograms(fields, lowerCellB), world::cellMassKilograms(fields, upperCellB)});
    const double loopMassFluxKilogramsPerSecond = 0.05 * minimumLoopCellMassKilograms;
    double deepRadialAdiabaticCoefficient = 0.0;
    double naiveZeroPressureAdiabaticCoefficient = 0.0;
    int loopFacesFound = 0;
    for (auto& face : isentropicNetwork->faces) {
        face.projectedMassFluxKilogramsPerSecond = 0.0;
        if (face.isRadialFace && face.firstCellIndex == lowerCellA && face.secondCellIndex == upperCellA) {
            face.projectedMassFluxKilogramsPerSecond = loopMassFluxKilogramsPerSecond;
            deepRadialAdiabaticCoefficient = face.adiabaticWorkCoefficientJoulesPerKilogramKelvin;
            const double faceGravity = 0.5 * (isentropicNetwork->cellGravityMetersPerSecondSquared[lowerCellA] +
                                              isentropicNetwork->cellGravityMetersPerSecondSquared[upperCellA]);
            naiveZeroPressureAdiabaticCoefficient =
                forsteriteEquation->thermalExpansionCoefficientPerKelvin * faceGravity * face.centerDistanceMeters;
            ++loopFacesFound;
        } else if (face.isRadialFace && face.firstCellIndex == lowerCellB && face.secondCellIndex == upperCellB) {
            face.projectedMassFluxKilogramsPerSecond = -loopMassFluxKilogramsPerSecond;
            ++loopFacesFound;
        } else if (!face.isRadialFace && ((face.firstCellIndex == upperCellA && face.secondCellIndex == upperCellB) ||
                                          (face.firstCellIndex == upperCellB && face.secondCellIndex == upperCellA))) {
            face.projectedMassFluxKilogramsPerSecond =
                (face.firstCellIndex == upperCellA) ? loopMassFluxKilogramsPerSecond : -loopMassFluxKilogramsPerSecond;
            ++loopFacesFound;
        } else if (!face.isRadialFace && ((face.firstCellIndex == lowerCellB && face.secondCellIndex == lowerCellA) ||
                                          (face.firstCellIndex == lowerCellA && face.secondCellIndex == lowerCellB))) {
            face.projectedMassFluxKilogramsPerSecond =
                (face.firstCellIndex == lowerCellB) ? loopMassFluxKilogramsPerSecond : -loopMassFluxKilogramsPerSecond;
            ++loopFacesFound;
        }
    }

    mantleConvection::MantleConvectionConfiguration reversibleConfiguration = configuration;
    reversibleConfiguration.enableViscousDissipationHeating = false;
    world::MaterialFields advectedFields = fields;
    auto advectionSummary =
        mantleConvection::advectConvectionField(advectedFields, *isentropicNetwork, 1.0, reversibleConfiguration);
    requireSimulationCondition(failures, advectionSummary.has_value() && loopFacesFound == 4,
                               "Reversible lower-mantle overturning loop advects cleanly across all 4 faces");
    if (!advectionSummary) {
        return;
    }

    const double upwellingBeforeSpecificEnergy =
        fields.internalEnergyJoules[upperCellA] / world::cellMassKilograms(fields, upperCellA);
    const double upwellingAfterSpecificEnergy =
        advectedFields.internalEnergyJoules[upperCellA] / world::cellMassKilograms(advectedFields, upperCellA);
    const double downwellingBeforeSpecificEnergy =
        fields.internalEnergyJoules[lowerCellB] / world::cellMassKilograms(fields, lowerCellB);
    const double downwellingAfterSpecificEnergy =
        advectedFields.internalEnergyJoules[lowerCellB] / world::cellMassKilograms(advectedFields, lowerCellB);
    const double upwellingRelativeError =
        std::abs(upwellingAfterSpecificEnergy - upwellingBeforeSpecificEnergy) / upwellingBeforeSpecificEnergy;
    const double downwellingRelativeError =
        std::abs(downwellingAfterSpecificEnergy - downwellingBeforeSpecificEnergy) / downwellingBeforeSpecificEnergy;

    const double lowerToUpperPressureDropPascals =
        states[lowerCellA].pressurePascals - states[upperCellA].pressurePascals;
    const double zeroPressureEosIntegralCoefficient = (forsteriteEquation->thermalExpansionCoefficientPerKelvin /
                                                       forsteriteEquation->referenceDensityKilogramsPerCubicMeter) *
                                                      lowerToUpperPressureDropPascals;

    if (currentTest.verbose) {
        std::printf("[CEB-13 isentrope] P_lower=%.1f GPa alpha_EOS/alpha_0=%.3f dI_exact/dI_naive=%.3f "
                    "dI_exact/dI_alpha0P=%.3f upErr=%.3e downErr=%.3e\n",
                    lowerMantlePressurePascals * 1.0e-9,
                    deepThermalExpansionPerKelvin / forsteriteEquation->thermalExpansionCoefficientPerKelvin,
                    deepRadialAdiabaticCoefficient / std::max(naiveZeroPressureAdiabaticCoefficient, 1.0e-30),
                    deepRadialAdiabaticCoefficient / std::max(zeroPressureEosIntegralCoefficient, 1.0e-30),
                    upwellingRelativeError, downwellingRelativeError);
    }

    requireSimulationCondition(
        failures,
        lowerMantlePressurePascals > 40.0e9 &&
            deepThermalExpansionPerKelvin < 0.75 * forsteriteEquation->thermalExpansionCoefficientPerKelvin &&
            deepRadialAdiabaticCoefficient > 0.0 &&
            deepRadialAdiabaticCoefficient < 0.85 * naiveZeroPressureAdiabaticCoefficient &&
            deepRadialAdiabaticCoefficient < 0.65 * zeroPressureEosIntegralCoefficient &&
            upwellingRelativeError < 1.0e-11 && downwellingRelativeError < 1.0e-11,
        "CEB-13: Anderson-Gruneisen alpha_EOS(P) suppresses lower-mantle expansivity and exact EOS adiabatic "
        "advection keeps an Isentrope.cpp lower mantle strictly neutrally stable (< 1e-11 error)");

    // Partial-melt effective specific heat capacity check: c_{p,eff} > c_p inside [T_sol, T_liq].
    {
        std::vector<thermodynamics::ThermodynamicState> partialMeltStates = states;
        const std::uint32_t probeCell = world::columnCellIndex(0U, layerCount - 2U, layerCount);
        const auto [solidusKelvin, liquidusKelvin] = thermodynamics::solidusAndLiquidusTemperaturesKelvin(
            *forsteriteEquation, partialMeltStates[probeCell].pressurePascals);
        const double midpointMeltTemperature = 0.5 * (solidusKelvin + liquidusKelvin);
        const auto partialMeltState = thermodynamics::evaluateAtPressureAndTemperature(
            world::componentsAt(fields, probeCell), laws, partialMeltStates[probeCell].pressurePascals,
            midpointMeltTemperature);
        requireSimulationCondition(failures, partialMeltState.has_value(), "Partial-melt probe state evaluates");
        if (partialMeltState) {
            partialMeltStates[probeCell] = *partialMeltState;
            auto partialMeltNetwork =
                mantleConvection::buildConvectionNetwork(fields, partialMeltStates, laws, configuration);
            requireSimulationCondition(
                failures,
                partialMeltNetwork.has_value() &&
                    partialMeltNetwork->cellEffectiveSpecificHeatCapacityJoulesPerKilogramKelvin[probeCell] >
                        forsteriteEquation->specificHeatCapacityJoulesPerKilogramKelvin + 200.0,
                "CEB-13: Partially molten mantle cell carries latent-buffered effective heat capacity c_p + "
                "L/(T_l-T_s)");
        }
    }

    // 2. CEB-14: Silicate-mantle Ra_mantle permeability applies strictly to silicate mantle faces, NEVER metallic core.
    {
        std::vector<thermodynamics::ThermodynamicState> cooledMantleStates = states;
        world::MaterialFields cooledMantleFields = fields;
        for (std::uint32_t layer = mantleBaseLayer; layer < layerCount; ++layer) {
            for (std::uint32_t column = 0U; column < columnCount; ++column) {
                const std::uint32_t cell = world::columnCellIndex(column, layer, layerCount);
                const double cooledTemperature = std::max(400.0, cooledMantleStates[cell].temperatureKelvin - 250.0);
                const auto evaluated = thermodynamics::evaluateAtPressureAndTemperature(
                    world::componentsAt(cooledMantleFields, cell), laws, cooledMantleStates[cell].pressurePascals,
                    cooledTemperature);
                if (!evaluated) {
                    requireSimulationCondition(failures, false, "Cooled mantle state evaluates for CEB-14");
                    return;
                }
                cooledMantleStates[cell] = *evaluated;
                cooledMantleFields.internalEnergyJoules[cell] = evaluated->internalEnergyJoules;
            }
        }
        auto perturbedNetwork =
            mantleConvection::buildConvectionNetwork(cooledMantleFields, cooledMantleStates, laws, configuration);
        requireSimulationCondition(failures, perturbedNetwork.has_value(),
                                   "Perturbed-mantle CEB-14 convection network builds");
        if (!perturbedNetwork) {
            return;
        }
        std::size_t coreRadialFacesChecked = 0U;
        std::size_t coreLateralFacesChecked = 0U;
        bool coreMobilitiesBitwiseUnchanged = perturbedNetwork->faces.size() == isentropicNetwork->faces.size();
        if (coreMobilitiesBitwiseUnchanged) {
            for (std::size_t faceIndex = 0U; faceIndex < isentropicNetwork->faces.size(); ++faceIndex) {
                const auto& baselineFace = isentropicNetwork->faces[faceIndex];
                const auto& perturbedFace = perturbedNetwork->faces[faceIndex];
                if (baselineFace.layerIndex < mantleBaseLayer) {
                    if (baselineFace.isRadialFace) {
                        ++coreRadialFacesChecked;
                    } else {
                        ++coreLateralFacesChecked;
                    }
                    if (baselineFace.mobilityMetersSquaredPerPascalSecond !=
                        perturbedFace.mobilityMetersSquaredPerPascalSecond) {
                        coreMobilitiesBitwiseUnchanged = false;
                    }
                }
            }
        }
        requireSimulationCondition(
            failures,
            perturbedNetwork->mantleBaseLayerIndex == mantleBaseLayer &&
                perturbedNetwork->mantleRayleighNumber != isentropicNetwork->mantleRayleighNumber &&
                perturbedNetwork->globalPermeabilityScaleSquareMeters !=
                    isentropicNetwork->globalPermeabilityScaleSquareMeters &&
                perturbedNetwork->coreRayleighNumber == isentropicNetwork->coreRayleighNumber &&
                perturbedNetwork->corePermeabilityScaleSquareMeters ==
                    isentropicNetwork->corePermeabilityScaleSquareMeters &&
                coreRadialFacesChecked > 0U && coreLateralFacesChecked > 0U && coreMobilitiesBitwiseUnchanged,
            "CEB-14: Changing silicate-mantle Ra_mantle and permeability leaves every metallic core face mobility "
            "bitwise invariant");
    }
}

} // namespace

int runMantleConvectionCoreTests() {
    int failures = 0;
    checkZeroBuoyancyQuiescence(failures);
    checkThreeDimensionalPlumeAndObliqueDownwelling(failures);
    checkSeriesFaceViscosityRheologyParityAndMeshConvergentDissipation(failures);
    checkHighPressureIsentropicNeutralityAndCoreIsolation(failures);
    return failures;
}

} // namespace derivean::simulation::test
