#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "mantle-convection/constant/MantleConvectionConstants.hpp"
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
            } else if (!foundLateralFace && !face.isRadialFace && face.faceViscosityPascalSeconds > 0.0) {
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

} // namespace

int runMantleConvectionCoreTests() {
    int failures = 0;
    checkZeroBuoyancyQuiescence(failures);
    checkThreeDimensionalPlumeAndObliqueDownwelling(failures);
    checkSeriesFaceViscosityRheologyParityAndMeshConvergentDissipation(failures);
    return failures;
}

} // namespace derivean::simulation::test
