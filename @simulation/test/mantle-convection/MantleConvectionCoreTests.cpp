#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "mantle-convection/fn/EvolveMantleConvection.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/Mixture.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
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

} // namespace

int runMantleConvectionCoreTests() {
    int failures = 0;
    checkZeroBuoyancyQuiescence(failures);
    checkThreeDimensionalPlumeAndObliqueDownwelling(failures);
    return failures;
}

} // namespace derivean::simulation::test
