#include "SimulationTestSupport.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"
#include "gravity/fn/Gravity.hpp"
#include "matter/fn/ColumnGeometry.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-initialization/fn/InitializePlanet.hpp"
#include "radial-mechanics/fn/ComputeTidalPotential.hpp"
#include "radial-mechanics/fn/EvaluateSettlingInterface.hpp"
#include "radial-mechanics/fn/EvolveRadialMechanics.hpp"
#include "radial-mechanics/fn/FinalizeHydrostaticFields.hpp"
#include "radial-mechanics/fn/SolveCellAdiabaticVolume.hpp"
#include "thermodynamics/constant/ComponentKeys.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "thermodynamics/fn/MixtureComposition.hpp"
#include "thermodynamics/fn/RecoverMaterialStates.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace radialMechanics;

struct UniformFixture {
    world::MaterialFields fields;
    std::vector<thermodynamics::ThermodynamicState> states;
};

UniformFixture buildTwoLayerFixture(double temperatureKelvin, std::span<const thermodynamics::ComponentLaw> laws,
                                    std::uint32_t firstComponentKey, std::uint32_t secondComponentKey,
                                    double firstMassFraction, double outerLayerTemperatureKelvin = -1.0) {
    const double outerTemperature = outerLayerTemperatureKelvin > 0.0 ? outerLayerTemperatureKelvin : temperatureKelvin;
    constexpr std::uint32_t subdivisionLevel = 1U; // 42 columns
    constexpr std::uint32_t radialLayerCount = 2U;
    constexpr double centralRadius = 2.0e6;
    constexpr double midRadius = 4.5e6;
    constexpr double outerRadius = 6.3e6;

    auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(subdivisionLevel, outerRadius);
    const std::uint32_t columnCount = grid->totalCellCount;
    const std::size_t totalCells = world::totalColumnCellCount(columnCount, radialLayerCount);

    world::MaterialFields fields{};
    fields.revision = 1U;
    fields.grid = grid;
    fields.radialLayerCount = radialLayerCount;
    fields.coreInnerRadiusMeters = centralRadius;
    fields.surfaceRadiusMeters.assign(columnCount, outerRadius);
    fields.columnIndexByCell.resize(totalCells, 0U);
    fields.layerIndexByCell.resize(totalCells, 0U);
    fields.innerRadiusMeters.resize(totalCells, 0.0);
    fields.outerRadiusMeters.resize(totalCells, 0.0);
    fields.volumeCubicMeters.resize(totalCells, 0.0);
    fields.centroidMeters.resize(totalCells, {});
    fields.internalEnergyJoules.resize(totalCells, 0.0);
    fields.momentumKilogramMetersPerSecond.resize(totalCells, {});
    fields.componentOffsets.resize(totalCells + 1U, 0U);
    fields.components.resize(totalCells * 2U);

    constexpr double nominalBulkDensity = 5200.0;
    const auto populateCell = [&](std::size_t cellIndex, std::uint32_t column, std::uint32_t layer, double innerR,
                                  double outerR, double volume, core::Vector3Double centroid, double cellTemp) {
        fields.columnIndexByCell[cellIndex] = column;
        fields.layerIndexByCell[cellIndex] = layer;
        fields.innerRadiusMeters[cellIndex] = innerR;
        fields.outerRadiusMeters[cellIndex] = outerR;
        fields.volumeCubicMeters[cellIndex] = volume;
        fields.centroidMeters[cellIndex] = centroid;
        const double totalMass = nominalBulkDensity * volume;
        const double firstMass = totalMass * firstMassFraction;
        const double secondMass = totalMass * (1.0 - firstMassFraction);
        fields.componentOffsets[cellIndex] = cellIndex * 2U;
        fields.components[cellIndex * 2U] = {firstComponentKey, firstMass};
        fields.components[cellIndex * 2U + 1U] = {secondComponentKey, secondMass};

        const auto* firstEq = thermodynamics::findMaterialEquationOfState(laws, firstComponentKey);
        const auto* secondEq = thermodynamics::findMaterialEquationOfState(laws, secondComponentKey);
        const double firstEnergy =
            firstMass * (firstEq->specificHeatCapacityJoulesPerKilogramKelvin * cellTemp +
                         firstEq->latentHeatOfFusionJoulesPerKilogram *
                             thermodynamics::liquidMassFraction(
                                 cellTemp, thermodynamics::solidusTemperatureKelvin(*firstEq, 1.0e10),
                                 thermodynamics::liquidusTemperatureKelvin(*firstEq, 1.0e10)));
        const double secondEnergy =
            secondMass * (secondEq->specificHeatCapacityJoulesPerKilogramKelvin * cellTemp +
                          secondEq->latentHeatOfFusionJoulesPerKilogram *
                              thermodynamics::liquidMassFraction(
                                  cellTemp, thermodynamics::solidusTemperatureKelvin(*secondEq, 1.0e10),
                                  thermodynamics::liquidusTemperatureKelvin(*secondEq, 1.0e10)));
        fields.internalEnergyJoules[cellIndex] = firstEnergy + secondEnergy;
    };

    populateCell(0U, world::centralCoreColumnSentinel, 0U, 0.0, centralRadius,
                 world::centralCoreVolumeCubicMeters(centralRadius), {0.0, 0.0, 0.0}, temperatureKelvin);
    for (std::uint32_t column = 0U; column < columnCount; ++column) {
        const double solidAngle = grid->cellSolidAnglesSteradians[column];
        const auto& direction = grid->cellDirections[column];
        const std::size_t innerCell = world::columnCellIndex(column, 0U, radialLayerCount);
        const std::size_t outerCell = world::columnCellIndex(column, 1U, radialLayerCount);
        populateCell(innerCell, column, 0U, centralRadius, midRadius,
                     world::columnCellVolumeCubicMeters(solidAngle, centralRadius, midRadius),
                     core::scaleVector(direction, world::columnCellCentroidRadiusMeters(centralRadius, midRadius)),
                     temperatureKelvin);
        populateCell(outerCell, column, 1U, midRadius, outerRadius,
                     world::columnCellVolumeCubicMeters(solidAngle, midRadius, outerRadius),
                     core::scaleVector(direction, world::columnCellCentroidRadiusMeters(midRadius, outerRadius)),
                     outerTemperature);
    }
    fields.componentOffsets[totalCells] = totalCells * 2U;

    auto recovered = thermodynamics::recoverMaterialStates(fields, laws);
    return UniformFixture{std::move(fields), std::move(*recovered)};
}

double speciesMassFractionInCell(const world::MaterialFields& fields, std::size_t cellIndex, std::uint32_t key) {
    double target = 0.0;
    double total = 0.0;
    for (const auto& entry : world::componentsAt(fields, cellIndex)) {
        total += entry.kilograms;
        if (entry.component == key) {
            target += entry.kilograms;
        }
    }
    return total > 0.0 ? (target / total) : 0.0;
}

void checkBuoyancySettlingAndFrozenTrapping(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const time::PhysicalInterval oneMegayear{
        time::ExactSeconds{0},
        time::ExactSeconds{static_cast<std::int64_t>(1'000'000.0 * chronology::secondsPerJulianYear)}};

    RadialMechanicsConfiguration settlingOnly = makeDefaultRadialMechanicsConfiguration();
    settlingOnly.enableHydrostaticEquilibrium = false;
    settlingOnly.enableTidalPotential = false;

    // 1. Hot molten uniform mixture -> dense iron sinks inward, buoyant silicate rises outward.
    auto molten =
        buildTwoLayerFixture(4500.0, laws, thermodynamics::ironComponent, thermodynamics::forsteriteComponent, 0.35);
    const double initialCentralIron = speciesMassFractionInCell(molten.fields, 0U, thermodynamics::ironComponent);
    const double initialOuterIron =
        speciesMassFractionInCell(molten.fields, world::columnCellIndex(0U, 1U, 2U), thermodynamics::ironComponent);

    const auto moltenResult = evolveRadialMechanics(molten.fields, molten.states, oneMegayear, laws, settlingOnly);
    requireSimulationCondition(failures, moltenResult.has_value(), "Molten 2-shell buoyancy settling succeeds");
    if (moltenResult) {
        const double finalCentralIron =
            speciesMassFractionInCell(moltenResult->fields, 0U, thermodynamics::ironComponent);
        const double finalOuterIron = speciesMassFractionInCell(
            moltenResult->fields, world::columnCellIndex(0U, 1U, 2U), thermodynamics::ironComponent);
        requireSimulationCondition(failures, finalCentralIron > initialCentralIron + 0.15,
                                   "Molten settling concentrates denser species inward");
        requireSimulationCondition(failures, finalOuterIron < initialOuterIron - 0.10,
                                   "Molten settling depletes denser species in outer shell");
        requireSimulationCondition(failures, moltenResult->ledger.maximumSpeciesMassRelativeError < 1.0e-14,
                                   "Molten settling conserves every species mass to < 1e-14");
        requireSimulationCondition(failures, moltenResult->ledger.gravitationalSettlingHeatingJoules > 1.0e29,
                                   "Molten settling releases positive gravitational potential heating");
        requireSimulationCondition(failures,
                                   std::abs(moltenResult->ledger.advectionEnergyResidualJoules) <
                                       1.0e-12 * moltenResult->ledger.gravitationalSettlingHeatingJoules,
                                   "Molten settling advects internal energy with zero drift");
    }

    // 2. Frozen solid mixture (#480): metal stays physically trapped even over 1 Myr.
    auto frozen =
        buildTwoLayerFixture(800.0, laws, thermodynamics::ironComponent, thermodynamics::forsteriteComponent, 0.35);
    const auto frozenResult = evolveRadialMechanics(frozen.fields, frozen.states, oneMegayear, laws, settlingOnly);
    requireSimulationCondition(failures, frozenResult.has_value(), "Frozen 2-shell settling succeeds");
    if (frozenResult) {
        const double finalOuterIron = speciesMassFractionInCell(
            frozenResult->fields, world::columnCellIndex(0U, 1U, 2U), thermodynamics::ironComponent);
        requireSimulationCondition(failures, std::abs(finalOuterIron - 0.35) < 1.0e-10,
                                   "Frozen solid shell traps dense metal with negligible drift over 1 Myr (#480)");
    }

    // 3. Hybrid hot interior + frozen outer shell (#480): outer frozen shell retains trapped metal while interior
    // drains.
    auto hybrid = buildTwoLayerFixture(4500.0, laws, thermodynamics::ironComponent, thermodynamics::forsteriteComponent,
                                       0.35, 700.0);
    const auto hybridResult = evolveRadialMechanics(hybrid.fields, hybrid.states, oneMegayear, laws, settlingOnly);
    requireSimulationCondition(failures, hybridResult.has_value(),
                               "Hybrid molten-interior + frozen-lid settling succeeds");
    if (hybridResult) {
        const double finalCentralIron =
            speciesMassFractionInCell(hybridResult->fields, 0U, thermodynamics::ironComponent);
        const double finalOuterIron = speciesMassFractionInCell(
            hybridResult->fields, world::columnCellIndex(0U, 1U, 2U), thermodynamics::ironComponent);
        requireSimulationCondition(failures, finalCentralIron > 0.50,
                                   "Molten interior differentiates inward beneath frozen outer lid");
        requireSimulationCondition(failures, std::abs(finalOuterIron - 0.35) < 1.0e-10,
                                   "Frozen outer lid retains its trapped metal above molten interior (#480)");
    }
}

void checkDataDrivenDensitySwap(int& failures) {
    static constexpr thermodynamics::MaterialEquationOfState heavyFirst{
        .component = 101U,
        .solidus = {.referenceTemperatureKelvin = 1200.0, .pressureScalePascals = 20.0e9, .exponent = 0.4},
        .liquidus = std::nullopt,
        .meltingBandKelvin = 50.0,
        .specificHeatCapacityJoulesPerKilogramKelvin = 900.0,
        .latentHeatOfFusionJoulesPerKilogram = 2.0e5,
        .referenceDensityKilogramsPerCubicMeter = 9000.0,
        .referenceBulkModulusPascals = 150.0e9,
        .bulkModulusPressureDerivative = 4.5,
        .thermalExpansionCoefficientPerKelvin = 3.0e-5,
        .meltingExpansionFraction = 0.04,
        .liquidViscosityPascalSeconds = 0.5,
        .solidReferenceViscosityPascalSeconds = 1.0e20,
        .meltPercolationThreshold = 0.40,
        .characteristicDropletDiameterMeters = 0.01,
    };
    static constexpr thermodynamics::MaterialEquationOfState lightSecond{
        .component = 102U,
        .solidus = {.referenceTemperatureKelvin = 1200.0, .pressureScalePascals = 20.0e9, .exponent = 0.4},
        .liquidus = std::nullopt,
        .meltingBandKelvin = 50.0,
        .specificHeatCapacityJoulesPerKilogramKelvin = 900.0,
        .latentHeatOfFusionJoulesPerKilogram = 2.0e5,
        .referenceDensityKilogramsPerCubicMeter = 3000.0,
        .referenceBulkModulusPascals = 150.0e9,
        .bulkModulusPressureDerivative = 4.5,
        .thermalExpansionCoefficientPerKelvin = 3.0e-5,
        .meltingExpansionFraction = 0.04,
        .liquidViscosityPascalSeconds = 0.5,
        .solidReferenceViscosityPascalSeconds = 1.0e20,
        .meltPercolationThreshold = 0.40,
        .characteristicDropletDiameterMeters = 0.01,
    };
    static constexpr thermodynamics::MaterialEquationOfState lightFirst = []() constexpr {
        auto copy = heavyFirst;
        copy.referenceDensityKilogramsPerCubicMeter = 3000.0;
        return copy;
    }();
    static constexpr thermodynamics::MaterialEquationOfState heavySecond = []() constexpr {
        auto copy = lightSecond;
        copy.referenceDensityKilogramsPerCubicMeter = 9000.0;
        return copy;
    }();

    const std::array<thermodynamics::ComponentLaw, 2> forwardLaws{
        thermodynamics::makeMaterialComponentLaw<heavyFirst>(),
        thermodynamics::makeMaterialComponentLaw<lightSecond>(),
    };
    const std::array<thermodynamics::ComponentLaw, 2> swappedLaws{
        thermodynamics::makeMaterialComponentLaw<lightFirst>(),
        thermodynamics::makeMaterialComponentLaw<heavySecond>(),
    };

    RadialMechanicsConfiguration config = makeDefaultRadialMechanicsConfiguration();
    config.enableHydrostaticEquilibrium = false;
    config.enableTidalPotential = false;
    const time::PhysicalInterval tenDays{time::ExactSeconds{0}, time::ExactSeconds{864000}};

    auto forwardFixture = buildTwoLayerFixture(4000.0, forwardLaws, 101U, 102U, 0.50);
    auto swappedFixture = buildTwoLayerFixture(4000.0, swappedLaws, 101U, 102U, 0.50);
    const auto forwardResult =
        evolveRadialMechanics(forwardFixture.fields, forwardFixture.states, tenDays, forwardLaws, config);
    const auto swappedResult =
        evolveRadialMechanics(swappedFixture.fields, swappedFixture.states, tenDays, swappedLaws, config);

    requireSimulationCondition(failures, forwardResult.has_value() && swappedResult.has_value(),
                               "Synthetic custom-material settling succeeds in both density orientations");
    if (forwardResult && swappedResult) {
        const double forwardCenter101 = speciesMassFractionInCell(forwardResult->fields, 0U, 101U);
        const double swappedCenter101 = speciesMassFractionInCell(swappedResult->fields, 0U, 101U);
        const double swappedCenter102 = speciesMassFractionInCell(swappedResult->fields, 0U, 102U);
        requireSimulationCondition(failures, forwardCenter101 > 0.55 && swappedCenter101 < 0.45,
                                   "Swapping synthetic densities reverses settling direction cleanly");
        requireSimulationCondition(failures, std::abs(forwardCenter101 - swappedCenter102) < 1.0e-12,
                                   "Swapped synthetic materials yield symmetric settling magnitude");
    }
}

void checkHydrostaticIsostasyAndTidalPotential(int& failures) {
    planetInitialization::PlanetInitializationConfiguration config{};
    config.seed = 42U;
    config.subdivisionLevel = 1U; // 42 columns
    config.radialLayerCount = 4U;
    config.mixingAmplitude = 0.0; // Strictly spherically symmetric baseline!

    const auto initialized = planetInitialization::initializePlanet(config);
    requireSimulationCondition(failures, initialized.has_value(), "Symmetric 42-col planet initializes");
    if (!initialized) {
        return;
    }
    const auto laws = thermodynamics::defaultComponentLaws();

    // 1. Thermal isostasy & contraction: cool column 0, heat column 1.
    world::MaterialFields perturbedFields = *initialized->matter->fields;
    for (std::uint32_t layer = 0U; layer < perturbedFields.radialLayerCount; ++layer) {
        const std::size_t coolCell = world::columnCellIndex(0U, layer, perturbedFields.radialLayerCount);
        const std::size_t warmCell = world::columnCellIndex(1U, layer, perturbedFields.radialLayerCount);
        perturbedFields.internalEnergyJoules[coolCell] *= 0.72;
        perturbedFields.internalEnergyJoules[warmCell] *= 1.28;
    }
    auto perturbedStates = thermodynamics::recoverMaterialStates(perturbedFields, laws);
    requireSimulationCondition(failures, perturbedStates.has_value(), "Perturbed thermal fixture recovers");

    RadialMechanicsConfiguration hydroOnly = makeDefaultRadialMechanicsConfiguration();
    hydroOnly.enableBuoyancySettling = false;
    hydroOnly.enableTidalPotential = false;
    const time::PhysicalInterval oneSecond{time::ExactSeconds{0}, time::ExactSeconds{1}};
    const auto isostasyResult = evolveRadialMechanics(perturbedFields, *perturbedStates, oneSecond, laws, hydroOnly);
    requireSimulationCondition(failures, isostasyResult.has_value(), "Hydrostatic isostasy relaxation succeeds");
    if (isostasyResult) {
        const double coolRadius = isostasyResult->fields.surfaceRadiusMeters[0];
        const double neutralRadius = isostasyResult->fields.surfaceRadiusMeters[2];
        const double warmRadius = isostasyResult->fields.surfaceRadiusMeters[1];
        requireSimulationCondition(failures, coolRadius < neutralRadius - 5000.0 && warmRadius > neutralRadius + 5000.0,
                                   "Cool column sinks into basin and warm column rises into highland (>5 km relief)");
        requireSimulationCondition(failures, isostasyResult->ledger.hydrostaticIterations < 20U,
                                   "Hydrostatic solver converges rapidly");
        // Verify compressed cool cells gained P dV heating while expanded warm cells cooled by P dV work.
        const std::size_t coolDeep = world::columnCellIndex(0U, 1U, perturbedFields.radialLayerCount);
        const std::size_t warmDeep = world::columnCellIndex(1U, 1U, perturbedFields.radialLayerCount);
        requireSimulationCondition(
            failures,
            isostasyResult->fields.internalEnergyJoules[coolDeep] > perturbedFields.internalEnergyJoules[coolDeep] &&
                isostasyResult->fields.internalEnergyJoules[warmDeep] < perturbedFields.internalEnergyJoules[warmDeep],
            "Reversible P dV work heats compressed columns and cools expanding columns");
    }

    // 2. Day-Time degree-2 prolate lunar tidal bulge at 4 R_earth Moon.
    RadialMechanicsConfiguration tidalConfig = makeDefaultRadialMechanicsConfiguration();
    tidalConfig.enableBuoyancySettling = false;
    tidalConfig.enableHydrostaticEquilibrium = true;
    tidalConfig.enableTidalPotential = true;
    const auto dayTideResult =
        evolveRadialMechanics(*initialized->matter->fields, initialized->material, oneSecond, laws, tidalConfig);
    requireSimulationCondition(failures, dayTideResult.has_value(), "Day-Time tidal relaxation succeeds");
    if (dayTideResult) {
        const auto sky = astronomy::evaluatePlanetSkyAstronomy(tidalConfig.orbitConfiguration,
                                                               time::ExactSeconds{1}.toSimulationClock());
        const auto& moonPos = sky.moon.earthCenteredPositionMeters;
        const double moonLength =
            std::sqrt(moonPos.coordinateX * moonPos.coordinateX + moonPos.coordinateY * moonPos.coordinateY +
                      moonPos.coordinateZ * moonPos.coordinateZ);
        const core::Vector3Double moonUnit{moonPos.coordinateX / moonLength, moonPos.coordinateY / moonLength,
                                           moonPos.coordinateZ / moonLength};
        const auto& grid = *dayTideResult->fields.grid;

        std::uint32_t subLunarColumn = 0U;
        std::uint32_t antiLunarColumn = 0U;
        std::uint32_t quadratureColumn = 0U;
        double maxCosine = -2.0;
        double minCosine = 2.0;
        double minAbsCosine = 2.0;
        for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
            const double cosine = core::computeDotProduct(grid.cellDirections[column], moonUnit);
            if (cosine > maxCosine) {
                maxCosine = cosine;
                subLunarColumn = column;
            }
            if (cosine < minCosine) {
                minCosine = cosine;
                antiLunarColumn = column;
            }
            if (std::abs(cosine) < minAbsCosine) {
                minAbsCosine = std::abs(cosine);
                quadratureColumn = column;
            }
        }
        const double subLunarRadius = dayTideResult->fields.surfaceRadiusMeters[subLunarColumn];
        const double antiLunarRadius = dayTideResult->fields.surfaceRadiusMeters[antiLunarColumn];
        const double quadratureRadius = dayTideResult->fields.surfaceRadiusMeters[quadratureColumn];
        requireSimulationCondition(
            failures, subLunarRadius > quadratureRadius + 50.0 && antiLunarRadius > quadratureRadius + 50.0,
            "4 R_earth Day-Time Moon raises prolate tidal bulge (>50 m at sub- and anti-lunar)");
        requireSimulationCondition(
            failures, std::abs(subLunarRadius - antiLunarRadius) < 0.25 * (subLunarRadius - quadratureRadius),
            "Prolate tidal bulge is symmetric between sub-lunar and anti-lunar hemispheres");
    }

    // 3. Deep-Time rotation-averaged tidal potential is strictly zonal with zero longitude bias.
    const time::PhysicalInterval oneMegayear{
        time::ExactSeconds{0},
        time::ExactSeconds{static_cast<std::int64_t>(1'000'000.0 * chronology::secondsPerJulianYear)}};
    const auto deepTides =
        computeColumnTidalRadialCoefficients(*initialized->matter->fields, oneMegayear, tidalConfig.orbitConfiguration);
    requireSimulationCondition(failures, deepTides.has_value(), "Deep-Time tidal potential evaluates");
    if (deepTides) {
        const auto& grid = *initialized->matter->fields->grid;
        double maxEquatorial = -std::numeric_limits<double>::infinity();
        double minPolar = std::numeric_limits<double>::infinity();
        for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
            const double absY = std::abs(grid.cellDirections[column].coordinateY);
            if (absY < 0.25) {
                maxEquatorial = std::max(maxEquatorial, (*deepTides)[column]);
            }
            if (absY > 0.85) {
                minPolar = std::min(minPolar, (*deepTides)[column]);
            }
        }
        requireSimulationCondition(failures, maxEquatorial > 0.0 && minPolar < 0.0,
                                   "Deep-Time rotation-averaged tide pulls outward at equator and inward at poles");
        // Verify exact zonal symmetry: columns with identical |y| have identical tidal coefficients.
        for (std::uint32_t first = 0U; first < grid.totalCellCount; ++first) {
            for (std::uint32_t second = first + 1U; second < grid.totalCellCount; ++second) {
                if (std::abs(std::abs(grid.cellDirections[first].coordinateY) -
                             std::abs(grid.cellDirections[second].coordinateY)) < 1.0e-12) {
                    requireSimulationCondition(failures, std::abs((*deepTides)[first] - (*deepTides)[second]) < 1.0e-22,
                                               "Deep-Time tidal potential has zero longitude bias at equal latitude");
                }
            }
        }
    }
}

void checkBitwiseMultiThreadDeterminism(int& failures) {
    const auto bitwiseEqualDouble = [](double first, double second) noexcept {
        return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
    };
    const auto bitwiseEqualVector3 = [&](const core::Vector3Double& first, const core::Vector3Double& second) noexcept {
        return bitwiseEqualDouble(first.coordinateX, second.coordinateX) &&
               bitwiseEqualDouble(first.coordinateY, second.coordinateY) &&
               bitwiseEqualDouble(first.coordinateZ, second.coordinateZ);
    };
    const auto bitwiseEqualDoubleVector = [&](const std::vector<double>& first,
                                              const std::vector<double>& second) noexcept {
        if (first.size() != second.size()) {
            return false;
        }
        for (std::size_t index = 0U; index < first.size(); ++index) {
            if (!bitwiseEqualDouble(first[index], second[index])) {
                return false;
            }
        }
        return true;
    };

    planetInitialization::PlanetInitializationConfiguration config{};
    config.seed = 42U;
    config.subdivisionLevel = 3U; // 642 columns x 8 layers = 5,137 cells (> Barnes-Hut direct limit)
    config.radialLayerCount = 8U;
    config.mixingAmplitude = 0.05;

    const auto initialized = planetInitialization::initializePlanet(config);
    requireSimulationCondition(failures, initialized.has_value(), "642-col planet initializes for determinism check");
    if (!initialized) {
        return;
    }

    core::WorkQueue fourThreadQueue{4U};
    core::WorkQueue eightThreadQueue{8U};

    // 1. GravityMechanics bitwise identity (single-threaded vs 4-thread and 8-thread WorkQueue).
    const auto gravityField = gravity::assembleGravityField(initialized->matter->fields);
    requireSimulationCondition(failures, gravityField.has_value(), "Gravity field assembles for determinism check");
    if (gravityField) {
        const auto singleGravity = gravity::gravityMechanicsWithDiagnostics(*gravityField, {}, nullptr);
        const auto parallelGravity = gravity::gravityMechanicsWithDiagnostics(*gravityField, {}, &fourThreadQueue);
        const auto eightThreadGravity = gravity::gravityMechanicsWithDiagnostics(*gravityField, {}, &eightThreadQueue);
        requireSimulationCondition(
            failures, singleGravity.has_value() && parallelGravity.has_value() && eightThreadGravity.has_value(),
            "Single- and multi-threaded Barnes-Hut gravity succeed");
        const auto gravityBitwiseEqual = [&](const gravity::GravityMechanics& first,
                                             const gravity::GravityMechanics& second) noexcept {
            if (!bitwiseEqualDouble(first.potentialEnergyJoules, second.potentialEnergyJoules) ||
                first.volumes.size() != second.volumes.size()) {
                return false;
            }
            for (std::size_t index = 0U; index < first.volumes.size(); ++index) {
                const auto& left = first.volumes[index];
                const auto& right = second.volumes[index];
                if (!bitwiseEqualVector3(left.centroidMeters, right.centroidMeters) ||
                    !bitwiseEqualVector3(left.meanAccelerationMetersPerSecondSquared,
                                         right.meanAccelerationMetersPerSecondSquared) ||
                    !bitwiseEqualVector3(left.forceNewtons, right.forceNewtons) ||
                    !bitwiseEqualVector3(left.torqueAboutCentroidNewtonMeters, right.torqueAboutCentroidNewtonMeters) ||
                    !bitwiseEqualDouble(left.selfEnergyJoules, right.selfEnergyJoules)) {
                    return false;
                }
            }
            return true;
        };
        if (singleGravity && parallelGravity && eightThreadGravity) {
            requireSimulationCondition(failures,
                                       gravityBitwiseEqual(*singleGravity, *parallelGravity) &&
                                           gravityBitwiseEqual(*singleGravity, *eightThreadGravity),
                                       "Barnes-Hut gravity is 100% bitwise identical across 1, 4, and 8 threads");
        }
    }

    // 2. recoverMaterialStates bitwise identity (single-threaded vs 4-thread WorkQueue).
    const auto singleRecovery = thermodynamics::recoverMaterialStates(*initialized->matter->fields, nullptr);
    const auto parallelRecovery = thermodynamics::recoverMaterialStates(*initialized->matter->fields, &fourThreadQueue);
    requireSimulationCondition(failures, singleRecovery.has_value() && parallelRecovery.has_value(),
                               "Single- and multi-threaded material state recovery succeed");
    if (singleRecovery && parallelRecovery) {
        bool recoveryBitwiseEqual = singleRecovery->size() == parallelRecovery->size();
        for (std::size_t index = 0U; recoveryBitwiseEqual && index < singleRecovery->size(); ++index) {
            const auto& first = (*singleRecovery)[index];
            const auto& second = (*parallelRecovery)[index];
            recoveryBitwiseEqual =
                bitwiseEqualDouble(first.pressurePascals, second.pressurePascals) &&
                bitwiseEqualDouble(first.temperatureKelvin, second.temperatureKelvin) &&
                bitwiseEqualDouble(first.densityKilogramsPerCubicMeter, second.densityKilogramsPerCubicMeter) &&
                bitwiseEqualDouble(first.specificEntropyJoulesPerKilogramKelvin,
                                   second.specificEntropyJoulesPerKilogramKelvin);
        }
        requireSimulationCondition(failures, recoveryBitwiseEqual,
                                   "recoverMaterialStates is 100% bitwise identical across 1 vs 4 threads");
    }

    // 3. evolveRadialMechanics bitwise identity (single-threaded vs 4-thread WorkQueue).
    const time::PhysicalInterval oneMegayear{
        time::ExactSeconds{0},
        time::ExactSeconds{static_cast<std::int64_t>(1'000'000.0 * chronology::secondsPerJulianYear)}};
    const auto singleRadial =
        evolveRadialMechanics(*initialized->matter->fields, initialized->material, oneMegayear, {}, nullptr);
    const auto parallelRadial =
        evolveRadialMechanics(*initialized->matter->fields, initialized->material, oneMegayear, {}, &fourThreadQueue);
    requireSimulationCondition(failures, singleRadial.has_value() && parallelRadial.has_value(),
                               "Single- and multi-threaded evolveRadialMechanics succeed");
    if (singleRadial && parallelRadial) {
        const auto& leftLedger = singleRadial->ledger;
        const auto& rightLedger = parallelRadial->ledger;
        const bool exactLedger =
            bitwiseEqualDouble(leftLedger.gravitationalSettlingHeatingJoules,
                               rightLedger.gravitationalSettlingHeatingJoules) &&
            bitwiseEqualDouble(leftLedger.pressureVolumeWorkJoules, rightLedger.pressureVolumeWorkJoules) &&
            bitwiseEqualDouble(leftLedger.mechanicalCompressionWorkJoules,
                               rightLedger.mechanicalCompressionWorkJoules) &&
            bitwiseEqualDouble(leftLedger.gravitationalBindingEnergyBeforeJoules,
                               rightLedger.gravitationalBindingEnergyBeforeJoules) &&
            bitwiseEqualDouble(leftLedger.gravitationalBindingEnergyAfterJoules,
                               rightLedger.gravitationalBindingEnergyAfterJoules) &&
            bitwiseEqualDouble(leftLedger.gravitationalBindingEnergyChangeJoules,
                               rightLedger.gravitationalBindingEnergyChangeJoules) &&
            bitwiseEqualDouble(leftLedger.advectionEnergyResidualJoules, rightLedger.advectionEnergyResidualJoules) &&
            bitwiseEqualDouble(leftLedger.netInternalEnergyChangeJoules, rightLedger.netInternalEnergyChangeJoules) &&
            bitwiseEqualDouble(leftLedger.balanceResidualJoules, rightLedger.balanceResidualJoules) &&
            bitwiseEqualDouble(leftLedger.totalSettledMassKilograms, rightLedger.totalSettledMassKilograms) &&
            bitwiseEqualDouble(leftLedger.maximumSpeciesMassRelativeError,
                               rightLedger.maximumSpeciesMassRelativeError) &&
            bitwiseEqualDouble(leftLedger.meanSurfaceRadiusBeforeMeters, rightLedger.meanSurfaceRadiusBeforeMeters) &&
            bitwiseEqualDouble(leftLedger.meanSurfaceRadiusAfterMeters, rightLedger.meanSurfaceRadiusAfterMeters) &&
            bitwiseEqualDouble(leftLedger.maximumSurfaceDisplacementMeters,
                               rightLedger.maximumSurfaceDisplacementMeters) &&
            leftLedger.settlingSubstepCount == rightLedger.settlingSubstepCount &&
            leftLedger.hydrostaticIterations == rightLedger.hydrostaticIterations;
        bool exactComponents = singleRadial->fields.components.size() == parallelRadial->fields.components.size();
        for (std::size_t index = 0U; exactComponents && index < singleRadial->fields.components.size(); ++index) {
            exactComponents = singleRadial->fields.components[index].component ==
                                  parallelRadial->fields.components[index].component &&
                              bitwiseEqualDouble(singleRadial->fields.components[index].kilograms,
                                                 parallelRadial->fields.components[index].kilograms);
        }
        requireSimulationCondition(failures,
                                   bitwiseEqualDouble(singleRadial->fields.coreInnerRadiusMeters,
                                                      parallelRadial->fields.coreInnerRadiusMeters) &&
                                       exactLedger && exactComponents &&
                                       bitwiseEqualDoubleVector(singleRadial->fields.surfaceRadiusMeters,
                                                                parallelRadial->fields.surfaceRadiusMeters) &&
                                       bitwiseEqualDoubleVector(singleRadial->fields.internalEnergyJoules,
                                                                parallelRadial->fields.internalEnergyJoules) &&
                                       bitwiseEqualDoubleVector(singleRadial->fields.volumeCubicMeters,
                                                                parallelRadial->fields.volumeCubicMeters),
                                   "evolveRadialMechanics is 100% bitwise identical across 1 vs 4 threads");
    }
}

void checkAdiabaticEnthalpyAndCoreGeometryContracts(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();
    const auto validatedLaws = thermodynamics::validateComponentLaws(laws).value();

    // 1. Isobaric heating (Delta P == 0) -> effective c_p == exact c_p (zero 2.57x core inflation).
    {
        const std::array ironCell{world::ComponentMass{thermodynamics::ironComponent, 1.0e20}};
        const auto boundIron = thermodynamics::bindComposition(ironCell, validatedLaws).value();
        constexpr double corePressure = 300.0e9;
        const double heatCapacity =
            1.0e20 * thermodynamics::ironEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin;
        const double initialTemperature = 4000.0;
        const double addedDeltaTemperature = 200.0;
        const double initialEnthalpy = heatCapacity * initialTemperature;
        const double heatedEnthalpy = initialEnthalpy + heatCapacity * addedDeltaTemperature;

        const auto relaxed = solveCellAdiabaticVolume(boundIron, corePressure, heatedEnthalpy, corePressure);
        const double finalTemperature =
            thermodynamics::solveTemperatureForInternalEnergy(boundIron, corePressure, relaxed.internalEnergyJoules);
        const double effectiveHeatCapacity =
            (heatedEnthalpy - initialEnthalpy) / std::max(finalTemperature - initialTemperature, 1.0e-12);
        requireSimulationNear(failures, "Isobaric core heating has zero enthalpy work (Delta H == 0)",
                              relaxed.internalEnergyJoules, heatedEnthalpy, 1.0e-14 * heatedEnthalpy, "J");
        requireSimulationNear(failures, "Isobaric core effective c_p equals exact c_p (no 2.57x inflation)",
                              effectiveHeatCapacity, heatCapacity, 1.0e-13 * heatCapacity, "J/K");

        // 2. Reversible adiabatic compression/decompression P1 -> P2 -> P1 returns H_th and T cleanly (solid &
        // melting).
        const auto compressedSolid = solveCellAdiabaticVolume(boundIron, 0.0, initialEnthalpy, 300.0e9);
        const auto decompressedSolid =
            solveCellAdiabaticVolume(boundIron, 300.0e9, compressedSolid.internalEnergyJoules, 0.0);
        requireSimulationNear(failures, "Reversible adiabatic solid cycle 0 -> 300 -> 0 GPa returns H_th",
                              decompressedSolid.internalEnergyJoules, initialEnthalpy, 1.0e-13 * initialEnthalpy, "J");
        requireSimulationCondition(failures, compressedSolid.internalEnergyJoules > initialEnthalpy,
                                   "Adiabatic compression heats iron core");

        const std::array mantleCell{world::ComponentMass{thermodynamics::forsteriteComponent, 1.0e20}};
        const auto boundMantle = thermodynamics::bindComposition(mantleCell, validatedLaws).value();
        // Start liquid at 10 GPa (T_liq(10 GPa) ~ 2530 K) and compress into solid/mush at 150 GPa, then decompress.
        const double startEnergy =
            1.0e20 * (thermodynamics::forsteriteEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin * 2800.0 +
                      thermodynamics::forsteriteEquationOfState.latentHeatOfFusionJoulesPerKilogram);
        const auto compressedMelting = solveCellAdiabaticVolume(boundMantle, 10.0e9, startEnergy, 150.0e9);
        const auto decompressedMelting =
            solveCellAdiabaticVolume(boundMantle, 150.0e9, compressedMelting.internalEnergyJoules, 10.0e9);
        requireSimulationNear(failures, "Reversible adiabatic melting-band cycle 10 -> 150 -> 10 GPa returns H_th",
                              decompressedMelting.internalEnergyJoules, startEnergy, 1.0e-12 * startEnergy, "J");
    }

    // 3. Exact volume-averaged spherical core self-pressure coefficient 0.4 (2/5) in hydrostatic equilibrium.
    {
        planetInitialization::PlanetInitializationConfiguration symmetricConfig{};
        symmetricConfig.seed = 7U;
        symmetricConfig.subdivisionLevel = 1U;
        symmetricConfig.radialLayerCount = 4U;
        symmetricConfig.mixingAmplitude = 0.0;
        const auto planet = planetInitialization::initializePlanet(symmetricConfig);
        requireSimulationCondition(failures, planet.has_value(), "Symmetric planet initializes for core 2/5 check");
        if (planet) {
            RadialMechanicsConfiguration hydroOnly = makeDefaultRadialMechanicsConfiguration();
            hydroOnly.enableBuoyancySettling = false;
            hydroOnly.enableTidalPotential = false;
            const auto relaxed = evolveRadialMechanics(*planet->matter->fields, planet->material,
                                                       {time::ExactSeconds{0}, time::ExactSeconds{1}}, laws, hydroOnly);
            requireSimulationCondition(failures, relaxed.has_value(), "Hydrostatic core 2/5 relaxation succeeds");
            if (relaxed) {
                const auto& fields = relaxed->fields;
                const auto& grid = *fields.grid;
                const double coreRadius = fields.coreInnerRadiusMeters;
                double coreMass = 0.0;
                for (const auto& entry : world::componentsAt(fields, 0U)) {
                    coreMass += entry.kilograms;
                }
                constexpr double gravitationalConstant =
                    gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
                const double coreSelfPressure = (3.0 * gravitationalConstant * coreMass * coreMass) /
                                                (8.0 * std::numbers::pi * std::pow(coreRadius, 4));
                // Independently integrate symmetric shell overburden down to core boundary r = R_c.
                const std::uint32_t layerCount = fields.radialLayerCount;
                const std::uint32_t columnCount = grid.totalCellCount;
                std::vector<double> shellMasses(layerCount, 0.0);
                std::vector<double> enclosedBelow(layerCount + 1U, 0.0);
                enclosedBelow[0] = coreMass;
                for (std::uint32_t layer = 0U; layer < layerCount; ++layer) {
                    double layerMass = 0.0;
                    for (std::uint32_t col = 0U; col < columnCount; ++col) {
                        for (const auto& entry :
                             world::componentsAt(fields, world::columnCellIndex(col, layer, layerCount))) {
                            layerMass += entry.kilograms;
                        }
                    }
                    shellMasses[layer] = layerMass;
                    enclosedBelow[layer + 1U] = enclosedBelow[layer] + layerMass;
                }
                double overburdenAtCoreBoundary = 0.0;
                for (std::uint32_t reverseStep = 0U; reverseStep < layerCount; ++reverseStep) {
                    const std::uint32_t layer = layerCount - 1U - reverseStep;
                    const std::size_t cell = world::columnCellIndex(0U, layer, layerCount);
                    const double innerR = fields.innerRadiusMeters[cell];
                    const double outerR = fields.outerRadiusMeters[cell];
                    const double midR = 0.5 * (innerR + outerR);
                    const double gravityMid =
                        gravitationalConstant * (enclosedBelow[layer] + 0.5 * shellMasses[layer]) / (midR * midR);
                    double cellMass = 0.0;
                    for (const auto& entry : world::componentsAt(fields, cell)) {
                        cellMass += entry.kilograms;
                    }
                    overburdenAtCoreBoundary +=
                        (cellMass / fields.volumeCubicMeters[cell]) * gravityMid * (outerR - innerR);
                }
                const double expectedMeanCorePressure = overburdenAtCoreBoundary + 0.4 * coreSelfPressure;
                requireSimulationNear(failures, "Central core mean pressure matches exact P(R_c) + 0.4 * P_self",
                                      relaxed->states[0].pressurePascals, expectedMeanCorePressure,
                                      1.0e-3 * expectedMeanCorePressure, "Pa");
                requireSimulationCondition(failures, relaxed->ledger.adiabaticEnergyFloorClampCount == 0U,
                                           "Exact enthalpy adiabat incurs zero negative-energy floor clamps");
            }
        }
    }
}

void checkNonTautologicalEnergyLoveTidesAndSmoothMiscibility(int& failures) {
    const auto laws = thermodynamics::defaultComponentLaws();

    // 1. CEB-05: Independent gravitational binding energy change vs mechanical compression work on uniform contraction.
    {
        planetInitialization::PlanetInitializationConfiguration planetConfiguration{};
        planetConfiguration.seed = 11U;
        planetConfiguration.subdivisionLevel = 1U;
        planetConfiguration.radialLayerCount = 8U;
        planetConfiguration.mixingAmplitude = 0.0;
        const auto initialized = planetInitialization::initializePlanet(planetConfiguration);
        requireSimulationCondition(failures, initialized.has_value(), "CEB-05 symmetric planet initializes");
        if (initialized) {
            world::MaterialFields cooledFields = *initialized->matter->fields;
            for (double& cellEnergy : cooledFields.internalEnergyJoules) {
                cellEnergy *= 0.85;
            }
            const auto cooledStates = thermodynamics::recoverMaterialStates(cooledFields, laws);
            requireSimulationCondition(failures, cooledStates.has_value(), "CEB-05 cooled states recover");
            if (cooledStates) {
                const double independentBindingBefore =
                    computeSphericalShellGravitationalBindingEnergyJoules(cooledFields);
                RadialMechanicsConfiguration hydroOnly = makeDefaultRadialMechanicsConfiguration();
                hydroOnly.enableBuoyancySettling = false;
                hydroOnly.enableTidalPotential = false;
                const auto relaxed = evolveRadialMechanics(
                    cooledFields, *cooledStates, {time::ExactSeconds{0}, time::ExactSeconds{1}}, laws, hydroOnly);
                requireSimulationCondition(failures, relaxed.has_value(), "CEB-05 hydrostatic contraction succeeds");
                if (relaxed) {
                    const double independentBindingAfter =
                        computeSphericalShellGravitationalBindingEnergyJoules(relaxed->fields);
                    const double independentBindingDelta = independentBindingAfter - independentBindingBefore;
                    requireSimulationNear(failures, "Ledger gravitational binding change matches independent shells",
                                          relaxed->ledger.gravitationalBindingEnergyChangeJoules,
                                          independentBindingDelta, 1.0e-13 * std::abs(independentBindingBefore), "J");
                    const double releasedGravitationalEnergy = -independentBindingDelta;
                    const double mechanicalWork = relaxed->ledger.mechanicalCompressionWorkJoules;
                    requireSimulationCondition(
                        failures,
                        releasedGravitationalEnergy > 1.0e28 && mechanicalWork > 1.0e28 &&
                            std::abs(mechanicalWork - releasedGravitationalEnergy) <
                                0.05 * releasedGravitationalEnergy &&
                            std::abs(relaxed->ledger.balanceResidualJoules) <
                                1.0e-12 * std::max(std::abs(relaxed->ledger.netInternalEnergyChangeJoules), 1.0),
                        "CEB-05: Radial contraction releases gravitational binding energy matching mechanical P dV "
                        "work within 5% discrete shell error and conserves independent adiabatic enthalpy to < 1e-12");
                }
            }
        }
    }

    // 2. CEB-06: Love (1909) / Murray & Dermott (1999) h_2 tidal bulge amplitude (fluid vs solid) and configured orbit.
    {
        auto measureDayTimeBulge = [&](double temperatureKelvin, double& measuredContrastMetersOut,
                                       double& expectedFluidContrastMetersOut, double& speciesMassErrorOut) -> bool {
            auto fixture = buildTwoLayerFixture(temperatureKelvin, laws, thermodynamics::ironComponent,
                                                thermodynamics::forsteriteComponent, 0.30);
            RadialMechanicsConfiguration hydrostaticConfiguration = makeDefaultRadialMechanicsConfiguration();
            hydrostaticConfiguration.enableBuoyancySettling = false;
            hydrostaticConfiguration.enableHydrostaticEquilibrium = true;
            hydrostaticConfiguration.enableTidalPotential = false;
            const time::PhysicalInterval oneSecond{time::ExactSeconds{0}, time::ExactSeconds{1}};
            const auto baseline =
                evolveRadialMechanics(fixture.fields, fixture.states, oneSecond, laws, hydrostaticConfiguration);
            if (!baseline) {
                return false;
            }
            RadialMechanicsConfiguration tidalConfiguration = hydrostaticConfiguration;
            tidalConfiguration.enableTidalPotential = true;
            const auto tidalCoefficients = computeColumnTidalRadialCoefficients(baseline->fields, oneSecond,
                                                                                tidalConfiguration.orbitConfiguration);
            const auto tidallyRelaxed =
                evolveRadialMechanics(baseline->fields, baseline->states, oneSecond, laws, tidalConfiguration);
            if (!tidalCoefficients || !tidallyRelaxed) {
                return false;
            }
            const auto& grid = *tidallyRelaxed->fields.grid;
            std::uint32_t maximumColumn = 0U;
            std::uint32_t minimumColumn = 0U;
            for (std::uint32_t columnIndex = 1U; columnIndex < grid.totalCellCount; ++columnIndex) {
                if ((*tidalCoefficients)[columnIndex] > (*tidalCoefficients)[maximumColumn]) {
                    maximumColumn = columnIndex;
                }
                if ((*tidalCoefficients)[columnIndex] < (*tidalCoefficients)[minimumColumn]) {
                    minimumColumn = columnIndex;
                }
            }
            const double meanRadius = baseline->ledger.meanSurfaceRadiusAfterMeters;
            double totalPlanetMass = 0.0;
            for (std::size_t cellIndex = 0U; cellIndex < world::cellCount(baseline->fields); ++cellIndex) {
                totalPlanetMass += world::cellMassKilograms(baseline->fields, cellIndex);
            }
            const double surfaceGravity = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared *
                                          totalPlanetMass / (meanRadius * meanRadius);
            const double tidalContrast = (*tidalCoefficients)[maximumColumn] - (*tidalCoefficients)[minimumColumn];
            expectedFluidContrastMetersOut =
                0.5 * fluidDegreeTwoTidalLoveNumber * tidalContrast * meanRadius * meanRadius / surfaceGravity;
            measuredContrastMetersOut = tidallyRelaxed->fields.surfaceRadiusMeters[maximumColumn] -
                                        tidallyRelaxed->fields.surfaceRadiusMeters[minimumColumn];
            speciesMassErrorOut = tidallyRelaxed->ledger.maximumSpeciesMassRelativeError;
            return true;
        };

        double fluidContrast = 0.0;
        double expectedFluidContrast = 0.0;
        double fluidMassError = 1.0;
        double solidContrast = 0.0;
        double expectedSolidBaseContrast = 0.0;
        double solidMassError = 1.0;
        // 7,000 K exceeds Fiquet (2010) ~5,400 K lower-mantle liquidus across both layers (100% fluid, h_2 = 1.93),
        // while 600 K is 100% solid elastic (h_2 = 0.61). Compare each contrast against its own baseline radius/gravity
        // and verify the dimensionless Love-number ratio h_2^solid / h_2^fluid = 0.61 / 1.93 = 0.316.
        const bool fluidSucceeded = measureDayTimeBulge(7000.0, fluidContrast, expectedFluidContrast, fluidMassError);
        const bool solidSucceeded =
            measureDayTimeBulge(600.0, solidContrast, expectedSolidBaseContrast, solidMassError);
        const double expectedSolidContrast = expectedSolidBaseContrast * solidElasticTidalYieldFactor;
        const double effectiveSolidToFluidLoveRatio =
            expectedSolidBaseContrast > 0.0 ? (solidContrast / expectedSolidBaseContrast) : 0.0;
        requireSimulationCondition(
            failures,
            fluidSucceeded && solidSucceeded && expectedFluidContrast > 2000.0 &&
                std::abs(fluidContrast - expectedFluidContrast) < 0.02 * expectedFluidContrast &&
                std::abs(solidContrast - expectedSolidContrast) < 0.02 * expectedSolidContrast &&
                std::abs(effectiveSolidToFluidLoveRatio - solidElasticTidalYieldFactor) < 0.01 &&
                fluidMassError < 1.0e-14 && solidMassError < 1.0e-14,
            "CEB-06: Fluid (h_2=1.93) and solid (h_2=0.61) tidal bulges match Love (1909) within 2% with exact "
            "mass conservation");

        // Configured orbital semi-major axis (via Kepler III orbitalPeriodSeconds) scales solar tides without 1 AU
        // hardcode: halving orbitalPeriodSeconds reduces a^3 by 4x and multiplies solar tidal coefficients by 4.0x.
        auto orbitFixture = buildTwoLayerFixture(1500.0, laws, thermodynamics::ironComponent,
                                                 thermodynamics::forsteriteComponent, 0.30);
        auto referenceOrbit = astronomy::makeInitialOrbitConfiguration();
        referenceOrbit.moonMassKilograms = 0.0;
        referenceOrbit.fixedSolarOrbit = astronomy::SolarOrbitElements{
            .eccentricity = 0.0,
            .axialObliquityRadians = 0.0,
            .perihelionLongitudeRadians = 0.0,
            .source = astronomy::SolarOrbitElements::Source::Prescribed,
        };
        auto tightOrbit = referenceOrbit;
        tightOrbit.orbitalPeriodSeconds = 0.5 * referenceOrbit.orbitalPeriodSeconds;

        const time::PhysicalInterval deepInterval{
            time::ExactSeconds{0},
            time::ExactSeconds{static_cast<std::int64_t>(100'000.0 * chronology::secondsPerJulianYear)}};
        const time::PhysicalInterval dayInterval{time::ExactSeconds{0}, time::ExactSeconds{1}};
        const auto referenceDeep =
            computeColumnTidalRadialCoefficients(orbitFixture.fields, deepInterval, referenceOrbit);
        const auto tightDeep = computeColumnTidalRadialCoefficients(orbitFixture.fields, deepInterval, tightOrbit);
        const auto referenceDay =
            computeColumnTidalRadialCoefficients(orbitFixture.fields, dayInterval, referenceOrbit);
        const auto tightDay = computeColumnTidalRadialCoefficients(orbitFixture.fields, dayInterval, tightOrbit);
        requireSimulationCondition(failures, referenceDeep && tightDeep && referenceDay && tightDay,
                                   "CEB-06: Solar-only tidal coefficients evaluate for configured orbits");
        if (referenceDeep && tightDeep && referenceDay && tightDay) {
            double maxDeepBefore = 0.0;
            double maxDeepAfter = 0.0;
            double maxDayBefore = 0.0;
            double maxDayAfter = 0.0;
            for (std::size_t index = 0U; index < referenceDeep->size(); ++index) {
                maxDeepBefore = std::max(maxDeepBefore, std::abs((*referenceDeep)[index]));
                maxDeepAfter = std::max(maxDeepAfter, std::abs((*tightDeep)[index]));
                maxDayBefore = std::max(maxDayBefore, std::abs((*referenceDay)[index]));
                maxDayAfter = std::max(maxDayAfter, std::abs((*tightDay)[index]));
            }
            requireSimulationNear(failures, "CEB-06 Deep-Time solar tide scales by 4x on half orbital period",
                                  maxDeepAfter / std::max(maxDeepBefore, 1.0e-30), 4.0, 1.0e-10, "ratio");
            requireSimulationNear(failures, "CEB-06 Day-Time solar tide scales by 4x on half orbital period",
                                  maxDayAfter / std::max(maxDayBefore, 1.0e-30), 4.0, 1.0e-4, "ratio");
        }
    }

    // 3. CEB-07: Smooth cubic Hermite miscibility transition across [0.40, 0.60] (no cliff at liquidFraction == 0.50).
    {
        const std::array<const thermodynamics::MaterialEquationOfState*, 2> silicatePair{
            &thermodynamics::forsteriteEquationOfState,
            &thermodynamics::basaltEquationOfState,
        };
        const std::array<double, 2> equalMasses{1.0e18, 1.0e18};
        constexpr double probePressurePascals = 2.0e9;
        const auto [solidusKelvin, liquidusKelvin] = thermodynamics::solidusAndLiquidusTemperaturesKelvin(
            thermodynamics::forsteriteEquationOfState, probePressurePascals);
        auto evaluateAtForsteriteLiquidFraction = [&](double targetLiquidFraction) -> double {
            const double temperatureKelvin = solidusKelvin + targetLiquidFraction * (liquidusKelvin - solidusKelvin);
            std::array<double, 2> deltaMasses{};
            const RadialInterfaceInputs inputs{
                .innerSpeciesMassesKilograms = equalMasses,
                .outerSpeciesMassesKilograms = equalMasses,
                .speciesEquations = silicatePair,
                .innerPressurePascals = probePressurePascals,
                .outerPressurePascals = probePressurePascals,
                .innerTemperatureKelvin = temperatureKelvin,
                .outerTemperatureKelvin = temperatureKelvin,
                .innerViscosityPascalSeconds = 100.0,
                .outerViscosityPascalSeconds = 100.0,
                .innerThicknessMeters = 50'000.0,
                .outerThicknessMeters = 50'000.0,
                .radialLeverArmMeters = 50'000.0,
                .interfaceAreaSquareMeters = 1.0e11,
                .interfaceGravityMetersPerSecondSquared = 9.81,
                .substepDurationSeconds = 1.0e8,
                .maximumFractionPerSubstep = 0.45,
            };
            return evaluateRadialInterfaceExchange(inputs, deltaMasses).settledDenseMassKilograms;
        };
        const double settledAtSolidMush = evaluateAtForsteriteLiquidFraction(0.39);
        const double settledJustBelowHalf = evaluateAtForsteriteLiquidFraction(0.499);
        const double settledJustAboveHalf = evaluateAtForsteriteLiquidFraction(0.501);
        const double settledAtMiscibleLiquid = evaluateAtForsteriteLiquidFraction(0.61);
        const double jumpAcrossHalf =
            std::abs(settledJustAboveHalf - settledJustBelowHalf) / std::max(settledJustBelowHalf, 1.0);
        requireSimulationCondition(
            failures,
            settledAtSolidMush > 0.0 && settledJustBelowHalf > 0.0 && settledJustAboveHalf > 0.0 &&
                jumpAcrossHalf < 0.05 && settledAtMiscibleLiquid == 0.0,
            "CEB-07: Settling miscibility transitions smoothly across [0.40, 0.60] with zero jump at phi == 0.50");
    }
}

} // namespace

int runRadialMechanicsCoreTests() {
    int failures = 0;
    checkBuoyancySettlingAndFrozenTrapping(failures);
    checkDataDrivenDensitySwap(failures);
    checkHydrostaticIsostasyAndTidalPotential(failures);
    checkBitwiseMultiThreadDeterminism(failures);
    checkAdiabaticEnthalpyAndCoreGeometryContracts(failures);
    checkNonTautologicalEnergyLoveTidesAndSmoothMiscibility(failures);
    return failures;
}

} // namespace derivean::simulation::test
