// 343 lines. The same four-wall load drives the analytic balance, contact rotation and admission retries.
#include "SimulationTestSupport.hpp"
#include "fault-history/fn/AdvectFault.hpp"
#include "fault-history/fn/FaultHistory.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-transport/fn/TransportMantle.hpp"
#include "planet-material/fn/BuildPlanetMaterials.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "silicate-strength/fn/SilicateStrength.hpp"
#include "world-grid/fn/Panel.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

namespace derivean::simulation::test {
namespace {

using namespace planet;

// An odd panel centres the load. Resolve enough of the upper normal
// mode to fracture the central stock and reverse a competing request.
constexpr unsigned width = 31;
constexpr auto top = mantleLayers - 1;
constexpr double seconds = 2.e10;
constexpr double viscosity = 1.e21;
constexpr double radius = planetReferenceRadiusMeters;
constexpr double halfAngle = std::numbers::pi / (4. * width);

const auto center = world::surfaceIndex(width, 0, width / 2, width / 2);

double halfArc() {
    return std::atan(std::sin(halfAngle));
}

bool balanced(const SilicateColumnState& opening, const SilicateColumnState& closing) {
    // Planetary totals overflow a local count. Only the small differences accumulate here.
    world::QuantityCount mass{}, energy{};
    for (std::size_t index = 0; index < opening.massCounts.size(); ++index) {
        if (__builtin_add_overflow(mass, closing.massCounts[index] - opening.massCounts[index], &mass) ||
            __builtin_add_overflow(energy, closing.energyCounts[index] - opening.energyCounts[index], &energy)) {
            return false;
        }
    }
    return mass == 0 && energy == 0;
}

bool sameOpening(const MantleWorkspace& before, const MantleWorkspace& after) {
    return before.responses == after.responses && before.rates == after.rates &&
           before.upperResistancePascalsPerVolumeRate == after.upperResistancePascalsPerVolumeRate &&
           before.faults.openingSpecificEnergy == after.faults.openingSpecificEnergy &&
           sameFaultState(before.faults.state, after.faults.state);
}

MantleFlow transport(int& failures, const PlanetMaterials& materials, SilicateColumnState& columns,
                     MantleWorkspace& workspace) {
    const auto opening = columns;
    const auto inputs = workspace;
    MantleFlow flow;
    if (!transportMantle(columns, materials, workspace.responses, workspace.rates,
                         workspace.upperResistancePascalsPerVolumeRate, seconds, workspace, &flow)) {
        throw std::runtime_error("Rejected coupled transport");
    }
    const auto& exchange = workspace.plate.exchange;
    requireSimulationCondition(
        failures,
        exchange.size() == opening.heightMeters.size() &&
            std::ranges::equal(exchange, flow.openingDynamicSupportMeters, {},
                               &SurfaceExchange::dynamicSupportMeters) &&
            std::ranges::equal(exchange, flow.openingUpperSupportMeters, {}, &SurfaceExchange::upperSupportMeters),
        "The interval records both support readings directly from every opening column");
    requireSimulationCondition(failures, balanced(opening, columns), "Mass and internal energy close in exact counts");
    requireSimulationCondition(failures, sameOpening(inputs, workspace),
                               "Keep opening contacts, heat, rates and resistances");
    return flow;
}

void checkRejection(int& failures, const PlanetMaterials& materials, const SilicateColumnState& opening,
                    MantleWorkspace& workspace) {
    // Restore only the damaged input. The next valid request reuses all scratch storage.
    const auto reject = [&](auto& input, const auto& invalid, const char* description) {
        auto original = std::exchange(input, invalid);
        auto columns = opening;
        const auto inputs = workspace;
        requireSimulationCondition(
            failures,
            !transportMantle(columns, materials, workspace.responses, workspace.rates,
                             workspace.upperResistancePascalsPerVolumeRate, seconds, workspace, nullptr) &&
                columns.massCounts == opening.massCounts && columns.energyCounts == opening.energyCounts &&
                columns.heightMeters == opening.heightMeters && columns.massKilograms == opening.massKilograms &&
                sameOpening(inputs, workspace),
            description);
        input = std::move(original);
    };
    reject(workspace.upperResistancePascalsPerVolumeRate.back(), 0., "Reject zero loop resistance");
    reject(workspace.rates, std::vector<double>{}, "Reject missing loops");
    reject(workspace.faults.openingSpecificEnergy.back(), std::numeric_limits<double>::infinity(),
           "Reject nonfinite opening heat");
    reject(workspace.faults.state.markers.front().depthMeters, 0., "Reject a fracture without depth");
}

void checkDirection(int& failures, const PlanetState& state, const SilicateColumnState& opening,
                    const SilicateColumnState& closing, MantleWorkspace& workspace) {
    const auto& grid = *state.grid;
    const auto& network = *state.materials->network;
    auto history = workspace.faults;
    history.openingHeightsMeters = opening.heightMeters;
    if (!evolveFaults(history, grid, network, closing, workspace.faceMassCounts, {}, seconds, nullptr) ||
        !history.state.markers[center].tensileFailure || !(history.state.markers[center].response.openingMeters > 0.)) {
        throw std::runtime_error("The spreading central stock did not open a tensile contact");
    }

    // Repeat the same load with the resulting open contact in two orientations.
    // The full sample and a half-length intact sample now occupy the same cell.
    auto& markers = workspace.faults.state.markers;
    markers.front() = history.state.markers[center];
    markers.front().normal = {0., 1., 0.};
    markers[center] = {.direction = markers.front().direction,
                       .normal = {0., 0., 1.},
                       .lengthMeters = markers.front().lengthMeters / 2.};
    const auto sample = [&] {
        if (!validFaultState(workspace.faults.state, grid, {seconds})) {
            throw std::runtime_error("Invalid shared contact samples");
        }
        auto columns = opening;
        const auto flow = transport(failures, *state.materials, columns, workspace);
        const auto thickness = radius - referenceRadiiMeters[top] + opening.heightMeters[center];
        const double expected = 0.8 * history.state.markers[center].depthMeters / thickness;
        requireSimulationNear(failures, "Opening depth weighted by the two actual sample areas",
                              workspace.plate.sections[center].fracturedThicknessFraction, expected, 1.e-14 * expected,
                              "fraction");
        return flow;
    };
    const auto alongY = sample();
    checkRejection(failures, *state.materials, opening, workspace);
    std::swap(markers.front(), markers.back());
    const auto reordered = sample();
    requireSimulationCondition(
        failures, reordered.transfers == alongY.transfers && reordered.surfaceTransfers == alongY.surfaceTransfers,
        "Material index alone cannot redirect any transfer");
    advectFault(markers.back(), {std::numbers::pi / 2., 0., 0.});
    const auto alongZ = sample();
    const auto accepted = [&](const MantleFlow& flow, unsigned side) {
        const auto edge = network.edgeBySide[center][side];
        return world::massKilograms(flow.transfers.at(top * network.edges.size() + edge)) / seconds;
    };
    // Panel +X has +Y and +Z on sides one and three. The two drives are identical.
    const auto changeY = accepted(alongY, 1) - accepted(alongZ, 1);
    const auto changeZ = accepted(alongZ, 3) - accepted(alongY, 3);
    if (currentTest.verbose) {
        std::printf("Open contact from %.9g m depth, added normal transfers Y %.12g and Z %.12g kg/s\n",
                    markers.back().depthMeters, changeY, changeZ);
    }
    // Four wall rates in the comparison. Allow twice the solver's 1e-8 relative rate target per wall.
    const auto tolerance =
        8.e-8 * std::abs(workspace.plate.correctionKilogramsPerSecond[network.edgeBySide[center][1]]);
    requireSimulationCondition(failures, changeY > tolerance && changeZ > tolerance,
                               "Both walls pass more rock across than along the fracture");
    requireSimulationNear(failures, "Quarter turn exchanges accepted rates", changeY, changeZ, tolerance, "kg/s");

    // Nine full-depth, equal-area contacts. Adding nine rounded ninths can exceed the stock.
    auto complete = markers.back();
    complete.lengthMeters = 262144.;
    complete.depthMeters = radius - referenceRadiiMeters[top] + opening.heightMeters[center];
    markers[center] = {};
    std::fill_n(markers.rbegin(), 9, complete);
    auto fullyCut = opening;
    transport(failures, *state.materials, fullyCut, workspace);
    requireSimulationCondition(failures, workspace.plate.sections[center].fracturedThicknessFraction == 1.,
                               "Nine full-depth contacts must release exactly one stock");
}

double symmetricResistance(const MantleNetwork& network, const SilicateColumnState& opening, double requested) {
    const auto stock = opening.massCounts.size() - opening.heightMeters.size() + center;
    const auto density = network.densityKilogramsPerCubicMeter;
    const auto gravity = network.gravityMetersPerSecondSquared;
    // Only the centre bears stress. Equal outward rate q on each of four walls
    // gives equal biaxial strain rates q/M. Integrating cos(angle) along a wall gives
    // 2 sin(halfArc), projected by sin(a) cos(a). Each opposite pair shares its
    // load, so the wall potential is 3 eta V q/M². The yield viscosity follows
    // Foley & Becker (2009), equations 7–9, evaluated on the opening request.
    const double base = referenceRadiiMeters[top];
    const double mass =
        density * (radius * radius * radius - base * base * base) / 3. * std::sin(2. * halfAngle) * std::sin(halfArc());
    const auto specificEnergy =
        world::specificEnergyJoulesPerKilogram(opening.energyCounts[stock], opening.massCounts[stock]);
    const auto thermal = silicateThermalState(specificEnergy, 0.).value();
    const auto depth = radius - base + opening.heightMeters[center];
    const auto strength = silicateStrength(thermal, density * gravity * depth / 2., 0.).value();
    const auto yieldViscosity = strength.shearStrengthPascals * mass / (2. * std::sqrt(3.) * std::abs(requested));
    const auto effective = 1. / (1. / viscosity + 1. / yieldViscosity);
    return 3. * effective * opening.massKilograms[stock] / (density * mass * mass);
}

void checkTransport(int& failures, const PlanetState& state, double height, double mobilityRatio, double loopMultiple) {
    const auto& grid = *state.grid;
    const auto& network = *state.materials->network;
    const auto edges = network.edges.size();
    const auto density = network.densityKilogramsPerCubicMeter;
    const auto gravity = network.gravityMetersPerSecondSquared;
    const auto stock = top * grid.totalCellCount + center;
    const auto wall = network.edgeBySide[center][1];
    const auto loop = (top - 1) * edges + wall;
    SilicateColumnState opening;
    world::QuantityCount offset{};
    if (!readSilicateColumns(state, opening) ||
        !world::quantizeMass(height * density * grid.cellAreasSquareMeters[center], offset)) {
        throw std::runtime_error("Missing surface mass");
    }
    opening.massCounts[stock] += offset;
    opening.massCounts.back() -= offset;
    if (!restoreSurfaceColumns(*state.materials, opening)) {
        throw std::runtime_error("Invalid surface perturbation");
    }

    // Uniform prescribed viscosity and zero body force isolate the two mobilities.
    // Crameri et al. (2012), equations 9–11 and 23. At the panel centre the wall
    // half arc is atan(sin(a)), and the two centres lie sin(a) from the wall.
    const double wavelength = 2. * std::numbers::pi * radius / width;
    const double relaxation = 4. * std::numbers::pi * viscosity / (density * gravity * wavelength);
    // For incompressible flow the upper-layer lateral share equals
    // one minus the remaining vertical motion at its base.
    const double depth = 2. * std::numbers::pi * (radius - referenceRadiiMeters[top]) / wavelength;
    const double upperShare = 1. - (1. + depth) * std::exp(-depth);
    const double surfaceMobility = -upperShare * std::expm1(-seconds / relaxation) * density * wavelength * wavelength *
                                   halfArc() / (32. * seconds * gravity * std::sin(halfAngle));
    const double loopMobility = mobilityRatio * surfaceMobility;
    const double surfaceRate = gravity * opening.heightMeters[center] * surfaceMobility;
    const double loopRate = surfaceRate * loopMultiple;
    MantleWorkspace workspace;
    workspace.responses.assign(opening.massCounts.size(), {density, 0., viscosity});
    workspace.rates.resize(top * edges);
    workspace.upperResistancePascalsPerVolumeRate.assign(edges, density * density / loopMobility);
    workspace.faults.state.markers.resize(grid.totalCellCount);
    for (auto edge : network.edgeBySide[center]) {
        workspace.rates[(top - 1) * edges + edge] =
            (network.edges[edge].first == center ? loopRate : -loopRate) / density;
    }
    for (auto index = top * grid.totalCellCount; index < opening.massCounts.size(); ++index) {
        workspace.faults.openingSpecificEnergy.push_back(
            world::specificEnergyJoulesPerKilogram(opening.energyCounts[index], opening.massCounts[index]));
    }

    const auto request = [&](double durationSeconds) {
        if (!couplePlateTransport(grid, network, opening, workspace.responses, workspace.rates,
                                  workspace.upperResistancePascalsPerVolumeRate, durationSeconds, workspace)) {
            throw std::runtime_error("Plate request rejected");
        }
    };
    request(seconds);
    requireSimulationCondition(failures, workspace.plate.coupledRates == workspace.rates,
                               "Melt leaves every loop unchanged");
    // Allow binary64 roundoff in the two independent arc and separation calculations.
    requireSimulationNear(failures, "Melt under the same pressure head", workspace.surfaceKilograms[wall] / seconds,
                          surfaceRate, 1.e-14 * std::abs(surfaceRate), "kg/s");

    if (!world::quantizeHeat(1.2e6 * opening.massKilograms[stock], opening.energyCounts[stock])) {
        throw std::runtime_error("Cold stock energy outside the counting range");
    }
    workspace.faults.openingSpecificEnergy[center] =
        world::specificEnergyJoulesPerKilogram(opening.energyCounts[stock], opening.massCounts[stock]);
    request(seconds);

    const double requested = surfaceRate + loopRate;
    const auto resistance = symmetricResistance(network, opening, requested);
    const double potential = -requested / (1. / resistance + surfaceMobility + loopMobility);
    const double surface = workspace.surfaceKilograms[wall] / seconds;
    const double circulation = workspace.plate.coupledRates[loop] * density;
    const double freeRequest = surfaceRate + surfaceMobility * potential;
    // At a local extremum a reversed free flow has no height budget. Recover the
    // raw balance from the total correction before checking both outgoing requests.
    const bool limited = freeRequest * surfaceRate < 0.;
    const double correction = workspace.plate.correctionKilogramsPerSecond[wall];
    const double residual = correction + (surfaceMobility + loopMobility) * resistance * (requested + correction);
    // Solver target per symmetry-equivalent wall plus 0.1% for independent geometry and arithmetic.
    const auto tolerance = 1.001e-8 * std::abs(potential) * (surfaceMobility + loopMobility);
    if (currentTest.verbose) {
        std::printf("Head %.9g m, mobility ratio %.9g, surface %.12g -> %.12g, loop %.12g -> %.12g kg/s\n",
                    opening.heightMeters[center], mobilityRatio, surfaceRate, surface, loopRate, circulation);
    }
    requireSimulationNear(failures, "Free demand before the height limit", requested + correction - circulation,
                          freeRequest, tolerance, "kg/s");
    requireSimulationNear(failures, "Free surface before admission", surface, limited ? 0. : freeRequest, tolerance,
                          "kg/s");
    requireSimulationNear(failures, "Circulation before admission", circulation, loopRate + loopMobility * potential,
                          tolerance, "kg/s");
    requireSimulationNear(failures, "Independent wall balance", residual, 0., tolerance, "kg/s");

    const auto inputs = workspace;
    request(seconds / 2.);
    requireSimulationCondition(failures,
                               sameOpening(inputs, workspace) &&
                                   workspace.plate.coupledRates[loop] != inputs.plate.coupledRates[loop] &&
                                   workspace.surfaceKilograms != inputs.surfaceKilograms,
                               "A shorter request changes the mass demand without advancing the opening state");
    auto closing = opening;
    const auto flow = transport(failures, *state.materials, closing, workspace);
    requireSimulationCondition(failures,
                               workspace.surfaceKilograms == inputs.surfaceKilograms &&
                                   workspace.plate.coupledRates == inputs.plate.coupledRates,
                               "Replaying the full duration recovers both opening requests exactly");
    const auto lower = flow.transfers.at(loop).mass - flow.basalTransfers.at(wall) - flow.sheetTransfers.at(wall);
    const auto acceptedSurface = flow.surfaceTransfers.at(wall) - flow.sheetTransfers.at(wall);
    requireSimulationCondition(failures, flow.transfers.at(loop + edges).mass == acceptedSurface - lower,
                               "Accepted circulation and its return leg cancel in exact counts");
    if (limited) {
        requireSimulationCondition(failures, freeRequest > 0. && acceptedSurface == 0 && lower > 0,
                                   "The stronger inward loop reverses the free demand, which cannot drain the trough");
    } else {
        requireSimulationCondition(
            failures,
            circulation * loopRate < 0. && surface * surfaceRate > 0. &&
                (height > 0. ? lower > 0 && acceptedSurface > 0 : lower < 0 && acceptedSurface < 0),
            "Only circulation reverses under the stronger free demand");
    }
    if (height > 0.) {
        checkDirection(failures, state, opening, closing, workspace);
    }
}

} // namespace

int runPlateTransportTests() {
    int failures{};
    planet::PlanetState state;
    state.grid = world::buildWorldGrid(width, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    auto inventory = planet::makeInitialInventory(state.grid, std::nullopt).value();
    const auto profile = planet::deriveHydrostaticProfile(inventory);
    state.materials = planet::buildPlanetMaterials(std::move(inventory), profile);
    if (!state.materials) {
        throw std::runtime_error("Cannot prepare the seven-wide mantle");
    }
    checkTransport(failures, state, 5000., 1. / 3., 0.02);
    checkTransport(failures, state, -25., 3., 0.02);
    checkTransport(failures, state, -25., 3., 30.);
    return failures;
}

} // namespace derivean::simulation::test
