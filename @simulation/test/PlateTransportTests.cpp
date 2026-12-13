// 490 lines. The same four-wall load drives the analytic balance, contact rotation and admission retries.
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
                         workspace.upperResistancePascalsPerVolumeRate, seconds, workspace, &flow) ||
        !applyMantleTransport(columns, materials, workspace, &flow)) {
        throw std::runtime_error("Rejected coupled transport");
    }
    const auto& exchange = workspace.plate.exchange;
    requireSimulationCondition(
        failures,
        flow.openingHeightsMeters == opening.heightMeters &&
            flow.openingBasalDisplacementsMeters == opening.basalDisplacementsMeters &&
            exchange.size() == opening.heightMeters.size() &&
            std::ranges::equal(exchange, flow.openingDynamicSupportMeters, {},
                               &SurfaceExchange::dynamicSupportMeters) &&
            std::ranges::equal(exchange, flow.openingUpperSupportMeters, {}, &SurfaceExchange::upperSupportMeters),
        "The interval records both cuts and both support readings from every opening column");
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
                columns.heightMeters == opening.heightMeters &&
                columns.basalDisplacementsMeters == opening.basalDisplacementsMeters &&
                columns.massKilograms == opening.massKilograms && sameOpening(inputs, workspace),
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
        failures,
        reordered.transfers == alongY.transfers && reordered.surfaceTransfers == alongY.surfaceTransfers &&
            reordered.basalTransfers == alongY.basalTransfers && reordered.sheetTransfers == alongY.sheetTransfers,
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
    const auto depth = radius - base + opening.heightMeters[center] - opening.basalDisplacementsMeters[center];
    const auto strength = silicateStrength(thermal, density * gravity * depth / 2., 0.).value();
    const auto yieldViscosity = strength.shearStrengthPascals * mass / (2. * std::sqrt(3.) * std::abs(requested));
    const auto effective = 1. / (1. / viscosity + 1. / yieldViscosity);
    return 3. * effective * opening.massKilograms[stock] / (density * mass * mass);
}

struct WallResponse {
    double surfaceRate;
    double basalRate;
    double referenceMobility;
    double surfaceMobility;
    double basalMobility;
};

WallResponse permeableWall(const MantleNetwork& network, const SilicateColumnState& opening) {
    // All four neighbours remain molten even when the centre freezes. In the game's
    // permeable limit only the surface-driven half-space mode can cross each wall.
    // Eksinchol et al. (2019), Appendix A, (2) at z = -D gives speeds in ratio (1,p).
    const double waveNumber = width / radius;
    const double depth = waveNumber * (radius - referenceRadiiMeters[top]);
    const double share = (1. + depth) * std::exp(-depth);
    const double density = network.densityKilogramsPerCubicMeter;
    const double basalDensity = network.basalDensityKilogramsPerCubicMeter;
    const double surfaceWeight = density * network.gravityMetersPerSecondSquared;
    const double basalWeight = (basalDensity - density) * network.basalGravityMetersPerSecondSquared;
    // Project both hydrostatic loads (Hemingway & Matsuyama, §2.3) onto (1,p).
    // A unit displacement changes b by p, so its stiffness carries p twice.
    const double pressure =
        surfaceWeight * opening.heightMeters[center] + share * basalWeight * opening.basalDisplacementsMeters[center];
    const double stiffness = surfaceWeight + share * share * basalWeight;
    // Crameri et al. (2012), (9–11, 23). One of two aligned walls relaxes half
    // the cosine. This interval is viscous and below the per-wall 1/16 bound.
    const double relaxation = 2. * viscosity * waveNumber / stiffness;
    const double fraction = -0.5 * std::expm1(-seconds / relaxation);
    if (fraction >= 1. / 16. || relaxation <= 1. / std::sqrt(network.gravityMetersPerSecondSquared * waveNumber)) {
        throw std::runtime_error("Wall reference requires uncapped viscous relaxation");
    }
    // Wall half arc atan(sin(a)), normal centre separation 2 sin(a).
    const double spacing = std::numbers::pi / (2. * waveNumber);
    const double area = spacing * spacing * halfArc() / std::sin(halfAngle);
    const double response = area * fraction / (seconds * stiffness);
    // Upper stock follows h - b, lower stock follows b. A potential on the upper
    // stock adds opposite pressures on the cuts, so its projection is rho (1-p)
    // per J/kg. A surface head alone applies rho per J/kg.
    const double upper = density * (1. - share);
    const double lower = basalDensity * share;
    // Prescribe the same loop and resistance as the single-load experiment.
    // Use the homogeneous half-space timescale only to set these inputs, so
    // changing the basal load leaves the imposed circulation alone.
    const double referenceTime = 2. * viscosity * waveNumber / surfaceWeight;
    const double referenceMobility =
        -0.5 * upper * area * std::expm1(-seconds / referenceTime) / (seconds * network.gravityMetersPerSecondSquared);
    return {upper * response * pressure, lower * response * pressure, referenceMobility, upper * response * upper,
            lower * response * upper};
}

SilicateColumnState loadedColumns(const PlanetState& state, double height, double basalVolumePerArea) {
    const auto& grid = *state.grid;
    const auto& network = *state.materials->network;
    SilicateColumnState opening;
    if (!readSilicateColumns(state, opening)) {
        throw std::runtime_error("Missing surface mass");
    }
    // Exchange equal counts with a distant column. Hold the total volume
    // perturbation fixed while repartitioning it between the two stocks.
    const auto loadLayer = [&](unsigned layer, double volumePerArea, double layerDensity) {
        world::QuantityCount offset{};
        if (!world::quantizeMass(volumePerArea * layerDensity * grid.cellAreasSquareMeters[center], offset)) {
            throw std::runtime_error("Unrepresentable load");
        }
        opening.massCounts[layer * grid.totalCellCount + center] += offset;
        opening.massCounts[(layer + 1) * grid.totalCellCount - 1] -= offset;
    };
    loadLayer(top, height - basalVolumePerArea, network.densityKilogramsPerCubicMeter);
    loadLayer(top - 1, basalVolumePerArea, network.basalDensityKilogramsPerCubicMeter);
    if (!restoreSurfaceColumns(*state.materials, opening)) {
        throw std::runtime_error("Invalid surface perturbation");
    }
    return opening;
}

struct AdmittedMass {
    world::QuantityCount surface;
    world::QuantityCount basal;
    world::QuantityCount returnLeg;
};

AdmittedMass checkAdmission(int& failures, const MantleNetwork& network, const SilicateColumnState& opening,
                            const SilicateColumnState& closing, const MantleFlow& flow) {
    const auto edges = network.edges.size();
    const auto wall = network.edgeBySide[center][1];
    const auto loop = (top - 1) * edges + wall;
    const auto acceptedSurface = flow.surfaceTransfers.at(wall) - flow.sheetTransfers.at(wall);
    const auto acceptedBasal = flow.basalTransfers.at(wall) + flow.sheetTransfers.at(wall);
    const auto lower = flow.transfers.at(loop).mass - acceptedBasal;
    if (currentTest.verbose) {
        const auto rate = [](world::QuantityCount mass) {
            return world::massKilograms({.mass = mass}) / seconds;
        };
        std::printf("Admitted upper %.12g, basal %.12g, loop %.12g kg/s, closing surface %.12g m, base %.12g m\n",
                    rate(acceptedSurface), rate(acceptedBasal), rate(-lower), closing.heightMeters[center],
                    closing.basalDisplacementsMeters[center]);
    }
    requireSimulationCondition(failures, flow.transfers.at(loop + edges).mass == acceptedSurface - lower,
                               "Accepted circulation and its return leg cancel in exact counts");
    world::QuantityCount upperLoss{}, basalLoss{};
    bool permeable = true;
    for (auto edge : network.edgeBySide[center]) {
        permeable = permeable && flow.sheetTransfers.at(edge) == 0;
        const int outward = network.edges[edge].first == center ? 1 : -1;
        upperLoss += outward * flow.surfaceTransfers.at(edge);
        basalLoss += outward * flow.basalTransfers.at(edge);
    }
    requireSimulationCondition(failures, permeable, "No wall to a molten neighbour retains a sheet");
    const auto stock = opening.massCounts.size() - opening.heightMeters.size() + center;
    const auto basalStock = stock - opening.heightMeters.size();
    requireSimulationCondition(failures,
                               opening.massCounts[stock] - closing.massCounts[stock] == upperLoss &&
                                   opening.massCounts[basalStock] - closing.massCounts[basalStock] == basalLoss,
                               "Each central stock loses exactly the signed sum of its four wall transfers");
    return {acceptedSurface, acceptedBasal, lower};
}

enum class ReversedFlow { Circulation, Neither, FreeSurface };

void checkTransport(int& failures, const PlanetState& state, double height, double mobilityRatio, double loopMultiple,
                    ReversedFlow reversed, double basalVolumePerArea = 0.) {
    const auto& grid = *state.grid;
    const auto& network = *state.materials->network;
    const auto edges = network.edges.size();
    const auto density = network.densityKilogramsPerCubicMeter;
    const auto stock = top * grid.totalCellCount + center;
    const auto wall = network.edgeBySide[center][1];
    const auto loop = (top - 1) * edges + wall;
    auto opening = loadedColumns(state, height, basalVolumePerArea);
    const auto [surfaceRate, basalRate, referenceMobility, surfaceMobility, basalMobility] =
        permeableWall(network, opening);
    const double loopMobility = mobilityRatio * referenceMobility;
    const double loopRate =
        network.gravityMetersPerSecondSquared * opening.heightMeters[center] * referenceMobility * loopMultiple;
    MantleWorkspace workspace;
    workspace.responses.resize(top * grid.totalCellCount, {network.basalDensityKilogramsPerCubicMeter, 0., viscosity});
    workspace.responses.resize(opening.massCounts.size(), {density, 0., viscosity});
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
    // Allow binary64 roundoff in the independent geometry and mode projection.
    requireSimulationNear(failures, "Melt under both pressures, upper stock",
                          workspace.surfaceKilograms[wall] / seconds, surfaceRate, 1.e-14 * std::abs(surfaceRate),
                          "kg/s");
    requireSimulationNear(failures, "Melt under both pressures, lower stock", workspace.basalKilograms[wall] / seconds,
                          basalRate, 1.e-14 * std::abs(basalRate), "kg/s");

    if (!world::quantizeHeat(1.2e6 * opening.massKilograms[stock], opening.energyCounts[stock])) {
        throw std::runtime_error("Cold stock energy outside the counting range");
    }
    workspace.faults.openingSpecificEnergy[center] =
        world::specificEnergyJoulesPerKilogram(opening.energyCounts[stock], opening.massCounts[stock]);
    request(seconds);

    requireSimulationNear(failures, "Upper mobility under opposite pressures", workspace.plate.mobility[wall],
                          surfaceMobility, 1.e-14 * surfaceMobility, "kg s/m²");
    requireSimulationNear(failures, "Basal mobility under opposite pressures", workspace.plate.basalMobility[wall],
                          basalMobility, 1.e-14 * basalMobility, "kg s/m²");
    const double requested = surfaceRate + loopRate;
    const auto resistance = symmetricResistance(network, opening, requested);
    const double potential = -requested / (1. / resistance + surfaceMobility + loopMobility);
    const double surface = workspace.surfaceKilograms[wall] / seconds;
    const double basal = workspace.basalKilograms[wall] / seconds;
    const double circulation = workspace.plate.coupledRates[loop] * density;
    const double freeRequest = surfaceRate + surfaceMobility * potential;
    const double basalRequest = basalRate + basalMobility * potential;
    // Both stocks must follow one common displacement on a permeable wall.
    // The gross exchange records the actual demand before this bound.
    const bool limited = reversed == ReversedFlow::FreeSurface;
    const double correction = workspace.plate.correctionKilogramsPerSecond[wall];
    const double residual = correction + (surfaceMobility + loopMobility) * resistance * (requested + correction);
    // Solver target per symmetry-equivalent wall plus 0.1% for independent geometry and arithmetic.
    const auto tolerance = 1.001e-8 * std::abs(potential) * (surfaceMobility + loopMobility);
    if (currentTest.verbose) {
        std::printf("Surface %.9g m, base %.9g m, loop/reference mobility %.9g, upper %.12g -> %.12g, "
                    "basal %.12g -> %.12g, loop %.12g -> %.12g kg/s\n",
                    opening.heightMeters[center], opening.basalDisplacementsMeters[center], mobilityRatio, surfaceRate,
                    surface, basalRate, basal, loopRate, circulation);
    }
    requireSimulationNear(failures, "Free demand before the height limit", requested + correction - circulation,
                          freeRequest, tolerance, "kg/s");
    const auto& exchange = workspace.plate.exchange[center];
    requireSimulationNear(failures, "Signed upper demand over four walls",
                          (exchange.outgoingKilograms - exchange.incomingKilograms) / (4. * seconds), freeRequest,
                          tolerance, "kg/s");
    requireSimulationNear(failures, "Free surface before admission", surface, limited ? 0. : freeRequest, tolerance,
                          "kg/s");
    requireSimulationNear(failures, "Basal reaction before admission", basal, limited ? 0. : basalRequest,
                          1.001e-8 * std::abs(potential) * basalMobility, "kg/s");
    requireSimulationNear(failures, "Circulation before admission", circulation, loopRate + loopMobility * potential,
                          tolerance, "kg/s");
    requireSimulationNear(failures, "Independent wall balance", residual, 0., tolerance, "kg/s");

    const auto inputs = workspace;
    request(seconds / 2.);
    requireSimulationCondition(
        failures,
        sameOpening(inputs, workspace) && workspace.plate.coupledRates[loop] != inputs.plate.coupledRates[loop] &&
            workspace.surfaceKilograms != inputs.surfaceKilograms && workspace.basalKilograms != inputs.basalKilograms,
        "A shorter request changes the mass demand without advancing the opening state");
    auto closing = opening;
    const auto flow = transport(failures, *state.materials, closing, workspace);
    requireSimulationCondition(failures,
                               workspace.surfaceKilograms == inputs.surfaceKilograms &&
                                   workspace.basalKilograms == inputs.basalKilograms &&
                                   workspace.plate.coupledRates == inputs.plate.coupledRates,
                               "Replaying the full duration recovers all three opening requests exactly");
    const auto [acceptedSurface, acceptedBasal, returnLeg] = checkAdmission(failures, network, opening, closing, flow);
    requireSimulationCondition(
        failures, limited ? acceptedBasal == 0 : (basalRequest > 0. ? acceptedBasal > 0 : acceptedBasal < 0),
        "Admission preserves the direction of the basal reaction");
    if (limited) {
        requireSimulationCondition(failures,
                                   opening.heightMeters[center] == closing.heightMeters[center] &&
                                       opening.basalDisplacementsMeters[center] ==
                                           closing.basalDisplacementsMeters[center],
                                   "A blocked common mode cannot drain the trough through the lower stock");
        requireSimulationCondition(
            failures,
            freeRequest > 0. && surfaceRate < 0. && surface == 0. && acceptedSurface == 0 && returnLeg > 0 &&
                closing.massCounts[stock] == opening.massCounts[stock],
            "The stronger inward loop reverses the free demand, which cannot drain the upper stock");
    } else {
        const bool reverseLoop = reversed == ReversedFlow::Circulation;
        requireSimulationCondition(
            failures, surface * surfaceRate > 0. && (surfaceRate > 0. ? acceptedSurface > 0 : acceptedSurface < 0),
            "The admitted upper stock follows the projected load");
        requireSimulationCondition(failures,
                                   (reverseLoop ? circulation * loopRate < 0. : circulation * loopRate > 0.) &&
                                       (circulation < 0. ? returnLeg > 0 : returnLeg < 0),
                                   reverseLoop ? "Only circulation reverses under the stronger free demand"
                                               : "Both demands keep their original sign");
    }
    if (basalVolumePerArea > 0.) {
        requireSimulationCondition(failures,
                                   opening.heightMeters[center] < 0. && opening.basalDisplacementsMeters[center] > 0. &&
                                       loopRate < 0. && acceptedSurface > 0 && acceptedBasal > 0,
                                   "Raising the base drives both stocks outward against the same inward circulation");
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
        throw std::runtime_error("Cannot prepare the four-wall mantle experiment");
    }
    checkTransport(failures, state, 5000., 1. / 3., 0.02, ReversedFlow::Circulation);
    checkTransport(failures, state, -25., 3., 0.02, ReversedFlow::Circulation);
    // The projected membrane mobility is smaller than the reference mobility.
    // Bracket reversal of the upper demand while keeping the same depression.
    checkTransport(failures, state, -25., 3., 30., ReversedFlow::Neither);
    checkTransport(failures, state, -25., 3., 100., ReversedFlow::FreeSurface);
    // A raised base outweighs the same negative surface head.
    checkTransport(failures, state, -25., 3., 0.02, ReversedFlow::Neither, 2000.);
    return failures;
}

} // namespace derivean::simulation::test
