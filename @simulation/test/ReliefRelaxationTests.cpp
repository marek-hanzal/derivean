// 257 lines. One reversible loading fixture follows both stocks from requests to exact balances.
#include "SimulationTestSupport.hpp"
#include "isostatic-transfer/fn/IsostaticTransfer.hpp"
#include "mantle-transport/fn/SettleCirculation.hpp"
#include "planet-material/fn/BuildPlanetMaterials.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "world-flux/fn/UniformTransport.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using namespace planet;

constexpr unsigned width = 7;
constexpr unsigned count = world::surfaceCellCount(width);
constexpr unsigned center = width * width / 2;
constexpr unsigned basal = 2 * count, top = 3 * count;
constexpr double radius = planetReferenceRadiusMeters;
constexpr double wavelength = 2. * std::numbers::pi * radius / width;
constexpr double viscosity = 1.e21;
constexpr double seconds = 2.e9;
constexpr double rounding = std::numeric_limits<double>::epsilon();

MantleWorkspace request(const world::WorldGrid& grid, const MantleNetwork& network, const SilicateColumnState& columns,
                        double upperViscosity = viscosity, double acceleration = 0.) {
    MantleWorkspace workspace;
    auto& responses = workspace.responses;
    responses.resize(top, {network.basalDensityKilogramsPerCubicMeter, 0., viscosity});
    responses.resize(4 * count, {network.densityKilogramsPerCubicMeter, 0., upperViscosity});
    for (unsigned layer = 0; layer < 4; ++layer) {
        responses[layer * count + center].buoyancyMetersPerSecondSquared = acceleration;
    }
    workspace.rates.resize(3 * network.edges.size());
    if (!requestReliefTransfer(grid, network, columns, responses, seconds, workspace) ||
        !limitSurfaceTransfer(grid, network.edges, columns.heightMeters, network.densityKilogramsPerCubicMeter,
                              workspace.plate.exchange, workspace.surfaceKilograms)) {
        throw std::runtime_error("Rejected the four-wall relief request");
    }
    return workspace;
}

MantleFlow settle(const MantleNetwork& network, const SilicateColumnState& columns, MantleWorkspace& workspace) {
    MantleFlow flow;
    if (!settleCirculation(network, columns.massKilograms, workspace.rates, seconds, workspace, &flow)) {
        throw std::runtime_error("Rejected simultaneous relief transfers");
    }
    return flow;
}

// A prescribed upper load cannot spread laterally. Stop only that request before shared admission.
void relax(int& failures, const PlanetMaterials& materials, SilicateColumnState& columns) {
    const auto& network = *materials.network;
    auto workspace = request(*materials.inventory->grid, network, columns, 3. * viscosity);
    std::ranges::fill(workspace.surfaceKilograms, 0.);
    const auto flow = settle(network, columns, workspace);
    for (unsigned stock = 0; stock < 4 * count; ++stock) {
        workspace.opening.push_back({.mass = columns.massCounts[stock], .internalEnergy = columns.energyCounts[stock]});
    }
    if (!world::transportUniformStocks(network.faces, workspace.faceMassCounts, workspace.opening, workspace.result)) {
        throw std::runtime_error("Rejected admitted rock transport");
    }
    auto expected = columns.massCounts;
    for (unsigned edge = 0; edge < network.edges.size(); ++edge) {
        expected[basal + network.edges[edge].first] -= flow.basalTransfers.at(edge);
        expected[basal + network.edges[edge].second] += flow.basalTransfers.at(edge);
    }
    world::QuantityCount energyChange{};
    for (unsigned stock = 0; stock < 4 * count; ++stock) {
        energyChange += workspace.result[stock].internalEnergy - columns.energyCounts[stock];
        columns.massCounts[stock] = workspace.result[stock].mass;
        columns.energyCounts[stock] = workspace.result[stock].internalEnergy;
    }
    requireSimulationCondition(failures, columns.massCounts == expected && energyChange == 0,
                               "Signed wall sums recover each mass and conserve total energy");
    if (!restoreSurfaceColumns(materials, columns)) {
        throw std::runtime_error("Cannot restore the relaxed interfaces");
    }
}

void checkLoad(int& failures, const PlanetMaterials& materials, const SilicateColumnState& initial) {
    const auto& network = *materials.network;
    const auto& areas = materials.inventory->grid->cellAreasSquareMeters;
    const double density = network.basalDensityKilogramsPerCubicMeter;
    const double upperDensity = network.densityKilogramsPerCubicMeter;
    requireSimulationCondition(failures, density > upperDensity && areas[center] != areas[center + 1],
                               "Light over dense rock with unequal centre and neighbour areas");
    // Crameri et al. (2012), (10), (23), below the step cap. Each central wall has
    // half arc atan(sin(angle)) and the centres are two half chords apart.
    const double decay =
        4. * std::numbers::pi * viscosity / (density * network.gravityMetersPerSecondSquared * wavelength);
    const double halfChord = std::sin(std::numbers::pi / (4. * width));
    const double geometry = std::atan(halfChord) / halfChord;
    // Eksinchol et al. (2019), Appendix A (2), depth R/64.
    const double share = (1. + width / 64.) / std::exp(width / 64.);
    // Independent Stokes propagator at kD=7/64 and viscosity ratio 1/3 (see relief contract).
    const double basalDecay = decay * 3. * share / 2.9838843075879586;
    const auto perturb = [&](SilicateColumnState& columns, world::QuantityCount change) {
        columns.massCounts[top + center] += change;
        if (!restoreSurfaceColumns(materials, columns)) {
            throw std::runtime_error("Cannot reconstruct the prescribed load");
        }
    };
    for (double height : {64., -64.}) {
        auto columns = initial;
        const double ratio = height / radius;
        world::QuantityCount load{};
        if (!world::quantizeMass(upperDensity * areas[center] * height * (1. + ratio + ratio * ratio / 3.), load)) {
            throw std::runtime_error("Load exceeds the mass range");
        }
        perturb(columns, load);
        relax(failures, materials, columns);
        const double demand = share * geometry * upperDensity * height * wavelength * wavelength *
                              (1. - std::exp(-seconds / basalDecay)) / 32.;
        const bool loading = height > 0.;
        const double donor = initial.massKilograms[basal + (loading ? center : center + 1)];
        const double accepted = demand / (1. + (loading ? 4. : 1.) * std::abs(demand) / donor);
        for (auto cell : {center, center + 1}) {
            const double moved = (cell == center ? -4. : 1.) * accepted;
            const auto inputs = std::format("Load {} m, cell {}, area {} m²", height, cell, areas[cell]);
            // Independent exp subtraction loses about five bits here, plus geometry and admission roundoff.
            const auto change = columns.massCounts[basal + cell] - initial.massCounts[basal + cell];
            requireSimulationNear(failures, inputs.c_str(), world::massKilograms({.mass = change}), moved,
                                  128. * rounding * std::abs(moved), "kg");
            const double initialRadius = radius + (cell == center ? height : 0.);
            const auto shifted = [&](double before) {
                return std::cbrt(before * before * before + 3. * radius * radius * moved / (areas[cell] * density));
            };
            // Directly subtracting radii loses radius-scale rounding at both boundaries.
            const double base = radius * 63. / 64.;
            requireSimulationNear(failures, inputs.c_str(), columns.basalDisplacementsMeters[cell],
                                  shifted(base) - base, 8. * rounding * radius, "m");
            requireSimulationNear(failures, inputs.c_str(), columns.heightMeters[cell], shifted(initialRadius) - radius,
                                  8. * rounding * radius, "m");
        }
        const double root = columns.basalDisplacementsMeters[center];
        perturb(columns, -load);
        const double unloaded = columns.heightMeters[center];
        relax(failures, materials, columns);
        requireSimulationCondition(failures,
                                   root * height < 0. && unloaded * height < 0. &&
                                       (columns.basalDisplacementsMeters[center] - root) * height > 0. &&
                                       (columns.heightMeters[center] - unloaded) * height > 0.,
                                   "Removing the same mass reverses the motion of the root and the surface");
    }
}

void checkSupport(int& failures, const world::WorldGrid& grid, const MantleNetwork& network,
                  SilicateColumnState columns) {
    // Integrate the half-space velocity mode through the full mantle under one column.
    constexpr double acceleration = 0.001;
    // The four perpendicular differences at the centre and the reverse
    // differences in its four neighbors are the only nonzero gradients.
    const double ratio = grid.cellAreasSquareMeters[center + 1] / grid.cellAreasSquareMeters[center];
    const double scaledWaveNumber = std::sqrt(2. * (1. + ratio)) / std::sin(std::numbers::pi / (2. * width));
    const double depth = scaledWaveNumber * (1. - metalBoundaryRadiusMeters / radius);
    const double support = acceleration * radius / (scaledWaveNumber * network.gravityMetersPerSecondSquared) *
                           (2. - (2. + depth) * std::exp(-depth));
    columns.heightMeters[center] = support;
    const auto workspace = request(grid, network, columns, viscosity, acceleration);
    // Allow rounding of four layer integrals and cancellation against the imposed surface load.
    const double scale = support * network.densityKilogramsPerCubicMeter * wavelength * wavelength / (16. * 16.);
    const auto check = [&](const char* layer, const auto& masses) {
        const auto inputs = std::format("{} at full support {} m, basal density {} kg/m³", layer, support,
                                        network.basalDensityKilogramsPerCubicMeter);
        const auto [least, greatest] = std::ranges::minmax(masses);
        requireSimulationNear(failures, inputs.c_str(), std::max(-least, greatest), 0., 32. * rounding * scale, "kg");
    };
    check("Surface", workspace.surfaceKilograms);
    check("Base", workspace.basalKilograms);
}

void checkCompensation(int& failures, const world::WorldGrid& grid, MantleNetwork network,
                       SilicateColumnState columns) {
    const std::vector<world::QuantityCount> stationary(network.faces.size());
    auto flat = request(grid, network, columns);
    settle(network, columns, flat);
    requireSimulationCondition(failures, flat.faceMassCounts == stationary, "Both layers at rest without a load");
    // Hemingway & Matsuyama (2017), section 2.3 (3). Double density below,
    // half gravity at the contact. A 16 m root balances an 8 m rise exactly.
    network.basalDensityKilogramsPerCubicMeter = 2. * network.densityKilogramsPerCubicMeter;
    network.basalGravityMetersPerSecondSquared = network.gravityMetersPerSecondSquared / 2.;
    columns.heightMeters[center] = 8.;
    columns.basalDisplacementsMeters[center] = -16.;
    auto workspace = request(grid, network, columns);
    requireSimulationCondition(failures, workspace.surfaceKilograms[network.edgeBySide[center][1]] > 0.,
                               "Free upper rock would still spread");
    std::ranges::fill(workspace.surfaceKilograms, 0.);
    settle(network, columns, workspace);
    requireSimulationCondition(failures, workspace.faceMassCounts == stationary,
                               "Equal pressure and fixed upper rock leave all faces at rest");
}

void checkHomogeneous(int& failures, const world::WorldGrid& grid, const MantleNetwork& network,
                      SilicateColumnState columns) {
    // Infinitesimal relief keeps demand / opening mass below one rounding unit.
    // Finite demands would have distinct donor fractions in the two layers.
    columns.heightMeters[center] = 1.e-11;
    auto workspace = request(grid, network, columns);
    const auto flow = settle(network, columns, workspace);
    const auto density = network.densityKilogramsPerCubicMeter;
    std::vector<double> original(network.edges.size()), mobility(network.edges.size());
    auto& exchange = workspace.plate.exchange;
    if (!requestSurfaceTransfer(grid, network.edges, workspace.responses, columns.heightMeters, density,
                                network.gravityMetersPerSecondSquared, seconds, original, mobility, exchange) ||
        !limitSurfaceTransfer(grid, network.edges, columns.heightMeters, density, exchange, original)) {
        throw std::runtime_error("Rejected single-layer reference");
    }
    const double depth = width / 64.;
    const double upper = -std::expm1(std::log1p(depth) - depth);
    for (auto edge : network.edgeBySide[center]) {
        const auto inputs = std::format("Single normal mode, 1e-11 m, edge {}", edge);
        const auto accepted = flow.basalTransfers.at(edge) + flow.surfaceTransfers.at(edge);
        // Allow both splits, pressure conversion, quantization and addition to round.
        const double tolerance = 8. * rounding * std::abs(original[edge]);
        const double requested = workspace.basalKilograms[edge] + workspace.surfaceKilograms[edge];
        requireSimulationNear(failures, inputs.c_str(), requested, original[edge], tolerance, "kg");
        requireSimulationNear(failures, inputs.c_str(), world::massKilograms({.mass = accepted}), original[edge],
                              tolerance, "kg");
        requireSimulationNear(failures, inputs.c_str(), workspace.plate.mobility[edge], upper * mobility[edge],
                              8. * rounding * mobility[edge], "kg s/m²");
    }
}

} // namespace

int runReliefRelaxationTests() {
    int failures{};
    PlanetState state;
    state.grid = world::buildWorldGrid(width, referenceRadiiMeters, radius);
    auto inventory = makeInitialInventory(state.grid, std::nullopt).value();
    const auto profile = deriveHydrostaticProfile(inventory);
    state.materials = buildPlanetMaterials(std::move(inventory), profile);
    SilicateColumnState initial;
    if (!state.materials || !readSilicateColumns(state, initial)) {
        throw std::runtime_error("Missing relief fixture");
    }
    auto network = *state.materials->network;
    checkLoad(failures, *state.materials, initial);
    checkSupport(failures, *state.grid, network, initial);
    checkCompensation(failures, *state.grid, network, initial);
    network.basalDensityKilogramsPerCubicMeter = network.densityKilogramsPerCubicMeter;
    checkHomogeneous(failures, *state.grid, network, initial);
    checkSupport(failures, *state.grid, network, initial);
    return failures;
}

} // namespace derivean::simulation::test
