#include "SimulationTestSupport.hpp"
#include "isostatic-transfer/fn/IsostaticTransfer.hpp"
#include "mantle-transport/fn/SettleCirculation.hpp"
#include "planet-material/fn/BuildPlanetMaterials.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
#include "thermal-evolution/fn/SilicateColumns.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace derivean::simulation::test {
namespace {

using namespace planet;

constexpr unsigned width = 7;
constexpr unsigned count = world::surfaceCellCount(width);
constexpr unsigned center = width * width / 2;
constexpr double viscosityPascalSeconds = 1.e21;
constexpr double seconds = 1.e5;
constexpr double rounding = std::numeric_limits<double>::epsilon();

world::Underthrust contact(const MantleNetwork& network, unsigned host, unsigned side, double newtons) {
    const auto& wall = network.edges.at(network.edgeBySide.at(host)[side]);
    return {.hostCellIndex = host,
            .hostSide = side,
            .sourceCellIndex = wall.first == host ? wall.second : wall.first,
            .massCounts = network.referenceSurfaceMassCounts[host] / 1000,
            .footprintSquareMeters = 1.e11,
            .normalForceNewtons = newtons};
}

// No loop forcing. Recover the actual two interfaces from accepted lateral counts.
SilicateColumnState relax(const PlanetMaterials& materials, SilicateColumnState columns, MantleWorkspace& workspace) {
    const auto& grid = *materials.inventory->grid;
    const auto& network = *materials.network;
    auto& plate = workspace.plate;
    workspace.rates.assign(3 * network.edges.size(), 0.);
    MantleFlow flow;
    if (!requestReliefTransfer(grid, network, columns, workspace.responses, seconds, workspace) ||
        !limitSurfaceTransfer(grid, network.edges, columns.heightMeters, network.densityKilogramsPerCubicMeter,
                              plate.sections, plate.mobility, plate.basalMobility, plate.exchange,
                              workspace.surfaceKilograms, workspace.basalKilograms) ||
        !settleCirculation(network, columns.massKilograms, workspace.rates, seconds, workspace, &flow)) {
        throw std::runtime_error("Rejected thrust relaxation");
    }
    for (unsigned index = 0; index < network.edges.size(); ++index) {
        const auto& wall = network.edges[index];
        const auto apply = [&](unsigned layer, world::QuantityCount transfer) {
            columns.massCounts[layer * count + wall.first] -= transfer;
            columns.massCounts[layer * count + wall.second] += transfer;
        };
        apply(2, flow.basalTransfers.at(index));
        apply(3, flow.surfaceTransfers.at(index));
    }
    if (!restoreSurfaceColumns(materials, columns)) {
        throw std::runtime_error("Rejected columns after thrust relaxation");
    }
    return columns;
}

void checkImpulse(int& failures, const PlanetMaterials& materials, const SilicateColumnState& columns,
                  MantleWorkspace& workspace, double newtons) {
    const auto& network = *materials.network;
    const auto& areas = materials.inventory->grid->cellAreasSquareMeters;
    const auto thrust = contact(network, center, 0, newtons);
    const auto source = thrust.sourceCellIndex;
    workspace.underthrusts = {thrust};
    const auto closing = relax(materials, columns, workspace);
    const double weight = network.densityKilogramsPerCubicMeter * network.gravityMetersPerSecondSquared;
    const auto inputs = std::format("W7, {} to {}, {} N for {} s", source, center, newtons, seconds);
    double resultant{};
    for (const auto cell : {source, center}) {
        const auto& support = workspace.plate.exchange.at(cell);
        const double integrated = support.upperSupportMeters * weight * areas[cell];
        resultant += integrated;
        // The two divisions into head and the inverse conversion each round.
        requireSimulationNear(failures, std::format("{}, cell {}", inputs, cell).c_str(), integrated,
                              cell == center ? newtons : -newtons, 8. * rounding * newtons, "N");
        requireSimulationCondition(failures,
                                   support.dynamicSupportMeters == support.upperSupportMeters &&
                                       support.basalLoadPascals == 0. &&
                                       support.excessHeadMeters == -support.upperSupportMeters,
                                   "The same surface reaction enters both heads and leaves the basal load unchanged");
    }
    requireSimulationNear(failures, "Area integral of the two reactions", resultant, 0., 16. * rounding * newtons, "N");
    requireSimulationCondition(failures,
                               closing.heightMeters[source] < 0. && closing.basalDisplacementsMeters[source] < 0.,
                               "Both interfaces sink on the entering side");

    // Equal viscosities, welded. Eksinchol et al., Appendix A (2) at z = 0 and -D.
    // Four orthogonal walls meet at the central column. Only the west one also
    // sees the opposite force. Two aligned walls together carry one cosine.
    constexpr double waveNumber = width / planetReferenceRadiusMeters;
    const double spacing = std::numbers::pi / (2. * waveNumber);
    const double halfChord = std::sin(std::numbers::pi / (4. * width));
    const double wallArea = spacing * spacing * std::atan(halfChord) / halfChord;
    const double pressureSum = newtons * (4. / areas[center] + 1. / areas[source]);
    const double height = seconds * wallArea * pressureSum / (4. * waveNumber * viscosityPascalSeconds * areas[center]);
    const double scaledDepth = waveNumber * (planetReferenceRadiusMeters - referenceRadiiMeters[3]);
    const double radiusRatio = planetReferenceRadiusMeters / referenceRadiiMeters[3];
    const double base = height * (1. + scaledDepth) * std::exp(-scaledDepth) * radiusRatio * radiusRatio;
    // The short-step rate exponent is below 2.1e-6. Allow its first-order
    // correction plus less than 1e-7 for stock limits, curvature and quantization.
    requireSimulationNear(failures, (inputs + " host height").c_str(), closing.heightMeters[center], height,
                          3.e-6 * height, "m");
    requireSimulationNear(failures, (inputs + " host base").c_str(), closing.basalDisplacementsMeters[center], base,
                          3.e-6 * base, "m");
}

void checkSeam(int& failures, const world::WorldGrid& grid, const MantleNetwork& network, SilicateColumnState columns,
               MantleWorkspace& workspace) {
    const auto thrust = contact(network, width / 2, 2, 1.e19);
    const auto host = thrust.hostCellIndex;
    const auto source = thrust.sourceCellIndex;
    requireSimulationCondition(failures, source >= width * width, "The contact crosses a panel seam");
    columns.heightMeters.assign(count, 7.);
    columns.basalDisplacementsMeters.assign(count, -23.);
    std::fill_n(columns.meltMassFraction.begin() + 2 * count, count, 1.);
    workspace.plate.sections.resize(count);
    for (auto& section : workspace.plate.sections) {
        section.strength.shearModulusPascals = intactShearModulusPascals;
    }
    workspace.plate.sections[source].strength.shearModulusPascals *= 0.001;
    const auto request = [&] {
        if (!requestReliefTransfer(grid, network, columns, workspace.responses, seconds, workspace)) {
            throw std::runtime_error("Rejected a traction over melt at the seam");
        }
    };
    workspace.underthrusts.clear();
    request();
    const auto control = workspace.reliefLoads;
    const auto unloaded = workspace.relief.potential;
    workspace.underthrusts = {thrust};
    request();
    const auto loaded = workspace.relief.potential;
    const double weight = network.densityKilogramsPerCubicMeter * network.gravityMetersPerSecondSquared;
    const double basal = (network.basalDensityKilogramsPerCubicMeter - network.densityKilogramsPerCubicMeter) *
                         network.basalGravityMetersPerSecondSquared * -23.;
    for (const auto cell : {source, host}) {
        const double signedForce = cell == host ? thrust.normalForceNewtons : -thrust.normalForceNewtons;
        const double reaction = signedForce / grid.cellAreasSquareMeters[cell];
        const auto [head, base] = workspace.reliefLoads.at(cell);
        requireSimulationCondition(failures, control[cell][0] == 7. && control[cell][1] == basal && base == basal,
                                   "Nonzero opening head and basal load remain available on reuse");
        // Hemingway and Matsuyama (3), linearized pressure plus one external traction.
        const double pressure = 7. * weight + basal - reaction;
        requireSimulationNear(failures, std::format("Seam cell {}, {} N, 7 m and -23 m", cell, signedForce).c_str(),
                              head * weight + base, pressure, 8. * rounding * std::abs(pressure), "Pa");
        columns.heightMeters[cell] -= reaction / weight;
    }
    workspace.underthrusts.clear();
    request();
    requireSimulationCondition(failures, loaded != unloaded && workspace.relief.potential == loaded,
                               "Equivalent pressure heads reproduce the sliding potential at the seam");
}

} // namespace

int runThrustLoadTests() {
    int failures{};
    PlanetState state;
    state.grid = world::buildWorldGrid(width, referenceRadiiMeters, planetReferenceRadiusMeters);
    auto inventory = makeInitialInventory(state.grid, std::nullopt).value();
    const auto profile = deriveHydrostaticProfile(inventory);
    state.materials = buildPlanetMaterials(std::move(inventory), profile);
    SilicateColumnState columns;
    if (!state.materials || !readSilicateColumns(state, columns)) {
        throw std::runtime_error("Missing thrust load fixture");
    }
    const auto& grid = *state.grid;
    const auto& network = *state.materials->network;
    requireSimulationCondition(failures, grid.cellAreasSquareMeters[center] != grid.cellAreasSquareMeters[center - 1],
                               "Western neighbor has a different reference area");
    MantleWorkspace workspace;
    workspace.responses.resize(3 * count, {network.basalDensityKilogramsPerCubicMeter, 0., viscosityPascalSeconds});
    workspace.responses.resize(4 * count, {network.densityKilogramsPerCubicMeter, 0., viscosityPascalSeconds});
    for (double force : {1., 1.e19}) {
        checkImpulse(failures, *state.materials, columns, workspace, force);
    }
    workspace.underthrusts = {contact(network, center, 0, 0.)};
    for (bool present : {true, false}) {
        const auto unloaded = relax(*state.materials, columns, workspace);
        requireSimulationCondition(
            failures,
            unloaded.massCounts == columns.massCounts && unloaded.heightMeters == columns.heightMeters &&
                unloaded.basalDisplacementsMeters == columns.basalDisplacementsMeters,
            present ? "Zero force holds both stocks exactly" : "No contact leaves no residual load on reuse");
        workspace.underthrusts.clear();
    }
    const auto request = [&] {
        return requestReliefTransfer(grid, network, columns, workspace.responses, seconds, workspace);
    };
    const auto west = contact(network, center, 0, 1.e19);
    const auto east = contact(network, center, 1, 1.);
    workspace.underthrusts = {west, east, contact(network, center + width, 2, 1.e19)};
    if (!request()) {
        throw std::runtime_error("Rejected three competing thrust reactions");
    }
    const double support = workspace.plate.exchange.at(center).upperSupportMeters;
    const double weight = network.densityKilogramsPerCubicMeter * network.gravityMetersPerSecondSquared;
    requireSimulationNear(failures, "Cell 24, 1e19 + 1 - 1e19 N", support * weight * grid.cellAreasSquareMeters[center],
                          1., 8. * rounding, "N");
    auto& acceleration = workspace.responses[3 * count + center].buoyancyMetersPerSecondSquared;
    acceleration = 0.001;
    workspace.underthrusts.clear();
    if (!request()) {
        throw std::runtime_error("Rejected buoyancy control");
    }
    const auto control = workspace.plate.exchange.at(center);
    workspace.underthrusts = {west};
    if (!request()) {
        throw std::runtime_error("Rejected thrust with buoyancy");
    }
    const auto& combined = workspace.plate.exchange.at(center);
    const double lift = west.normalForceNewtons / (weight * grid.cellAreasSquareMeters[center]);
    requireSimulationNear(failures, "Thrust over buoyancy at 0.001 m/s²", combined.dynamicSupportMeters,
                          control.dynamicSupportMeters + lift, 8. * rounding * lift, "m");
    requireSimulationCondition(failures,
                               control.basalLoadPascals != 0. && control.basalLoadPascals == combined.basalLoadPascals,
                               "Buoyancy still carries the entire basal load");
    acceleration = 0.;
    for (double invalid : {-1., std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()}) {
        workspace.underthrusts = {contact(network, center, 0, invalid)};
        requireSimulationCondition(failures, !request(), "Reject a negative or nonfinite normal force");
    }
    workspace.underthrusts = {west, west};
    requireSimulationCondition(failures, !request(), "Reject duplicate reactions on the same host side");
    workspace.underthrusts = {east, west};
    requireSimulationCondition(failures, !request(), "Reject out-of-order contacts");
    workspace.underthrusts = {west};
    workspace.underthrusts.front().sourceCellIndex = east.sourceCellIndex;
    requireSimulationCondition(failures, !request(), "Reject a source on another side");
    workspace.underthrusts.front().hostCellIndex = count;
    requireSimulationCondition(failures, !request(), "Reject a host outside the grid");
    checkSeam(failures, grid, network, columns, workspace);
    return failures;
}

} // namespace derivean::simulation::test
