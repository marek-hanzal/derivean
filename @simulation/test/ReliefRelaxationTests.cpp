// 519 lines. One reversible four-wall experiment follows both stocks from normal tractions to exact balances.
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
#include <string>
#include <utility>

namespace derivean::simulation::test {
namespace {

using namespace planet;

// The Stokes coefficients and transverse wall weight below use seven cells per panel side.
constexpr unsigned width = 7;
constexpr unsigned count = world::surfaceCellCount(width);
constexpr unsigned center = width * width / 2;
constexpr unsigned basal = 2 * count, top = 3 * count;
constexpr double radius = planetReferenceRadiusMeters;
constexpr double base = radius * 63. / 64.;
constexpr double wavelength = 2. * std::numbers::pi * radius / width;
constexpr double viscosity = 1.e21;
constexpr double seconds = 2.e9;
constexpr double rounding = std::numeric_limits<double>::epsilon();

double wallArea() {
    // At the panel centre the wall half-arc is atan(halfChord). Centres are two half chords apart.
    const double halfChord = std::sin(std::numbers::pi / (4. * width));
    return wavelength * wavelength / 16. * (std::atan(halfChord) / halfChord);
}

struct Experiment {
    double upperViscosity;
    double basalViscosity;
    double duration;
    double surfaceExcess;
    double basalExcess;
    double common;
};

// Bertin et al., Appendix B (B4–B8), with decay at depth. Solve for the four upper
// and two lower exponential coefficients at kD=7/64 for each unit traction, using
// 50 and 90 decimal digits. Last three entries are Fhh-Fhb, Fbb-Fhb and Fhb.
constexpr Experiment lid{3. * viscosity,       viscosity,         seconds, 0.011286353503615286,
                         0.010682686140062023, 2.9838843075879584};
constexpr Experiment uniform{viscosity,       viscosity, seconds, 0.0055626770141300125, 0.004821698019662133,
                             0.99443732298587};
constexpr Experiment melt{viscosity, 1.e-4, 0.125, 0.02734374456811714, 0.02734374456811714, 4596.5734139378665};

struct StockResponse {
    double upper{};
    double lower{};
};

// Integrate the pressure equation by Taylor recurrence, without diagonalizing.
// For the uncapped pulses here the infinity norm of F K times duration / (2 k viscosity)
// is below 0.09. The first omitted interface term is bounded by 0.09^10/11! times the first.
StockResponse reference(const Experiment& experiment, const MantleNetwork& network, double surfaceLoad,
                        double basalLoad) {
    const double surfaceWeight = network.densityKilogramsPerCubicMeter * network.gravityMetersPerSecondSquared;
    const double basalWeight = (network.basalDensityKilogramsPerCubicMeter - network.densityKilogramsPerCubicMeter) *
                               network.basalGravityMetersPerSecondSquared;
    const double step = experiment.duration * radius / (2. * width * experiment.upperViscosity);
    StockResponse displacement;
    for (int order = 1; order <= 10; ++order) {
        const double upper = step * (experiment.surfaceExcess * surfaceLoad - experiment.basalExcess * basalLoad);
        const double lower =
            step * (experiment.common * (surfaceLoad + basalLoad) + experiment.basalExcess * basalLoad);
        displacement.upper += upper;
        displacement.lower += lower;
        surfaceLoad = -surfaceWeight * (upper + lower) / (order + 1.);
        basalLoad = -basalWeight * lower / (order + 1.);
    }
    // Two aligned neighbours relax one cosine.
    return {0.5 * wallArea() * displacement.upper, 0.5 * wallArea() * displacement.lower};
}

MantleWorkspace request(const world::WorldGrid& grid, const MantleNetwork& network, const SilicateColumnState& columns,
                        const Experiment& experiment = uniform, double upperAcceleration = 0.,
                        double deepAcceleration = 0., double surroundingUpperAcceleration = 0.) {
    MantleWorkspace workspace;
    auto& responses = workspace.responses;
    responses.resize(top, {network.basalDensityKilogramsPerCubicMeter, 0., experiment.basalViscosity});
    responses.resize(4 * count,
                     {network.densityKilogramsPerCubicMeter, surroundingUpperAcceleration, experiment.upperViscosity});
    responses[basal + center].buoyancyMetersPerSecondSquared = deepAcceleration;
    responses[top + center].buoyancyMetersPerSecondSquared = upperAcceleration;
    workspace.rates.resize(3 * network.edges.size());
    if (!requestReliefTransfer(grid, network, columns, responses, experiment.duration, workspace)) {
        throw std::runtime_error("Rejected the four-wall relief request");
    }
    return workspace;
}

MantleFlow settle(const world::WorldGrid& grid, const MantleNetwork& network, const SilicateColumnState& columns,
                  MantleWorkspace& workspace, double duration = seconds) {
    MantleFlow flow;
    if (!limitSurfaceTransfer(grid, network.edges, columns.heightMeters, network.densityKilogramsPerCubicMeter,
                              workspace.plate.sections, workspace.plate.mobility, workspace.plate.basalMobility,
                              workspace.plate.exchange, workspace.surfaceKilograms, workspace.basalKilograms) ||
        !settleCirculation(network, columns.massKilograms, workspace.rates, duration, workspace, &flow)) {
        throw std::runtime_error("Rejected simultaneous relief transfers");
    }
    return flow;
}

// An imposed upper stock requires a reaction on both cuts. Eliminate its
// potential from the two integrated rates before bounding either request.
void holdUpperStock(MantleWorkspace& workspace) {
    for (std::size_t edge = 0; edge < workspace.surfaceKilograms.size(); ++edge) {
        const double reaction = -workspace.surfaceKilograms[edge] / workspace.plate.mobility.at(edge);
        workspace.basalKilograms[edge] += workspace.plate.basalMobility.at(edge) * reaction;
        workspace.surfaceKilograms[edge] = 0.;
    }
}

void checkRequest(int& failures, const std::string& inputs, const MantleNetwork& network,
                  const MantleWorkspace& workspace, StockResponse expectedVolume) {
    const auto face = network.edgeBySide[center][1];
    const auto check = [&](const char* stock, double actual, double kilograms) {
        const auto label = std::format("{}, {} stock", inputs, stock);
        // Allow both traction projections and the wall geometry to round.
        if (kilograms == 0.) {
            requireSimulationCondition(failures, actual == 0., label.c_str());
        } else {
            requireSimulationNear(failures, label.c_str(), actual, kilograms, 64. * rounding * std::abs(kilograms),
                                  "kg");
        }
    };
    check("upper", workspace.surfaceKilograms.at(face), network.densityKilogramsPerCubicMeter * expectedVolume.upper);
    check("basal", workspace.basalKilograms.at(face),
          network.basalDensityKilogramsPerCubicMeter * expectedVolume.lower);
}

StockResponse relax(int& failures, const PlanetMaterials& materials, SilicateColumnState& columns, bool prescribed) {
    const auto& network = *materials.network;
    const auto& grid = *materials.inventory->grid;
    auto workspace = request(grid, network, columns, lid);
    if (prescribed) {
        holdUpperStock(workspace);
    }
    const double upperDensity = network.densityKilogramsPerCubicMeter;
    const double lowerDensity = network.basalDensityKilogramsPerCubicMeter;
    const double surfaceLoad = upperDensity * network.gravityMetersPerSecondSquared *
                               (columns.heightMeters[center] - columns.heightMeters[center + 1]);
    const double basalLoad = (lowerDensity - upperDensity) * network.basalGravityMetersPerSecondSquared *
                             (columns.basalDisplacementsMeters[center] - columns.basalDisplacementsMeters[center + 1]);
    auto expectedVolume = reference(lid, network, surfaceLoad, basalLoad);
    if (prescribed) {
        const auto constraint = reference(lid, network, 1., -1.);
        expectedVolume.lower -= expectedVolume.upper * constraint.lower / constraint.upper;
        expectedVolume.upper = 0.;
    }
    const auto inputs = std::format("Pressure drops {} and {} Pa, prescribed {}", surfaceLoad, basalLoad, prescribed);
    checkRequest(failures, inputs, network, workspace, expectedVolume);
    const auto flow = settle(grid, network, columns, workspace);
    for (unsigned stock = 0; stock < 4 * count; ++stock) {
        workspace.opening.push_back({.mass = columns.massCounts[stock], .internalEnergy = columns.energyCounts[stock]});
    }
    if (!world::transportUniformStocks(network.faces, workspace.faceMassCounts, workspace.opening, workspace.result)) {
        throw std::runtime_error("Rejected admitted rock transport");
    }
    auto expected = columns.massCounts;
    for (unsigned edge = 0; edge < network.edges.size(); ++edge) {
        const auto& wall = network.edges[edge];
        expected[basal + wall.first] -= flow.basalTransfers.at(edge);
        expected[basal + wall.second] += flow.basalTransfers.at(edge);
        expected[top + wall.first] -= flow.surfaceTransfers.at(edge);
        expected[top + wall.second] += flow.surfaceTransfers.at(edge);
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
    return expectedVolume;
}

// For the east neighbour two transverse walls also sample the centre.
// Projecting the three row directions onto their corner chord gives Lagrange
// weight 0.006108125085787248. Include the ratio of wall widths over normal spacings.
double admitted(const SilicateColumnState& opening, unsigned stock, unsigned cell, double demand) {
    constexpr double transverse = 0.006265245322844196;
    const auto accept = [&](double mass, unsigned donor, unsigned outlets) {
        return mass / (1. + outlets * std::abs(mass) / opening.massKilograms[stock + donor]);
    };
    const double axial = demand > 0. ? accept(demand, center, 4) : accept(demand, center + 1, 1);
    const unsigned sideDonor = demand > 0. ? center + 1 : center + 1 + width;
    return cell == center ? -4. * axial : axial - 2. * accept(transverse * demand, sideDonor, 2);
}

void checkLoad(int& failures, const PlanetMaterials& materials, const SilicateColumnState& initial, double height,
               bool prescribed) {
    const auto& network = *materials.network;
    const auto& areas = materials.inventory->grid->cellAreasSquareMeters;
    const double density = network.basalDensityKilogramsPerCubicMeter;
    const double upperDensity = network.densityKilogramsPerCubicMeter;
    auto columns = initial;
    const auto perturb = [&](world::QuantityCount change) {
        columns.massCounts[top + center] += change;
        if (!restoreSurfaceColumns(materials, columns)) {
            throw std::runtime_error("Cannot reconstruct the load");
        }
    };
    const double ratio = height / radius;
    world::QuantityCount load{};
    if (!world::quantizeMass(upperDensity * areas[center] * height * (1. + ratio + ratio * ratio / 3.), load)) {
        throw std::runtime_error("Load exceeds the mass range");
    }
    perturb(load);
    const auto opening = columns;
    requireSimulationNear(failures, "Prescribed opening load", columns.heightMeters[center], height,
                          8. * rounding * std::abs(height), "m");
    const auto demandVolume = relax(failures, materials, columns, prescribed);
    for (auto cell : {center, center + 1}) {
        const auto inputs =
            std::format("Load {} m, prescribed {}, cell {}, area {} m²", height, prescribed, cell, areas[cell]);
        const auto check = [&](unsigned stock, double demand) {
            const double moved = admitted(opening, stock, cell, demand);
            const auto change = columns.massCounts[stock + cell] - opening.massCounts[stock + cell];
            // Allow rounding of the traction, geometry, projection and donor fractions.
            if (demand == 0.) {
                requireSimulationCondition(failures, change == 0, "The imposed stock stays exact");
            } else {
                requireSimulationNear(failures, inputs.c_str(), world::massKilograms({.mass = change}), moved,
                                      128. * rounding * std::abs(moved), "kg");
            }
            return moved;
        };
        const double lowerVolume = check(basal, density * demandVolume.lower) / density;
        const double upperVolume = check(top, upperDensity * demandVolume.upper) / upperDensity;
        const auto shifted = [&](double before, double volume) {
            return std::cbrt(before * before * before + 3. * radius * radius * volume / areas[cell]);
        };
        // Directly subtracting radii loses radius-scale rounding at both boundaries.
        requireSimulationNear(failures, inputs.c_str(), columns.basalDisplacementsMeters[cell],
                              shifted(base, lowerVolume) - base, 8. * rounding * radius, "m");
        const double initialRadius = radius + (cell == center ? height : 0.);
        requireSimulationNear(failures, inputs.c_str(), columns.heightMeters[cell],
                              shifted(initialRadius, lowerVolume + upperVolume) - radius, 8. * rounding * radius, "m");
    }
    const double root = columns.basalDisplacementsMeters[center];
    perturb(-load);
    const double unloaded = columns.heightMeters[center];
    relax(failures, materials, columns, prescribed);
    requireSimulationCondition(failures,
                               root * height < 0. && unloaded * height < 0. &&
                                   (columns.basalDisplacementsMeters[center] - root) * height > 0. &&
                                   (columns.heightMeters[center] - unloaded) * height > 0.,
                               "Removing the same mass reverses the motion of the root and the surface");
}

void checkBasalPressure(int& failures, const world::WorldGrid& grid, const MantleNetwork& network,
                        SilicateColumnState columns) {
    const double upperDensity = network.densityKilogramsPerCubicMeter;
    const double lowerDensity = network.basalDensityKilogramsPerCubicMeter;
    const auto check = [&](const Experiment& experiment, StockResponse expected) {
        const auto inputs = std::format("Base {} m, surface {} m, {} s, viscosity ratio {}",
                                        columns.basalDisplacementsMeters[center], columns.heightMeters[center],
                                        experiment.duration, experiment.basalViscosity / experiment.upperViscosity);
        auto workspace = request(grid, network, columns, experiment);
        checkRequest(failures, inputs, network, workspace, expected);
        const auto flow = settle(grid, network, columns, workspace, experiment.duration);
        const auto face = network.edgeBySide[center][1];
        const double upper = world::massKilograms({.mass = flow.surfaceTransfers.at(face)}) / upperDensity;
        const double lower = world::massKilograms({.mass = flow.basalTransfers.at(face)}) / lowerDensity;
        requireSimulationCondition(failures, upper < 0. && lower + upper > 0.,
                                   "A raised base draws in upper rock while both cuts subside after admission");
    };
    columns.basalDisplacementsMeters[center] = 16.;
    const double pressure = 16. * (lowerDensity - upperDensity) * network.basalGravityMetersPerSecondSquared;
    auto pulse = uniform;
    pulse.duration = 0.125;
    for (const auto& experiment : {pulse, melt, uniform}) {
        check(experiment, reference(experiment, network, 0., pressure));
    }
    // At 10^15 s even the slower exponent exceeds 4. Both cuts lose 1/16 of their
    // displacement per axial wall. The upper stock must move against its own head.
    columns.heightMeters[center] = 8.;
    columns.basalDisplacementsMeters[center] = 24.;
    auto interval = uniform;
    interval.duration = 1.e15;
    check(interval, {-wallArea(), 1.5 * wallArea()});
}

void checkSupport(int& failures, const world::WorldGrid& grid, const MantleNetwork& network,
                  SilicateColumnState columns) {
    // Each nonzero source has the same isolated impulse. Its wave number follows
    // from the four axial neighbours, independently of the wall response at kR=7.
    const double ratio = grid.cellAreasSquareMeters[center + 1] / grid.cellAreasSquareMeters[center];
    const double waveNumber = std::sqrt(2. * (1. + ratio)) / (radius * std::sin(std::numbers::pi / (2. * width)));
    const double contact = waveNumber * (radius - base);
    const double bottom = waveNumber * (radius - referenceRadiiMeters[2]);

    // Equal viscosities. For x=kz and t=kD, reflect H(x)=(1+x)exp(-x) from
    // Eksinchol et al., Appendix A (2). The odd image gives zero speed and shear
    // at the surface and continuous velocity and shear at the contact (Bertin B5).
    // The unit basal mode is B(x)=[H(|x-t|)-H(x+t)]/[1-H(2t)].
    // The unit surface mode is H(x)-H(t)B(x). Integrate each against rho*a
    // by reciprocity (Squires et al., A4), loading only the directly coupled pair.
    // Integrate H over a span directly, avoiding the difference of two long integrals at depth.
    const auto integral = [](double start, double span) {
        return std::exp(-start) * (-(2. + start) * std::expm1(-span) - span * std::exp(-span));
    };
    const auto deficit = [](double depth) {
        return -std::expm1(std::log1p(depth) - depth);
    };
    // Factor the upper integral of the image difference as 2(1-exp(-t))(1-H(t)).
    const double normalization = waveNumber * deficit(2. * contact);
    const double basalFromUpperMeters = -2. * std::expm1(-contact) * deficit(contact) / normalization;
    const double basalFromDeepMeters =
        (integral(0., 2. * contact) - integral(bottom - contact, 2. * contact)) / normalization;
    const double contactSpeed = (1. + contact) * std::exp(-contact);
    const double surfaceFromUpperMeters = integral(0., contact) / waveNumber - contactSpeed * basalFromUpperMeters;
    const double surfaceFromDeepMeters =
        integral(contact, bottom - contact) / waveNumber - contactSpeed * basalFromDeepMeters;
    const double density = network.densityKilogramsPerCubicMeter;
    const double lowerDensity = network.basalDensityKilogramsPerCubicMeter;
    const double weight = density * network.gravityMetersPerSecondSquared;
    const double contrast = (lowerDensity - density) * network.basalGravityMetersPerSecondSquared;
    const double share = (1. + width / 64.) / std::exp(width / 64.);
    // With a density contrast the last pair supports a rise over a depressed base.
    for (const auto& [upperAcceleration, deepAcceleration] :
         {std::pair{0.001, 0.}, std::pair{0., 0.001}, std::pair{0.001, 0.001}, std::pair{0.001, -0.00001}}) {
        const double upperForceDensity = density * upperAcceleration;
        const double deepForceDensity = lowerDensity * deepAcceleration;
        const double surfaceSupportPascals =
            upperForceDensity * surfaceFromUpperMeters + deepForceDensity * surfaceFromDeepMeters;
        const double basalSupportPascals =
            upperForceDensity * basalFromUpperMeters + deepForceDensity * basalFromDeepMeters;
        const double support = (surfaceSupportPascals + basalSupportPascals) / weight;
        columns.heightMeters[center] =
            (surfaceSupportPascals + (contrast == 0. ? share * basalSupportPascals : 0.)) / weight;
        columns.basalDisplacementsMeters[center] = contrast == 0. ? 0. : basalSupportPascals / contrast;
        const auto workspace = request(grid, network, columns, uniform, upperAcceleration, deepAcceleration);
        const auto& reading = workspace.plate.exchange[center];
        const auto inputs = std::format("Upper {} and deep {} m/s², basal density {} kg/m³", upperAcceleration,
                                        deepAcceleration, lowerDensity);
        const double tolerance = 16. * rounding * support;
        requireSimulationNear(failures, inputs.c_str(), reading.upperSupportMeters, surfaceSupportPascals / weight,
                              tolerance, "m");
        requireSimulationNear(failures, inputs.c_str(), reading.dynamicSupportMeters, support, tolerance, "m");
        requireSimulationNear(failures, inputs.c_str(), reading.excessHeadMeters,
                              columns.heightMeters[center] - surfaceSupportPascals / weight, tolerance, "m");
        requireSimulationNear(failures, inputs.c_str(), reading.basalLoadPascals,
                              contrast == 0. ? -basalSupportPascals : 0., tolerance * weight, "Pa");
        // Allow rounding of the depth integral and cancellation against the imposed loads.
        const double massTolerance = 32. * rounding * support * density * wallArea() / 16.;
        if (contrast == 0.) {
            // At zero surface speed the contact still moves with coefficient Fbb - Fhb².
            const double residual = uniform.basalExcess + share * (1. - share);
            const double upperOutflow =
                wallArea() * density * basalSupportPascals * residual * seconds * radius / (4. * viscosity * width);
            const auto face = network.edgeBySide[center][1];
            requireSimulationNear(failures, inputs.c_str(), workspace.surfaceKilograms[face], upperOutflow,
                                  massTolerance, "kg");
            requireSimulationNear(failures, inputs.c_str(), workspace.basalKilograms[face], -upperOutflow,
                                  massTolerance, "kg");
            columns.heightMeters[center] = support;
            const auto full = request(grid, network, columns, uniform, upperAcceleration, deepAcceleration);
            // The complete support balances total pressure. The surface only sees Fhb times the basal force.
            const double moved = full.surfaceKilograms[face] + full.basalKilograms[face];
            const double decay = 2. * viscosity * width / (radius * weight);
            const double expected = -0.5 * wallArea() * density * (1. - share) * basalSupportPascals / weight *
                                    std::expm1(-seconds / decay);
            requireSimulationNear(failures, inputs.c_str(), moved, expected, massTolerance, "kg");
        } else {
            for (const auto* masses : {&workspace.surfaceKilograms, &workspace.basalKilograms}) {
                const auto [least, greatest] = std::ranges::minmax(*masses);
                requireSimulationNear(failures, inputs.c_str(), std::max(-least, greatest), 0., massTolerance, "kg");
            }
            // Remove just the basal displacement. The admitted flow must restore it,
            // including the root under the rise driven by the opposing sources.
            columns.basalDisplacementsMeters[center] = 0.;
            auto displaced = request(grid, network, columns, uniform, upperAcceleration, deepAcceleration);
            const auto flow = settle(grid, network, columns, displaced);
            const auto face = network.edgeBySide[center][1];
            const int direction = basalSupportPascals > 0. ? 1 : -1;
            const auto label =
                std::format("{}, restoring basal motion from 0 m toward {} m", inputs, basalSupportPascals / contrast);
            requireSimulationCondition(failures,
                                       direction * flow.basalTransfers.at(face) < 0 &&
                                           direction * flow.surfaceTransfers.at(face) > 0,
                                       label.c_str());
        }
    }
}

void checkCompensation(int& failures, const world::WorldGrid& grid, MantleNetwork network,
                       SilicateColumnState columns) {
    const std::vector<world::QuantityCount> stationary(network.faces.size());
    auto flat = request(grid, network, columns);
    settle(grid, network, columns, flat);
    requireSimulationCondition(failures, flat.faceMassCounts == stationary, "Both layers at rest without a load");
    // Hemingway & Matsuyama (2017), section 2.3 (3). A 16 m root balances an 8 m rise.
    network.basalDensityKilogramsPerCubicMeter = 2. * network.densityKilogramsPerCubicMeter;
    network.basalGravityMetersPerSecondSquared = network.gravityMetersPerSecondSquared / 2.;
    columns.heightMeters[center] = 8.;
    columns.basalDisplacementsMeters[center] = -16.;
    auto workspace = request(grid, network, columns);
    const auto edge = network.edgeBySide[center][1];
    const double scale = workspace.surfaceKilograms[edge];
    requireSimulationCondition(failures, scale > 0. && workspace.basalKilograms[edge] < 0.,
                               "At equal total pressure, free upper rock spreads and the root rises");
    holdUpperStock(workspace);
    const auto [least, greatest] = std::ranges::minmax(workspace.basalKilograms);
    // Cancellation of the free response against the imposed reaction rounds on the scale of the free transfer.
    requireSimulationNear(failures, "Fixed upper rock, 8 m rise and 16 m root", std::max(-least, greatest), 0.,
                          16. * rounding * scale, "kg");
    // Only the spatially uniform limit has linear test speeds through the lid.
    // Each cut receives exactly half its buoyancy, balancing +8 and +16 metres.
    network.gravityMetersPerSecondSquared = 8.;
    network.basalGravityMetersPerSecondSquared = 4.;
    std::ranges::fill(columns.heightMeters, 8.);
    std::ranges::fill(columns.basalDisplacementsMeters, 16.);
    constexpr double acceleration = 128. / (radius - base);
    auto balanced = request(grid, network, columns, uniform, acceleration, 0., acceleration);
    const auto& reading = balanced.plate.exchange[center];
    requireSimulationCondition(failures, reading.excessHeadMeters == 0. && reading.basalLoadPascals == 0.,
                               "Uniform lid buoyancy cancels both tractions exactly");
    settle(grid, network, columns, balanced);
    requireSimulationCondition(failures, balanced.faceMassCounts == stationary,
                               "Zero residual at both displaced cuts keeps every face at rest");
    // A one-unit change in the last place at the centre must break the balance in either direction.
    for (int direction : {-1, 1}) {
        columns.basalDisplacementsMeters[center] = std::nextafter(16., 16. + direction);
        auto shifted = request(grid, network, columns, uniform, acceleration, 0., acceleration);
        const auto flow = settle(grid, network, columns, shifted);
        const auto inputs = std::format("Base {} m, opposite stock transfers across equilibrium at 16 m",
                                        columns.basalDisplacementsMeters[center]);
        requireSimulationCondition(
            failures, direction * flow.basalTransfers.at(edge) > 0 && direction * flow.surfaceTransfers.at(edge) < 0,
            inputs.c_str());
    }
}

void checkHomogeneous(int& failures, const world::WorldGrid& grid, const MantleNetwork& network,
                      SilicateColumnState columns) {
    // Infinitesimal relief keeps both donor fractions within one rounding unit of unity.
    columns.heightMeters[center] = 1.e-11;
    columns.basalDisplacementsMeters[center] = -16.; // A buried displacement has zero weight at equal densities.
    auto workspace = request(grid, network, columns);
    const auto flow = settle(grid, network, columns, workspace);
    const double density = network.densityKilogramsPerCubicMeter;
    // Eksinchol et al., Appendix A (2), homogeneous half-space relaxation.
    const double decay = 2. * viscosity * width / (radius * density * network.gravityMetersPerSecondSquared);
    const double mass = -0.5 * wallArea() * density * 1.e-11 * std::expm1(-seconds / decay);
    const auto potential = reference(uniform, network, density, -density);
    for (auto edge : network.edgeBySide[center]) {
        const auto inputs = std::format("Single normal mode, 1e-11 m, edge {}", edge);
        const double expected = network.edges[edge].first == center ? mass : -mass;
        const auto accepted = flow.basalTransfers.at(edge) + flow.surfaceTransfers.at(edge);
        // Allow both splits, pressure conversion, quantization and addition to round.
        const double tolerance = 8. * rounding * mass;
        const double requested = workspace.basalKilograms[edge] + workspace.surfaceKilograms[edge];
        requireSimulationNear(failures, inputs.c_str(), requested, expected, tolerance, "kg");
        requireSimulationNear(failures, inputs.c_str(), world::massKilograms({.mass = accepted}), expected, tolerance,
                              "kg");
        const auto check = [&](double actual, double volume) {
            const double mobility = density * volume / seconds;
            requireSimulationNear(failures, inputs.c_str(), actual, mobility, 32. * rounding * std::abs(mobility),
                                  "kg s/m²");
        };
        check(workspace.plate.mobility[edge], potential.upper);
        check(workspace.plate.basalMobility[edge], potential.lower);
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
    const auto& areas = state.grid->cellAreasSquareMeters;
    requireSimulationCondition(failures,
                               network.basalDensityKilogramsPerCubicMeter > network.densityKilogramsPerCubicMeter &&
                                   areas[center] != areas[center + 1],
                               "Light over dense rock with unequal centre and neighbour areas");
    for (const double height : {64., -64.}) {
        checkLoad(failures, *state.materials, initial, height, false);
        checkLoad(failures, *state.materials, initial, height, true);
    }
    checkBasalPressure(failures, *state.grid, network, initial);
    checkSupport(failures, *state.grid, network, initial);
    checkCompensation(failures, *state.grid, network, initial);
    network.basalDensityKilogramsPerCubicMeter = network.densityKilogramsPerCubicMeter;
    checkHomogeneous(failures, *state.grid, network, initial);
    checkSupport(failures, *state.grid, network, initial);
    return failures;
}

} // namespace derivean::simulation::test
