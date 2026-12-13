#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "plate-contact/fn/PlateContact.hpp"
#include "silicate-strength/constant/StrengthReference.hpp"
#include "surface-strain/schema/SurfaceStrainGeometry.hpp"
#include "thrust-drive/fn/ThrustDrives.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using namespace planet;

constexpr double seconds = 1.e10;
constexpr double angle = 1.e-6;
constexpr unsigned panelWidth = 7;
constexpr double halfWidth = std::numbers::pi / (4. * panelWidth);
constexpr double radius = planetReferenceRadiusMeters;
constexpr auto top = mantleLayers - 1;

// On the middle +X to +Y seam the three wall midpoints lie in the XY plane.
// With angular half-width a, integrated mass divided by density, radial sector
// volume and unit chord gives rotation about Z +/- sin(a) cos(a) times north strain.
world::QuantityCount wallMass(const MantleNetwork& network, double across) {
    constexpr double inner = referenceRadiiMeters[top];
    constexpr double volume = (radius * radius * radius - inner * inner * inner) / 3.;
    const double height = std::tan(halfWidth);
    const double chord = 2. * height / std::sqrt(1. + across * across + height * height);
    world::QuantityCount mass{};
    if (!world::quantizeMass(network.densityKilogramsPerCubicMeter * volume * chord * angle, mass)) {
        throw std::runtime_error("Cannot represent the seam load");
    }
    return mass;
}

void checkSeam(int& failures, const world::WorldGrid& grid, const MantleNetwork& network) {
    constexpr auto middle = (panelWidth / 2 + 1) * panelWidth - 1;
    const auto index = network.edgeBySide[middle][1];
    const auto& edge = network.edges[index];
    const auto width = grid.totalCellCount;
    const auto walls = network.edges.size();
    const auto load = wallMass(network, std::tan(std::numbers::pi / 4. - 2. * halfWidth));
    const auto transfer = wallMass(network, 1.) + 1; // One count beyond the binary64 projection.
    MantleWorkspace workspace;
    auto& plate = workspace.plate;
    plate.sections.resize(width);
    plate.resistance.resize(width);
    plate.requestedKilogramsPerSecond.assign(walls, NAN);
    workspace.faceMassCounts.resize(network.faces.size());
    auto counts = std::span{workspace.faceMassCounts}.subspan(top * walls, walls);
    std::vector<MantleResponse> responses(mantleLayers * width, {.densityKilogramsPerCubicMeter = 3200.});
    auto surface = std::span{responses}.last(width);
    const auto outward = [&](std::uint32_t cell, unsigned side, world::QuantityCount mass) {
        const auto wall = network.edgeBySide[cell][side];
        counts[wall] = network.edges[wall].first == cell ? mass : -mass;
    };
    // Two open cuts retain only the north component 3 eta V.
    const auto connect = [&](std::uint32_t cell, double fraction, double viscosity, double thickness, double volume) {
        auto& section = plate.sections[cell];
        section.strength.shearModulusPascals = fraction * intactShearModulusPascals;
        section.viscosityPascalSeconds = viscosity;
        section.thicknessMeters = thickness;
        section.volumeCubicMeters = volume;
        plate.resistance[cell].northNorth = 3. * viscosity * volume;
    };
    connect(edge.first, 0.75, 2.e21, 100000., 4.e17);
    connect(edge.second, 0.25, 3.e21, 90000., 3.e17);
    const auto opposite = edge.secondSide ^ 1u;
    outward(edge.first, 0, -4 * load);
    outward(edge.second, opposite, -4 * load);
    outward(edge.first, 3, 2 * load);
    workspace.faceMassCounts[(top - 1) * walls + index] = -9 * transfer;
    std::vector<ThrustDrive> drives;
    const auto evaluate = [&](double duration = seconds) {
        return thrustDrives(grid, network, responses, duration, workspace, drives);
    };
    const auto sample = [&](double duration) {
        if (!evaluate(duration) || drives.size() != 1) {
            throw std::runtime_error("Expected one drive at the +X/+Y seam");
        }
        return drives.front();
    };

    double previousSlide{};
    for (bool reverse : {false, true}) {
        counts[index] = reverse ? -transfer : transfer;
        const auto source = reverse ? edge.second : edge.first;
        const auto host = reverse ? edge.first : edge.second;
        surface[source].densityKilogramsPerCubicMeter = 3250.;
        surface[host].densityKilogramsPerCubicMeter = 3200.;
        const auto settled = workspace.faceMassCounts;
        const auto drive = sample(seconds);
        requireSimulationCondition(failures,
                                   drive.edgeIndex == index && drive.sourceCellIndex == source &&
                                       drive.hostCellIndex == host &&
                                       drive.hostSide == (reverse ? edge.firstSide : edge.secondSide) &&
                                       drive.acceptedMassCounts == transfer && workspace.faceMassCounts == settled,
                                   "Preserve exact settled counts and map the receiving panel side");
        requireSimulationCondition(
            failures,
            drive.densityContrastKilogramsPerCubicMeter == 50. && drive.connectedFraction == 0.25 &&
                drive.viscosityPascalSeconds == (reverse ? 3.e21 : 2.e21) && drive.thicknessMeters == 90000.,
            "Use the upper density contrast, weaker connection, thinner section and entering viscosity");

        // Wall amplitudes (4, +/-1, -4) in microradians. Centre rotations
        // are adjacent means. Strains are differences divided by sin(2a).
        // Allow 2e-13 relative for geometry, the constrained fit and projections.
        const double length = 2. * radius * std::atan(std::tan(halfWidth) / std::sqrt(2.));
        requireSimulationNear(failures, "Great-circle seam length", drive.edgeLengthMeters, length, 2.e-13 * length,
                              "m");
        requireSimulationNear(failures, "Shortening from both frames", drive.shorteningMeters, 4. * angle * radius,
                              5.e-12, "m");
        const auto vertical = [&](std::uint32_t cell) {
            const auto rotation = plate.motion[cell].rotationRadians;
            return (rotation.coordinateX - rotation.coordinateY) * radius * seconds / std::sqrt(2.);
        };
        const double sliding = vertical(edge.second) - vertical(edge.first);
        requireSimulationNear(failures, "Second minus first along +Z", drive.slidingMeters, sliding, 5.e-12, "m");
        requireSimulationCondition(failures, sliding != 0., "Transverse transfer creates measurable sliding");
        if (reverse) {
            requireSimulationNear(failures, "Same signed sliding after donor reversal", drive.slidingMeters,
                                  previousSlide, 5.e-12, "m");
        }
        previousSlide = drive.slidingMeters;
        const double compression = (reverse ? 2.7e6 : 1.8e6) / std::sin(2. * halfWidth);
        requireSimulationNear(failures, "Lesser transmitted compression", drive.compressionPascals, compression, 3.e-6,
                              "Pa");
        const auto slower = sample(2. * seconds);
        requireSimulationNear(failures, "Same mass in twice the time", slower.compressionPascals, compression / 2.,
                              3.e-6, "Pa");
        requireSimulationCondition(
            failures, slower.shorteningMeters == drive.shorteningMeters && slower.slidingMeters == drive.slidingMeters,
            "Equal transfers keep both displacements");
    }

    auto& density = surface[edge.second].densityKilogramsPerCubicMeter;
    density = 3200.;
    requireSimulationCondition(failures, evaluate() && drives.empty(), "Equal buoyancy clears the previous drive");
    density = 3199.;
    requireSimulationCondition(failures, evaluate() && drives.empty(), "Lighter donor cannot dive");
    density = std::nextafter(3200., 3250.);
    requireSimulationCondition(failures, evaluate() && drives.size() == 1, "Resolve the smallest positive contrast");
    auto& modulus = plate.sections[edge.first].strength.shearModulusPascals;
    modulus = 0.;
    requireSimulationCondition(failures, evaluate() && drives.empty(), "Molten host cannot transmit compression");
    modulus = intactShearModulusPascals;
    outward(edge.second, opposite, 0);
    requireSimulationCondition(failures, evaluate() && drives.empty(), "Converging frames with one tensile section");
    outward(edge.second, opposite, 8 * load);
    requireSimulationCondition(failures, evaluate() && drives.empty(), "Opening frames cannot drive underthrust");
    outward(edge.second, opposite, -4 * load);
    counts[index] = 0;
    requireSimulationCondition(failures, evaluate() && drives.empty(), "No material crosses the converging seam");

    counts[index] = -transfer;
    auto incomplete = network;
    incomplete.plateContactGeometry.clear();
    requireSimulationCondition(failures,
                               !thrustDrives(grid, incomplete, responses, seconds, workspace, drives) && drives.empty(),
                               "Reject synthetic networks without contact geometry");
    incomplete = network;
    incomplete.plateContactGeometry[index].normal = {};
    requireSimulationCondition(failures,
                               !thrustDrives(grid, incomplete, responses, seconds, workspace, drives) && drives.empty(),
                               "Reject a malformed seam frame");
    auto stationary = std::make_shared<SurfaceStrainGeometry>(*network.strain);
    for (auto& stencil : stationary->stencils) {
        for (auto& weights : stencil.weightsPerKilogram) {
            weights[0] = weights[1] = weights[2] = 0.;
        }
    }
    incomplete = network;
    incomplete.strain = stationary;
    requireSimulationCondition(failures,
                               thrustDrives(grid, incomplete, responses, seconds, workspace, drives) && drives.empty(),
                               "Compression without relative motion cannot drive underthrust");
    requireSimulationCondition(failures, evaluate() && !drives.empty() && !evaluate(0.) && drives.empty(),
                               "Reject zero duration without replaying the previous drive");
    // The corresponding -X/+Y seam is outside both reconstruction stencils.
    const auto distantIndex = network.edgeBySide[middle + panelWidth * panelWidth][1];
    const auto& distant = network.edges[distantIndex];
    connect(distant.first, 0.75, 2.e21, 100000., 4.e17);
    connect(distant.second, 0.25, 3.e21, 90000., 3.e17);
    outward(distant.first, 0, -4 * load);
    outward(distant.second, distant.secondSide ^ 1u, -4 * load);
    counts[distantIndex] = transfer;
    surface[distant.first].densityKilogramsPerCubicMeter = 3300.;
    requireSimulationCondition(failures,
                               evaluate() && drives.size() == 2 && drives.front().edgeIndex == index &&
                                   drives.back().edgeIndex == distantIndex &&
                                   drives.front().slidingMeters == previousSlide,
                               "Adding a distant drive preserves local motion and canonical edge order");
    counts.back() = std::numeric_limits<world::QuantityCount>::min();
    requireSimulationCondition(failures, !evaluate() && drives.empty(), "Reject unrepresentable magnitude atomically");
}

} // namespace

int runThrustDriveTests() {
    int failures{};
    const auto grid =
        world::buildWorldGrid(panelWidth, planet::referenceRadiiMeters, planet::planetReferenceRadiusMeters);
    if (!grid) {
        throw std::runtime_error("Cannot build thrust test grid");
    }
    const auto inventory = planet::makeInitialInventory(grid, std::nullopt);
    if (!inventory) {
        throw std::runtime_error("Cannot assemble the thrust test inventory");
    }
    const auto profile = planet::deriveHydrostaticProfile(*inventory);
    if (!profile) {
        throw std::runtime_error("Missing thrust test profile");
    }
    const auto network = planet::buildMantleNetwork(*grid, *profile);
    if (!network || !network->strain || network->plateContactGeometry.size() != network->edges.size()) {
        throw std::runtime_error("Missing surface contacts");
    }
    bool aligned = true;
    for (std::size_t index = 0; index < network->edges.size(); ++index) {
        aligned &= network->plateContactGeometry[index] == planet::plateContactGeometry(*grid, network->edges[index]);
    }
    requireSimulationCondition(failures, aligned, "All precomputed contacts follow canonical edge order");
    checkSeam(failures, *grid, *network);
    return failures;
}

} // namespace derivean::simulation::test
