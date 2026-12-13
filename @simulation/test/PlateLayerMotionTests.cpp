#include "SimulationTestSupport.hpp"
#include "fault-history/schema/FaultState.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "plate-survey/fn/SurveyPlates.hpp"
#include "plate-survey/schema/PlateSurvey.hpp"
#include "surface-strain/fn/SurfaceStrain.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using world::QuantityCount;
constexpr auto top = planet::mantleLayers - 1;
constexpr auto basal = top - 1;
constexpr auto& radii = planet::referenceRadiiMeters;
constexpr QuantityCount transfer = world::UnsignedCount{1} << (static_cast<unsigned>(world::massFractionBits) + 54u);
constexpr double roundoff = std::numeric_limits<double>::epsilon();

double cube(double value) {
    return value * value * value;
}

planet::MantleFlow emptyInterval(const planet::MantleNetwork& network) {
    const auto width = network.edgeBySide.size();
    auto faults = std::make_shared<planet::FaultState>();
    faults->markers.resize(width);
    planet::MantleFlow flow;
    flow.durationSeconds = 1.e12;
    flow.faults = faults;
    flow.openingDynamicSupportMeters.resize(width);
    flow.openingUpperSupportMeters.resize(width);
    flow.openingHeightsMeters.resize(width);
    flow.openingBasalDisplacementsMeters.resize(width);
    flow.transfers.resize(network.faces.size());
    flow.basalTransfers.resize(network.edges.size());
    flow.surfaceTransfers.resize(network.edges.size());
    flow.sheetTransfers.resize(network.edges.size());
    return flow;
}

bool survey(const world::WorldGrid& grid, const planet::MantleNetwork& network, planet::MantleFlow& flow,
            std::span<const double> heights, bool prepareMotion = false) {
    planet::PlateWorkspace workspace;
    workspace.sections.resize(grid.totalCellCount);
    workspace.resistance.resize(grid.totalCellCount);
    const double surface = grid.planetRadiusMeters;
    const double volumePerArea = (cube(surface) - cube(radii[top])) / (3. * surface * surface);
    for (unsigned cell = 0; cell < grid.totalCellCount; ++cell) {
        workspace.sections[cell].volumeCubicMeters = grid.cellAreasSquareMeters[cell] * volumePerArea;
    }
    if (prepareMotion) {
        const auto edges = network.edges.size();
        std::vector<double> rates(edges);
        for (std::size_t edge = 0; edge < edges; ++edge) {
            rates[edge] = world::massKilograms(flow.transfers[top * edges + edge]) / flow.durationSeconds;
        }
        workspace.motion.resize(grid.totalCellCount);
        if (!planet::reconstructLayerMotion(*network.strain, rates, 1., surface, workspace.motion)) {
            return false;
        }
    }
    return planet::surveyPlates(grid, network, heights, workspace, flow, prepareMotion);
}

void checkRotation(int& failures, const world::WorldGrid& grid, const planet::MantleNetwork& network) {
    auto flow = emptyInterval(network);
    // For rigid rotation, (rotation cross direction) dot normal is the arc derivative
    // of rotation dot direction. Difference the endpoint potentials in counts so each
    // polygon closes exactly. Two opposed pairs also close the four-layer budget.
    constexpr world::Vector3Double pole{1., -2., 3.};
    const auto potential = [pole](world::Vector3Double corner) {
        QuantityCount mass{};
        if (!world::quantizeMass(0x1p54 * world::computeDotProduct(pole, corner), mass)) {
            throw std::runtime_error("Unrepresentable rotation potential");
        }
        return mass;
    };
    constexpr std::array<unsigned, 4> starts{3, 1, 0, 2};
    constexpr std::array signs{1, -1, -1, 1};
    const auto edges = network.edges.size();
    for (std::size_t index = 0; index < edges; ++index) {
        const auto& edge = network.edges[index];
        const auto& corners = grid.cellPolygonCornerDirections[edge.first];
        const auto start = starts[edge.firstSide];
        const auto mass = potential(corners[(start + 1) % 4]) - potential(corners[start]);
        for (std::size_t layer = 0; layer < planet::mantleLayers; ++layer) {
            flow.transfers[layer * edges + index].mass = signs[layer] * mass;
        }
    }
    if (!survey(grid, network, flow, flow.openingHeightsMeters)) {
        throw std::runtime_error("Rejected rotation of the four shells");
    }
    auto reuse = flow;
    reuse.plateSurvey.reset();
    requireSimulationCondition(failures,
                               survey(grid, network, reuse, flow.openingHeightsMeters, true) && reuse.plateSurvey &&
                                   *reuse.plateSurvey == *flow.plateSurvey,
                               "Settled surface motion and direct reconstruction agree across all layers");
    for (std::size_t layer = 0; layer < planet::mantleLayers; ++layer) {
        const double radius = layer == top ? radii[top + 1] : (radii[layer] + radii[layer + 1]) / 2.;
        const double density =
            layer == top ? network.densityKilogramsPerCubicMeter : network.basalDensityKilogramsPerCubicMeter;
        const double massPerSteradian = density * (cube(radii[layer + 1]) - cube(radii[layer])) / 3.;
        const auto rotation =
            world::scaleVector(pole, signs[layer] * 0x1p54 / (flow.durationSeconds * massPerSteradian));
        double rotationError{}, speedError{}, strainRate{};
        for (unsigned cell = 0; cell < grid.totalCellCount; ++cell) {
            const auto& sample = flow.plateSurvey->layers[layer * grid.totalCellCount + cell];
            const auto velocity =
                world::scaleVector(world::computeCrossProduct(rotation, grid.cellDirections[cell]), radius);
            rotationError = std::max(rotationError, world::computeVectorLength(world::subtractVectors(
                                                        sample.angularVelocityRadiansPerSecond, rotation)));
            speedError = std::max(speedError, world::computeVectorLength(world::subtractVectors(
                                                  sample.tangentVelocityMetersPerSecond, velocity)));
            strainRate = std::max(strainRate, sample.strainRatePerSecond);
        }
        // Corner differencing, projection and differentiation on a seven-wide panel.
        const double tolerance = 512. * roundoff * world::computeVectorLength(rotation);
        requireSimulationNear(failures, "Rigid shell rotation", rotationError, 0., tolerance, "rad/s");
        requireSimulationNear(failures, "Rigid shell tangent velocity", speedError, 0., tolerance * radius, "m/s");
        requireSimulationNear(failures, "No shear in rigid rotation", strainRate, 0., tolerance, "1/s");
    }
}

void checkRadial(int& failures, const world::WorldGrid& grid, const planet::MantleNetwork& network,
                 const char* description, std::array<QuantityCount, top> upward, QuantityCount basalTransfer,
                 QuantityCount sheet = 0) {
    auto flow = emptyInterval(network);
    const auto index = network.edgeBySide.front()[1];
    const auto& edge = network.edges[index];
    const auto edges = network.edges.size();
    const auto width = grid.totalCellCount;
    // One closed ring per radial face plus two stock-changing transfers.
    flow.basalTransfers[index] = basalTransfer;
    flow.surfaceTransfers[index] = sheet;
    flow.sheetTransfers[index] = sheet;
    flow.transfers[basal * edges + index].mass = basalTransfer;
    flow.transfers[top * edges + index].mass = sheet;
    for (std::size_t layer = 0; layer < top; ++layer) {
        const auto radial = planet::mantleLayers * edges + layer * width;
        flow.transfers[radial + edge.first].mass = upward[layer];
        flow.transfers[radial + edge.second].mass = -upward[layer];
        flow.transfers[layer * edges + index].mass -= upward[layer];
        flow.transfers[(layer + 1) * edges + index].mass += upward[layer];
    }
    const double density = network.basalDensityKilogramsPerCubicMeter;
    const double surface = grid.planetRadiusMeters;
    const double volume = world::massKilograms({.mass = basalTransfer}) / density +
                          world::massKilograms({.mass = sheet}) / network.densityKilogramsPerCubicMeter;
    std::vector<double> heights(width);
    for (auto cell : {edge.first, edge.second}) {
        const double gain = cell == edge.first ? -volume : volume;
        const double angle = grid.cellAreasSquareMeters[cell] / (surface * surface);
        heights[cell] = std::cbrt(cube(surface) + 3. * gain / angle) - surface;
    }
    if (!survey(grid, network, flow, heights)) {
        throw std::runtime_error(description);
    }
    for (auto cell : {edge.first, edge.second}) {
        for (std::size_t layer = 0; layer < top; ++layer) {
            // Fixed subvolume below the midpoint: bottom inflow minus its share of net lateral outflow.
            const double middle = (radii[layer] + radii[layer + 1]) / 2.;
            const double fraction = (cube(middle) - cube(radii[layer])) / (cube(radii[layer + 1]) - cube(radii[layer]));
            const double lower = layer ? world::massKilograms({.mass = upward[layer - 1]}) : 0.;
            const double lateral = world::massKilograms(flow.transfers[layer * edges + index]);
            const double area = grid.cellAreasSquareMeters[cell] * middle * middle / (surface * surface);
            const double sign = cell == edge.first ? 1. : -1.;
            const double speed = sign * (lower - lateral * fraction) / (density * area * flow.durationSeconds);
            const auto& sample = flow.plateSurvey->layers[layer * width + cell];
            // Allow rounding of the independent differences of cubes, including the one-count case.
            requireSimulationNear(failures, description, sample.outwardVelocityMetersPerSecond, speed,
                                  64. * roundoff * std::abs(speed) + std::numeric_limits<double>::min(), "m/s");
        }
        requireSimulationCondition(failures,
                                   flow.plateSurvey->layers[top * width + cell].outwardVelocityMetersPerSecond ==
                                       heights[cell] / flow.durationSeconds,
                                   "Top follows the measured change of height");
    }
}

void checkRejection(int& failures, const world::WorldGrid& grid, planet::MantleNetwork network) {
    auto flow = emptyInterval(network);
    const auto rejected = [&] {
        return !survey(grid, network, flow, flow.openingHeightsMeters) && !flow.plateSurvey;
    };
    const auto edge = network.edgeBySide.front()[1];
    const auto upperFace = planet::mantleLayers * network.edges.size() + basal * grid.totalCellCount;
    flow.transfers[upperFace].mass = std::numeric_limits<QuantityCount>::max();
    flow.basalTransfers[edge] = -1;
    requireSimulationCondition(failures, rejected(), "Reject an overflowing sum of exchange and swept mass");
    flow.transfers[upperFace].mass = 0;
    flow.basalTransfers.clear();
    requireSimulationCondition(failures, rejected(), "Reject an incomplete basal transfer record");
    flow.basalTransfers.resize(network.edges.size());
    const auto contact = network.plateContactGeometry.back();
    network.plateContactGeometry.pop_back();
    requireSimulationCondition(failures, rejected(), "Reject a missing wall in the common contact frame");
    network.plateContactGeometry.push_back(contact);
    network.plateContactGeometry.back().up = {};
    requireSimulationCondition(failures, rejected(), "Reject a collapsed contact frame");
    network.plateContactGeometry.back() = contact;
    network.basalDensityKilogramsPerCubicMeter = 0.;
    requireSimulationCondition(failures, rejected(), "Reject a missing basal density even at rest");
    network.basalDensityKilogramsPerCubicMeter = std::numeric_limits<double>::infinity();
    requireSimulationCondition(failures, rejected(), "Reject a nonfinite basal density even at rest");
}

} // namespace

int runPlateLayerMotionTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(7, radii, planet::planetReferenceRadiusMeters);
    const auto inventory = planet::makeInitialInventory(grid, std::nullopt).value();
    const auto network = planet::buildMantleNetwork(*grid, planet::deriveHydrostaticProfile(inventory).value());
    if (!network || !network->strain) {
        throw std::runtime_error("Missing plate survey geometry");
    }
    checkRotation(failures, *grid, *network);
    checkRadial(failures, *grid, *network, "Basal transfer only", {}, transfer);
    checkRadial(failures, *grid, *network, "Three closed rings", {transfer, 2 * transfer, 3 * transfer}, 0);
    checkRadial(failures, *grid, *network, "Sheet return plus exchange", {0, 0, transfer}, -transfer, transfer);
    checkRadial(failures, *grid, *network, "One count after cancellation", {0, 0, transfer + 1}, transfer);
    auto neutral = *network;
    neutral.basalDensityKilogramsPerCubicMeter = neutral.densityKilogramsPerCubicMeter;
    checkRadial(failures, *grid, neutral, "Equal densities, pure sheet return", {}, -transfer, transfer);
    checkRejection(failures, *grid, *network);
    return failures;
}

} // namespace derivean::simulation::test
