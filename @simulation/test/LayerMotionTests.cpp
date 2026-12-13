#include "SimulationTestSupport.hpp"
#include "hydrostatics/fn/Hydrostatics.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-transport/fn/BuildMantleNetwork.hpp"
#include "mantle-transport/fn/SettleCirculation.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "surface-strain/fn/SurfaceStrain.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include "world-volume/fn/Quadrature.hpp"
#include "world-volume/fn/SectorVolume.hpp"

#include <algorithm>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using world::computeCrossProduct;
using world::computeDotProduct;
using world::computeVectorLength;
using world::scaleVector;
using world::subtractVectors;
using world::Vector3Double;

constexpr unsigned topLayer = planet::mantleLayers - 1;
constexpr auto& radii = planet::referenceRadiiMeters;

double relativeVolume(unsigned layer) {
    return world::sectorVolumeCubicMeters(1., radii[layer], radii[layer + 1]) /
           world::sectorVolumeCubicMeters(1., radii[topLayer], radii[topLayer + 1]);
}

// Independent wall flux in panel coordinates. Along the ray (fixed, along, 1),
// the arc element is sqrt(1 + fixed²) / |ray|² times the coordinate increment.
// Integrate both angle and radius by Gauss quadrature (NIST DLMF §3.5(v)).
double wallFlux(const world::WorldGrid& grid, const planet::MantleEdge& edge, unsigned layer,
                const auto& motionPerRadius) {
    const auto address = world::columnAddress(grid, grid.transitionIntervals + layer, edge.first);
    const auto bounds = world::metricBounds(grid, address.block, world::volumeBounds(address));
    const auto part = world::faceParts(grid, {}, address).at(edge.firstSide);
    const auto normal = world::normalizeVector(part.outwardAreaVectorSquareMeters);
    const unsigned axis = edge.firstSide / 2;
    const unsigned across = 1 - axis;
    const double fixed = edge.firstSide % 2 ? bounds.upper[axis] : bounds.lower[axis];
    double flux = 0.;
    world::integrateCoordinate(bounds.lower[across], bounds.upper[across], [&](double along, double weight) {
        const auto ray = world::orientVector(address.block, axis == 0 ? fixed : along, axis == 0 ? along : fixed, 1.);
        const auto direction = world::normalizeVector(ray);
        const double angle = weight * std::hypot(1., fixed) / world::computeVectorLengthSquared(ray);
        const double motion = computeDotProduct(motionPerRadius(direction), normal);
        world::integrateSegment(std::midpoint(radii[layer], radii[layer + 1]), (radii[layer + 1] - radii[layer]) / 2.,
                                [&](double radius, double thickness) {
                                    flux += motion * radius * (angle * radius * thickness);
                                });
    });
    return flux;
}

void checkFields(int& failures, const world::WorldGrid& grid, const planet::MantleNetwork& network, unsigned layer) {
    const auto radius = std::midpoint(radii[layer], radii[layer + 1]);
    std::vector<double> masses(network.edges.size());
    std::vector<planet::SurfaceStrain> output(grid.totalCellCount);
    const auto reconstruct = [&](const auto& motionPerRadius) {
        for (std::size_t index = 0; index < masses.size(); ++index) {
            masses[index] =
                network.densityKilogramsPerCubicMeter * wallFlux(grid, network.edges[index], layer, motionPerRadius);
        }
        if (!planet::reconstructLayerMotion(*network.strain, masses, relativeVolume(layer), radius, output)) {
            throw std::runtime_error("Rejected integrated layer flux");
        }
    };
    if (currentTest.verbose) {
        std::printf("Layer %u, radius %.17g m, volume ratio %.17g\n", layer, radius, relativeVolume(layer));
    }

    const Vector3Double angularVelocity{1.e-16, -3.e-16, 2.e-16};
    reconstruct([&](Vector3Double direction) {
        return computeCrossProduct(angularVelocity, direction);
    });
    double rotationError = 0., velocityError = 0., strainRate = 0.;
    bool level = true;
    for (unsigned cell = 0; cell < output.size(); ++cell) {
        const auto& result = output[cell];
        const auto velocity = computeCrossProduct(angularVelocity, scaleVector(grid.cellDirections[cell], radius));
        rotationError = std::max(
            {rotationError, computeVectorLength(subtractVectors(result.rotationRadians, angularVelocity)),
             std::abs(result.radialRotationRadians - computeDotProduct(angularVelocity, grid.cellDirections[cell]))});
        velocityError =
            std::max(velocityError, computeVectorLength(subtractVectors(result.tangentDisplacementMeters, velocity)));
        strainRate = std::max(
            {strainRate, std::abs(result.eastStrain), std::abs(result.northStrain), std::abs(result.eastNorthStrain)});
        level &= result.heightChangeMeters == 0. && computeVectorLength(result.heightChangeGradient) == 0.;
    }
    // Allow roundoff of both quadratures and angular differentiation on the seven-wide panels.
    requireSimulationNear(failures, "Common angular velocity and local spin across every panel", rotationError, 0.,
                          1.e-28, "rad/s");
    requireSimulationNear(failures, "Linear velocity at layer midpoint", velocityError, 0., 1.e-22, "m/s");
    requireSimulationNear(failures, "Rigid rotation including three-panel corners", strainRate, 0., 1.e-28, "1/s");
    requireSimulationCondition(failures, level, "Lateral motion has no uplift or height gradient");

    // One axis tangent to both cell centres makes the same symmetric tensor exact on both sides.
    const auto& seam = network.edges[network.edgeBySide.front()[0]];
    const auto axis =
        world::normalizeVector(computeCrossProduct(grid.cellDirections[seam.first], grid.cellDirections[seam.second]));
    constexpr double compression = -0.002;
    reconstruct([&](Vector3Double direction) {
        return scaleVector(world::projectOntoTangentPlane(axis, direction),
                           compression * computeDotProduct(axis, direction));
    });
    for (auto cell : {seam.first, seam.second}) {
        const auto& result = output[cell];
        const auto crossing = computeCrossProduct(result.up, axis);
        const auto motion = planet::surfaceRelativeDisplacementMeters(result, axis, 1.);
        requireSimulationNear(failures, "Seam compression along the common tangent", computeDotProduct(motion, axis),
                              compression, 1.e-15, "m");
        requireSimulationNear(failures, "Seam compression has no transverse motion",
                              computeDotProduct(motion, crossing), 0., 1.e-15, "m");
        requireSimulationNear(failures, "Pure compression has no spin or transport at either centre",
                              computeVectorLength(result.rotationRadians), 0., 1.e-15, "rad");
    }
}

void checkTransfers(int& failures, const world::WorldGrid& grid, const planet::MantleNetwork& network) {
    const auto columns = grid.totalCellCount;
    const auto edges = network.edges.size();
    const auto index = network.edgeBySide.front()[0];
    const auto& seam = network.edges[index];
    requireSimulationCondition(failures, seam.second >= grid.panelWidth * grid.panelWidth,
                               "Transfer crosses a panel seam");

    // Demand the full mass of a stock. Both lateral legs must then see half of their request.
    constexpr double stock = 1.e18;
    constexpr double seconds = 1.e12;
    const auto lower = topLayer - 1;
    const auto density = network.densityKilogramsPerCubicMeter;
    const std::vector<double> opening(columns * planet::mantleLayers, stock);
    planet::MantleWorkspace workspace;
    workspace.surfaceKilograms.resize(edges);
    workspace.rates.resize(edges * topLayer);
    workspace.rates[lower * edges + index] = stock / (density * seconds);
    const auto& geometry = *network.strain;
    std::vector<double> masses(edges);
    masses[index] = -density * workspace.rates[lower * edges + index];
    std::vector<planet::SurfaceStrain> requested(columns);
    const double contactRadius = radii[topLayer];
    if (!planet::reconstructLayerMotion(geometry, masses, relativeVolume(lower), contactRadius, requested)) {
        throw std::runtime_error("Rejected lower leg rate before limiting");
    }
    if (!planet::settleCirculation(network, opening, workspace.rates, seconds, workspace, nullptr)) {
        throw std::runtime_error("Rejected single circulation loop");
    }
    const auto& accepted = workspace.faceMassCounts;
    const std::vector<double> level(columns);
    std::vector<planet::SurfaceStrain> surface(columns), motion(columns);
    if (!planet::reconstructSurfaceStrain(geometry, accepted, level, level, surface)) {
        throw std::runtime_error("Rejected settled surface motion");
    }
    const auto reconstruct = [&](unsigned layer, double radius) {
        for (std::size_t edge = 0; edge < edges; ++edge) {
            masses[edge] = world::massKilograms({.mass = accepted[layer * edges + edge]});
        }
        if (!planet::reconstructLayerMotion(geometry, masses, relativeVolume(layer), radius, motion)) {
            throw std::runtime_error("Rejected settled layer motion");
        }
    };
    reconstruct(topLayer, grid.planetRadiusMeters);
    requireSimulationCondition(failures,
                               std::ranges::equal(std::as_bytes(std::span{motion}), std::as_bytes(std::span{surface})),
                               "Top layer matches every byte of the level surface reconstruction");
    reconstruct(lower, contactRadius);
    requireSimulationNear(failures, "Lower leg after limiting", masses[index], -stock / 2., 2.e-15 * stock, "kg");
    for (auto cell : {seam.first, seam.second}) {
        const auto& result = motion[cell];
        const auto expected = scaleVector(requested[cell].tangentDisplacementMeters, 0.5 * seconds);
        // Only binary64 rounding in the rate, settlement and the two linear reconstructions.
        requireSimulationNear(failures, "Limited displacement at the contact from requested velocity",
                              computeVectorLength(subtractVectors(result.tangentDisplacementMeters, expected)), 0.,
                              1.e-14 * computeVectorLength(expected), "m");
        const double flux =
            density * wallFlux(grid, seam, lower, [&](Vector3Double direction) {
                const auto tangent = world::projectOntoTangentPlane(direction, result.up);
                return world::addVectors(computeCrossProduct(result.rotationRadians, direction),
                                         planet::surfaceRelativeDisplacementMeters(
                                             result, world::normalizeVector(tangent), computeVectorLength(tangent)));
            });
        // The wall normal annihilates the radial projection of the tensor. Reintegrate from either side.
        requireSimulationNear(failures, "Recover accepted mass at the shared lower wall", flux, masses[index],
                              1.e-13 * stock, "kg");
    }
}

void checkInvalidInputs(int& failures, const planet::MantleNetwork& network) {
    const auto& geometry = *network.strain;
    std::vector<double> masses(network.edges.size());
    std::vector<planet::SurfaceStrain> motion(network.edgeBySide.size());
    requireSimulationCondition(failures, !planet::reconstructLayerMotion(geometry, {}, 1., 1., motion),
                               "Reject missing walls");
    requireSimulationCondition(failures, !planet::reconstructLayerMotion(geometry, masses, 1., 1., {}),
                               "Reject missing cells");
    for (const double invalid :
         {0., -1., std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        requireSimulationCondition(failures, !planet::reconstructLayerMotion(geometry, masses, invalid, 1., motion),
                                   "Reject invalid volume ratio");
        requireSimulationCondition(failures, !planet::reconstructLayerMotion(geometry, masses, 1., invalid, motion),
                                   "Reject invalid sampling radius");
    }
    masses.back() = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, !planet::reconstructLayerMotion(geometry, masses, 1., 1., motion),
                               "Reject a nonfinite wall mass");
}

} // namespace

int runLayerMotionTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(7, radii, planet::planetReferenceRadiusMeters);
    const auto inventory = planet::makeInitialInventory(grid, std::nullopt).value();
    const auto network = planet::buildMantleNetwork(*grid, planet::deriveHydrostaticProfile(inventory).value());
    if (!network || !network->strain) {
        throw std::runtime_error("Missing mantle layer geometry");
    }
    for (unsigned layer = 0; layer < planet::mantleLayers; ++layer) {
        checkFields(failures, *grid, *network, layer);
    }
    checkTransfers(failures, *grid, *network);
    checkInvalidInputs(failures, *network);
    return failures;
}

} // namespace derivean::simulation::test
