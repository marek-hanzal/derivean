// 258 lines. Checks the same surface strain reconstruction from analytic and admitted face transfers.
#include "SimulationTestSupport.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "mantle-transport/fn/TransportMantle.hpp"
#include "planet-material/fn/BuildPlanetMaterials.hpp"
#include "planet-material/fn/InitialInventory.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "surface-strain/fn/SurfaceStrain.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-volume/fn/Quadrature.hpp"

#include <algorithm>
#include <numbers>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using world::addVectors;
using world::computeCrossProduct;
using world::computeDotProduct;
using world::computeVectorLength;
using world::scaleVector;
using world::subtractVectors;
using world::Vector3Double;

constexpr double radius = planet::planetReferenceRadiusMeters;
constexpr unsigned surfaceLayer = planet::mantleLayers - 1;

// Independent @world normal and Gauss integration (NIST DLMF §3.5(v)) over a radial
// wall. Along the normalized chord the angular Jacobian is |a cross b|
// divided by the squared chord point radius. No analytic arc moment.
double integrateWall(const world::WorldGrid& grid, const planet::MantleNetwork& network, std::size_t edgeIndex,
                     const auto& displacementPerRadius) {
    const auto& edge = network.edges[edgeIndex];
    const auto address = world::columnAddress(grid, grid.transitionIntervals + surfaceLayer, edge.first);
    const auto wall = world::faceParts(grid, {}, address).at(edge.firstSide);
    const auto normal = world::normalizeVector(wall.outwardAreaVectorSquareMeters);
    std::vector<Vector3Double> endpoints;
    for (const auto& corner : grid.cellPolygonCornerDirections[edge.first]) {
        if (std::abs(computeDotProduct(normal, corner)) < world::projectionRoundoff) {
            endpoints.push_back(corner);
        }
    }
    const auto first = endpoints.at(0);
    const auto second = endpoints.at(1);
    const double sine = computeVectorLength(computeCrossProduct(first, second));
    double integral = 0.;
    world::integrateCoordinate(0., 1., [&](double fraction, double weight) {
        const auto point = addVectors(scaleVector(first, 1. - fraction), scaleVector(second, fraction));
        const auto direction = world::normalizeVector(point);
        const double normalMotion = computeDotProduct(displacementPerRadius(direction), normal);
        const double angularWeight = weight * sine / world::computeVectorLengthSquared(point);
        const double halfThickness = 0.5 * (radius - grid.sphericalRadiiMeters[surfaceLayer]);
        world::integrateSegment(radius - halfThickness, halfThickness, [&](double distance, double thickness) {
            integral += distance * normalMotion * distance * angularWeight * thickness;
        });
    });
    return integral * network.densityKilogramsPerCubicMeter;
}

void checkFields(int& failures, const world::WorldGrid& grid, const planet::MantleNetwork& network,
                 const planet::SurfaceStrainGeometry& geometry) {
    std::vector<world::QuantityCount> counts(network.faces.size());
    std::vector<planet::SurfaceStrain> output(grid.totalCellCount);
    std::vector<double> opening(grid.totalCellCount), closing(grid.totalCellCount);
    const auto reconstruct = [&](const auto& field) {
        for (std::size_t edge = 0; edge < network.edges.size(); ++edge) {
            const double mass = integrateWall(grid, network, edge, field);
            if (!world::quantizeMass(mass, counts[surfaceLayer * network.edges.size() + edge])) {
                throw std::runtime_error("Wall integral outside mass range");
            }
        }
        if (!planet::reconstructSurfaceStrain(geometry, counts, opening, closing, output)) {
            throw std::runtime_error("Manufactured displacement field rejected");
        }
    };

    opening[0] = 100.;
    closing = opening;
    const Vector3Double rotation{0.001, -0.003, 0.002};
    reconstruct([&](Vector3Double direction) {
        return computeCrossProduct(rotation, direction);
    });
    double rotationError = 0., displacementError = 0., strainError = 0.;
    for (unsigned cell = 0; cell < output.size(); ++cell) {
        const auto& result = output[cell];
        const auto expected = scaleVector(computeCrossProduct(rotation, grid.cellDirections[cell]), radius);
        rotationError = std::max(rotationError, computeVectorLength(subtractVectors(result.rotationRadians, rotation)));
        displacementError = std::max(displacementError,
                                     computeVectorLength(subtractVectors(result.tangentDisplacementMeters, expected)));
        strainError = std::max({strainError, std::abs(result.eastStrain), std::abs(result.northStrain),
                                std::abs(result.eastNorthStrain), computeVectorLength(result.heightChangeGradient)});
    }
    // Binary64 quadrature accumulation and angular differentiation over one cell.
    requireSimulationNear(failures, "Rigid rotation, all cells including seams and poles", rotationError, 0., 1.e-14,
                          "rad");
    requireSimulationNear(failures, "Rigid rotation of a 6371 km sphere", displacementError, 0., 1.e-8, "m");
    requireSimulationNear(failures, "Rigid rotation and stationary 100 m step", strainError, 0., 1.e-14, "m/m");

    const auto& corner = output.front();
    const auto normal = world::normalizeVector(addVectors(corner.east, scaleVector(corner.north, 2.)));
    const auto strike = computeCrossProduct(corner.up, normal);
    const auto relative = [&] {
        return planet::surfaceRelativeDisplacementMeters(corner, normal, 20.);
    };
    for (const auto stretch : {-0.001, 0.001}) {
        reconstruct([&](Vector3Double direction) {
            return scaleVector(world::projectOntoTangentPlane(normal, direction),
                               stretch * computeDotProduct(normal, direction));
        });
        requireSimulationNear(failures, "Signed 0.1% extension along oblique normal at a three-panel corner",
                              computeDotProduct(relative(), normal), 20. * stretch, 1.e-13, "m");
        requireSimulationNear(failures, "Uniaxial extension has no strike slip", computeDotProduct(relative(), strike),
                              0., 1.e-13, "m");

        // Away from the corner the fixed axis is no longer tangent.
        // Differentiating (axis dot up) times the projected axis gives
        // its tangent outer product minus (axis dot up) squared times identity.
        double maximum = 0., squares = 0.;
        for (const auto& result : output) {
            const double tangent = computeDotProduct(normal, result.east);
            const double vertical = computeDotProduct(normal, result.up);
            const double error = result.eastStrain / stretch - (tangent * tangent - vertical * vertical);
            maximum = std::max(maximum, std::abs(error));
            squares += error * error;
        }
        // One-sided seam errors can be first order, interior errors second order.
        const double spacing = std::numbers::pi / (2. * grid.panelWidth);
        requireSimulationNear(failures, "Tilted field across all seams, maximum error", maximum, 0., spacing,
                              "of amplitude");
        requireSimulationNear(failures, "Tilted field, root mean square error", std::sqrt(squares / output.size()), 0.,
                              spacing * spacing, "of amplitude");
    }
    reconstruct([&](Vector3Double direction) {
        return scaleVector(world::projectOntoTangentPlane(strike, direction),
                           0.004 * computeDotProduct(normal, direction));
    });
    requireSimulationNear(failures, "Simple shear 0.004, rotation removed", computeDotProduct(relative(), strike), 0.04,
                          1.e-13, "m");
    requireSimulationNear(failures, "Simple shear does not open the contact", computeDotProduct(relative(), normal), 0.,
                          1.e-13, "m");
    requireSimulationNear(failures, "Simple shear, half curl", corner.radialRotationRadians, 0.002, 1.e-14, "rad");

    for (unsigned cell = 0; cell < grid.totalCellCount; ++cell) {
        closing[cell] = opening[cell] + 8. + 0.0001 * radius * computeDotProduct(normal, grid.cellDirections[cell]);
    }
    reconstruct([](Vector3Double) {
        return Vector3Double{};
    });
    requireSimulationNear(failures, "8 m dilation of a 6371 km shell", computeDotProduct(relative(), normal),
                          160. / radius, 1.e-16, "m");
    requireSimulationNear(failures, "Differential uplift at 1 in 10000 over 20 m",
                          computeDotProduct(relative(), corner.up), 0.002, 1.e-15, "m");
    requireSimulationCondition(failures, !planet::reconstructSurfaceStrain(geometry, {}, opening, closing, output),
                               "Refuse missing accepted faces");
    closing.front() = NAN;
    requireSimulationCondition(failures, !planet::reconstructSurfaceStrain(geometry, counts, opening, closing, output),
                               "Refuse a nonfinite height change");
}

void checkTransport(int& failures, const planet::PlanetState& state, const planet::SurfaceStrainGeometry& geometry) {
    const auto& grid = *state.grid;
    const auto& network = *state.materials->network;
    const auto edgeIndex = network.edgeBySide.front()[0];
    const auto& edge = network.edges[edgeIndex];
    const auto width = grid.totalCellCount;
    const auto edges = network.edges.size();
    planet::SilicateColumnState columns;
    if (!planet::readSilicateColumns(state, columns)) {
        throw std::runtime_error("Missing surface stocks");
    }
    planet::MantleWorkspace workspace;
    planet::MantleFlow flow;
    const auto density = network.densityKilogramsPerCubicMeter;
    workspace.responses.assign(columns.massCounts.size(), {density, 0., 1.e10});
    workspace.responses[surfaceLayer * width + edge.first].buoyancyMetersPerSecondSquared = 0.01;
    workspace.rates.resize(surfaceLayer * edges);
    // Request a full opening stock in one interval. Limiting and surface
    // adjustment both change the accepted transfer. Positive buoyancy
    // draws material toward the first column, opposing the loop.
    const double seconds = 1.e6;
    const double openingMass = columns.massKilograms[surfaceLayer * width + edge.first];
    workspace.rates[(surfaceLayer - 1) * edges + edgeIndex] = openingMass / (density * seconds);
    std::vector<planet::SurfaceStrain> output(width);
    workspace.upperResistancePascalsPerVolumeRate.assign(edges, 1.);
    workspace.faults.state.markers.resize(width);
    for (std::size_t index = surfaceLayer * width; index < columns.massCounts.size(); ++index) {
        workspace.faults.openingSpecificEnergy.push_back(
            world::specificEnergyJoulesPerKilogram(columns.energyCounts[index], columns.massCounts[index]));
    }
    if (!planet::transportMantle(columns, *state.materials, workspace.responses, workspace.rates,
                                 workspace.upperResistancePascalsPerVolumeRate, seconds, workspace, &flow) ||
        !planet::applyMantleTransport(columns, *state.materials, workspace, &flow) ||
        !planet::reconstructSurfaceStrain(geometry, workspace.faceMassCounts, flow.openingHeightsMeters,
                                          columns.heightMeters, output)) {
        throw std::runtime_error("Rejected settled circulation with free-surface motion");
    }
    const auto accepted = flow.transfers.at(surfaceLayer * edges + edgeIndex);
    const double kilograms = world::massKilograms(accepted);
    if (currentTest.verbose) {
        std::printf("Seam %u to %u, opening %.17g kg, accepted %.17g kg including %.17g kg free\n", edge.first,
                    edge.second, openingMass, kilograms,
                    world::massKilograms({.mass = flow.surfaceTransfers[edgeIndex]}));
    }
    requireSimulationCondition(failures,
                               edge.second >= grid.panelWidth * grid.panelWidth &&
                                   flow.surfaceTransfers[edgeIndex] < 0 && accepted.mass > 0 &&
                                   kilograms < openingMass && output[edge.first].heightChangeMeters > 0. &&
                                   output[edge.second].heightChangeMeters < 0.,
                               "Limited circulation and free-surface adjustment cross the same panel seam");
    for (const auto cell : {edge.first, edge.second}) {
        const auto& local = output[cell];
        const double measured = integrateWall(grid, network, edgeIndex, [&](Vector3Double direction) {
            const auto tangent = world::projectOntoTangentPlane(direction, local.up);
            const auto relative = planet::surfaceRelativeDisplacementMeters(local, world::normalizeVector(tangent),
                                                                            computeVectorLength(tangent));
            const auto deformation = subtractVectors(world::projectOntoTangentPlane(relative, local.up),
                                                     scaleVector(tangent, local.heightChangeMeters / radius));
            return addVectors(computeCrossProduct(local.rotationRadians, direction), deformation);
        });
        requireSimulationNear(failures, "Reintegrate accepted movement from either side without a second transport",
                              measured, kilograms, 1.e-12 * kilograms, "kg");
    }
}

} // namespace

int runSurfaceStrainTests() {
    int failures{};
    planet::PlanetState state;
    state.grid = world::buildWorldGrid(9, planet::referenceRadiiMeters, radius);
    auto inventory = planet::makeInitialInventory(state.grid, std::nullopt).value();
    const auto profile = planet::deriveHydrostaticProfile(inventory);
    state.materials = planet::buildPlanetMaterials(std::move(inventory), profile);
    if (!state.materials) {
        throw std::runtime_error("Missing mantle network");
    }
    const auto& network = *state.materials->network;
    const auto geometry = planet::prepareSurfaceStrain(*state.grid, network);
    if (!geometry) {
        throw std::runtime_error("Surface wall preparation failed");
    }
    checkFields(failures, *state.grid, network, *geometry);
    checkTransport(failures, state, *geometry);
    auto broken = network;
    ++broken.faces[surfaceLayer * network.edges.size()].first;
    requireSimulationCondition(failures, !planet::prepareSurfaceStrain(*state.grid, broken),
                               "Refuse a top face with the wrong first stock");
    auto separated = *state.grid;
    separated.cellPolygonCornerDirections[0][0] = separated.cellDirections[0];
    requireSimulationCondition(failures, !planet::prepareSurfaceStrain(separated, network), "Reject a split seam");
    return failures;
}

} // namespace derivean::simulation::test
