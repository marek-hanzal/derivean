#include "SimulationTestSupport.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "plate-contact/fn/PlateContact.hpp"
#include "world-body/fn/Motion.hpp"
#include "world-face/fn/FaceParts.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using planet::plateContactGeometry;
using planet::plateContactMotion;
using world::computeDotProduct;
using world::scaleVector;
using world::subtractVectors;
using world::Vector3Double;

double distance(Vector3Double first, Vector3Double second) {
    return world::computeVectorLength(subtractVectors(first, second));
}

void checkKnownContact(int& failures, const world::WorldGrid& grid) {
    // At width one, +X and +Y meet at (1,1,0) / sqrt(2). The two endpoints
    // are (1,1,+/-1) / sqrt(3), with dot product 1/3. Reference radius is 4 m.
    const auto contact = plateContactGeometry(grid, {0, 2, 1, 3}).value();
    const double diagonal = std::sqrt(0.5);
    // Allow binary64 normalization, angle evaluation and scaling by the 4 m radius.
    requireSimulationNear(failures, "+X to +Y midpoint", distance(contact.up, {diagonal, diagonal, 0.}), 0., 4.e-15,
                          "unit");
    requireSimulationNear(failures, "+X to +Y normal", distance(contact.normal, {-diagonal, diagonal, 0.}), 0., 4.e-15,
                          "unit");
    requireSimulationNear(failures, "+X to +Y strike", distance(contact.strike, {0., 0., 1.}), 0., 4.e-15, "unit");
    requireSimulationNear(failures, "4 m sphere shared arc", contact.lengthMeters, 4. * std::acos(1. / 3.), 2.e-14,
                          "m");
    requireSimulationNear(failures, "4 m sphere projected spacing", contact.separationMeters, 8. * diagonal, 2.e-14,
                          "m");

    // At 2 m radius the first side travels 1 m/s along the normal. The second
    // approaches at 2 m/s and slips in +Z at 2 sqrt(2) m/s.
    const auto motion = plateContactMotion(contact, {0., 0., 0.5}, {1., -1., -1.}, 2.);
    requireSimulationNear(failures, "Opposed rotations at 2 m", motion.separationMetersPerSecond, -3., 2.e-14, "m/s");
    requireSimulationNear(failures, "Positive Z slip at 2 m", motion.slidingMetersPerSecond, 4. * diagonal, 2.e-14,
                          "m/s");

    // Adding the small Y rotation does not change the rounded Z velocity of the second side.
    // Subtracting the angular velocities first still resolves its slip to binary64 precision.
    const auto residual = plateContactMotion(contact, {1.e-15, 0., 0.}, {1.e-15, 1.e-32, 0.}, 1.);
    requireSimulationNear(failures, "1e-32 rad/s perturbation on a shared 1e-15 rad/s rotation",
                          residual.slidingMetersPerSecond, -diagonal * 1.e-32, 4.e-47, "m/s");

    constexpr planet::PlateContactGeometry axes{{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.}, 1., 1.};
    for (double rate : {-1.e-32, 1.e-32}) {
        const auto tiny = plateContactMotion(axes, {}, {0., -rate, rate}, 1.);
        requireSimulationCondition(failures,
                                   tiny.separationMetersPerSecond == rate && tiny.slidingMetersPerSecond == rate,
                                   "Signed 1e-32 rad/s at 1 m survives both projections exactly");
    }
}

void checkAllSides(int& failures, unsigned width) {
    constexpr double radius = planet::planetReferenceRadiusMeters;
    const auto grid = world::buildWorldGrid(width, std::array{radius / 2., radius}, radius);
    if (!grid) {
        throw std::runtime_error("Cannot construct plate contact grid");
    }
    world::PartMotion first{}, second{};
    first.massKilograms = second.massKilograms = 1.;
    first.angularVelocityRadiansPerSecond = {1.e-15, -3.e-15, 2.e-15};
    second.angularVelocityRadiansPerSecond = {-2.e-15, 1.e-15, 3.e-15};

    unsigned edges{}, seams{};
    double frameError{}, lengthError{}, spacingError{}, velocityError{}, slipError{}, openingError{};
    for (unsigned cell = 0; cell < grid->totalCellCount; ++cell) {
        const auto address = world::columnAddress(*grid, grid->transitionIntervals, cell);
        const auto walls = world::faceParts(*grid, {}, address);
        for (unsigned side = 0; side < 4; ++side) {
            const auto& wall = walls.at(side);
            const auto& neighbor = wall.neighbor.value();
            const auto other = world::surfaceIndex(width, neighbor.block, neighbor.root[0], neighbor.root[1]);
            if (other < cell) {
                continue;
            }
            ++edges;
            seams += address.block != neighbor.block;
            const auto forward = plateContactGeometry(*grid, {cell, other, side, wall.neighborSide}).value();
            const auto backward = plateContactGeometry(*grid, {other, cell, wall.neighborSide, side}).value();
            const auto firstRotation = first.angularVelocityRadiansPerSecond;
            const auto secondRotation = second.angularVelocityRadiansPerSecond;
            const auto motion = plateContactMotion(forward, firstRotation, secondRotation, radius);
            const auto reverse = plateContactMotion(backward, secondRotation, firstRotation, radius);
            const auto common = plateContactMotion(forward, firstRotation, firstRotation, radius);
            if (common.separationMetersPerSecond != 0. || common.slidingMetersPerSecond != 0. ||
                distance(common.firstVelocityMetersPerSecond, common.secondVelocityMetersPerSecond) != 0. ||
                distance(forward.up, backward.up) != 0. ||
                distance(forward.normal, scaleVector(backward.normal, -1.)) != 0. ||
                distance(forward.strike, scaleVector(backward.strike, -1.)) != 0. ||
                forward.lengthMeters != backward.lengthMeters ||
                forward.separationMeters != backward.separationMeters ||
                distance(motion.firstVelocityMetersPerSecond, reverse.secondVelocityMetersPerSecond) != 0. ||
                distance(motion.secondVelocityMetersPerSecond, reverse.firstVelocityMetersPerSecond) != 0. ||
                motion.separationMetersPerSecond != reverse.separationMetersPerSecond ||
                motion.slidingMetersPerSecond != reverse.slidingMetersPerSecond) {
                std::fprintf(stderr, "Width %u, cell %u side %u, neighbor %u side %u\n", width, cell, side, other,
                             wall.neighborSide);
                throw std::runtime_error("Common rotation or reversed contact is inconsistent");
            }

            // Independent @world wall quadrature over [R/2, R] gives area = 3 R times arc length / 8.
            // Reconstruct both endpoints from the measured midpoint and the independently integrated angle.
            const auto normal = world::normalizeVector(wall.outwardAreaVectorSquareMeters);
            const double arc = 8. * wall.areaSquareMeters / (3. * radius);
            const auto chord = subtractVectors(grid->cellDirections[other], grid->cellDirections[cell]);
            lengthError = std::max(lengthError, std::abs(arc - forward.lengthMeters));
            spacingError =
                std::max(spacingError, std::abs(radius * computeDotProduct(chord, normal) - forward.separationMeters));
            frameError = std::max(frameError, distance(normal, forward.normal));
            for (double angle : {-arc / (2. * radius), arc / (2. * radius)}) {
                const auto endpoint = world::addVectors(scaleVector(forward.up, std::cos(angle)),
                                                        scaleVector(forward.strike, std::sin(angle)));
                const auto& corners = grid->cellPolygonCornerDirections[cell];
                const auto nearest = std::ranges::min_element(corners, {}, [&](auto corner) {
                    return distance(endpoint, corner);
                });
                frameError = std::max(frameError, distance(endpoint, *nearest));
            }

            // Compare against direct cross products at a common position, then project the velocity difference.
            const auto position = scaleVector(forward.up, radius);
            const auto left = world::velocityMetersPerSecond(first, position);
            const auto right = world::velocityMetersPerSecond(second, position);
            const auto difference = subtractVectors(right, left);
            const auto strike = world::computeCrossProduct(forward.up, normal);
            velocityError =
                std::max({velocityError, distance(left, motion.firstVelocityMetersPerSecond),
                          distance(right, motion.secondVelocityMetersPerSecond),
                          std::abs(computeDotProduct(difference, normal) - motion.separationMetersPerSecond),
                          std::abs(computeDotProduct(difference, strike) - motion.slidingMetersPerSecond)});
            const auto opening = plateContactMotion(forward, {}, scaleVector(strike, 1.e-15), radius);
            openingError = std::max({openingError, std::abs(opening.slidingMetersPerSecond),
                                     std::abs(opening.separationMetersPerSecond - 1.e-15 * radius)});
            const auto slip = plateContactMotion(forward, {}, scaleVector(normal, 1.e-15), radius);
            slipError = std::max({slipError, std::abs(slip.separationMetersPerSecond),
                                  std::abs(slip.slidingMetersPerSecond + 1.e-15 * radius)});
        }
    }
    if (currentTest.verbose) {
        std::printf("Panel width %u, %u edges including %u seams\n", width, edges, seams);
    }
    requireSimulationCondition(failures, edges == 2 * grid->totalCellCount && seams == 12 * width,
                               "Common rotation and reversal on every interior edge and all twelve panel joins");
    // Allow quadrature and binary64 projection roundoff at 6371 km and speeds up to 5e-8 m/s.
    requireSimulationNear(failures, "Maximum normal and endpoint error", frameError, 0., 1.e-14, "unit");
    requireSimulationNear(failures, "Maximum arc length error", lengthError, 0., 1.e-7, "m");
    requireSimulationNear(failures, "Maximum wall-normal spacing error", spacingError, 0., 1.e-7, "m");
    requireSimulationNear(failures, "Maximum point velocity and decomposition error", velocityError, 0., 5.e-22, "m/s");
    requireSimulationNear(failures, "Pure opening, maximum separation and slip error", openingError, 0., 1.e-22, "m/s");
    requireSimulationNear(failures, "Pure slip, maximum opening and strike error", slipError, 0., 1.e-22, "m/s");
}

void checkRejections(int& failures, world::WorldGrid grid) {
    constexpr planet::MantleEdge edge{0, 2, 1, 3};
    auto geometry = plateContactGeometry(grid, edge).value();
    requireSimulationCondition(failures,
                               !plateContactGeometry(grid, {0, 6, 1, 3}) && !plateContactGeometry(grid, {0, 0, 1, 1}) &&
                                   !plateContactGeometry(grid, {0, 2, 4, 3}) &&
                                   !plateContactGeometry(grid, {0, 2, 1, 4}),
                               "Refuse unknown cells, self contacts and radial faces");
    requireSimulationCondition(failures,
                               !plateContactGeometry(grid, {0, 1, 1, 3}) && !plateContactGeometry(grid, {0, 2, 1, 2}),
                               "Refuse opposite panels and a wrong reciprocal side");
    const auto center = grid.cellDirections[edge.second];
    grid.cellDirections[edge.second] = grid.cellDirections[edge.first];
    requireSimulationCondition(failures, !plateContactGeometry(grid, edge),
                               "Refuse centers on the same side of the wall");
    grid.cellDirections[edge.second] = center;
    grid.cellPolygonCornerDirections[0][1] = grid.cellDirections[0];
    requireSimulationCondition(failures, !plateContactGeometry(grid, edge), "Refuse mismatched arc endpoints");
    grid.cellPolygonCornerDirections.clear();
    requireSimulationCondition(failures, !plateContactGeometry(grid, edge), "Refuse missing polygons");

    const auto rejects = [&](Vector3Double rotation, double radius) {
        try {
            (void)plateContactMotion(geometry, {}, rotation, radius);
        } catch (const std::invalid_argument&) {
            return true;
        }
        return false;
    };
    requireSimulationCondition(
        failures, rejects({}, 0.) && rejects({}, -1.) && rejects({}, INFINITY) && rejects({NAN, 0., 0.}, 4.),
        "Refuse invalid radii and nonfinite angular velocities");
    bool overflow{};
    try {
        (void)plateContactMotion(geometry, {0., 0., std::numeric_limits<double>::max()}, {}, 4.);
    } catch (const std::overflow_error&) {
        overflow = true;
    }
    requireSimulationCondition(failures, overflow, "Refuse overflowing contact velocity");
    geometry.strike = scaleVector(geometry.strike, -1.);
    requireSimulationCondition(failures, rejects({}, 4.), "Refuse reversed strike in a right-handed frame");
}

} // namespace

int runPlateContactTests() {
    int failures{};
    const auto grid = world::buildWorldGrid(1, std::array{2., 4.}, 4.);
    if (!grid) {
        throw std::runtime_error("Cannot construct single-cell panels");
    }
    checkKnownContact(failures, *grid);
    checkRejections(failures, *grid);
    for (unsigned width : {1u, 2u, 7u}) {
        checkAllSides(failures, width);
    }
    return failures;
}

} // namespace derivean::simulation::test
