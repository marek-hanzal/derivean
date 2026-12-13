#include "SimulationTestSupport.hpp"
#include "world-face/fn/Connectivity.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-interface-sector/fn/InterfaceSector.hpp"
#include "world-volume/fn/Quadrature.hpp"

#include <numbers>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

using world::interfaceDirection;
using world::interfacePosition;
using world::interfaceSector;
using world::Vector3Double;
using world::WorldGrid;

constexpr double radius = 4.;

std::shared_ptr<const WorldGrid> testGrid(unsigned width) {
    auto grid = world::buildWorldGrid(width, std::array{radius / 2., radius, 2. * radius}, radius);
    if (!grid) {
        throw std::runtime_error("Cannot build interface sector grid");
    }
    return grid;
}

// On the full +X panel the high first-tangent triangle has -u <= v <= u.
// Integrate the Jacobian (1+u²+v²)^(-3/2) analytically in v, then use
// six-point Gauss-Legendre in u (NIST DLMF §3.5(v), docs/credits.md).
double referenceArea(double cut, unsigned segments) {
    const double halfStep = (1. - cut) / (2. * segments);
    double angle{};
    for (unsigned segment = 0; segment < segments; ++segment) {
        world::integrateSegment(cut + (2 * segment + 1) * halfStep, halfStep, [&](double coordinate, double weight) {
            const double square = coordinate * coordinate;
            angle += weight * 2. * coordinate / ((1. + square) * std::sqrt(1. + 2. * square));
        });
    }
    return angle * radius * radius;
}

void checkQuadrature(int& failures, const WorldGrid& grid) {
    // All 24 sectors are congruent for width one. The two edge endpoints have dot product 1/3.
    const double exact = std::numbers::pi * radius * radius / 6.;
    const double coarse = std::abs(referenceArea(0., 1) - exact);
    const double refined = std::abs(referenceArea(0., 4) - exact);
    const double resolved = std::abs(referenceArea(0., 8) - exact);
    if (currentTest.verbose) {
        std::printf("Integrated area errors for 1, 4 and 8 segments: %.9g %.9g %.9g m²\n", coarse, refined, resolved);
    }
    requireSimulationCondition(failures, refined < coarse && resolved < refined, "Integral converges to 4 pi R² / 24");
    // Reserve 32 binary64 epsilons for summing the quadrature terms and normalizing the three rays.
    requireSimulationNear(failures, "Width 1, 8 segments", resolved, 0.,
                          32. * std::numeric_limits<double>::epsilon() * exact, "m²");
    const auto sector = interfaceSector(grid, 0, 1).value();
    requireSimulationNear(failures, "Width 1 at reference radius 4 m", sector.areaSquareMeters, exact, 5.e-14, "m²");
    requireSimulationNear(failures, "Width 1, high first tangent", sector.edgeLengthMeters, radius * std::acos(1. / 3.),
                          2.e-14, "m");

    double previous{};
    double maximumError{};
    double maximumRefinement{};
    for (unsigned step = 1; step < 128; ++step) {
        const double cut = 1. - step / 128.;
        const auto position = interfacePosition(grid, 0, {1., cut, 0.75 * cut}).value();
        if (position.side != 1 || !(position.coveredAreaSquareMeters > previous) ||
            position.coveredAreaSquareMeters !=
                interfacePosition(grid, 0, {1., cut, -cut}).value().coveredAreaSquareMeters) {
            throw std::runtime_error("High first-tangent coverage must increase and stay constant along the cut");
        }
        previous = position.coveredAreaSquareMeters;
        const double reference = referenceArea(cut, 8);
        maximumError = std::max(maximumError, std::abs(previous - reference));
        maximumRefinement = std::max(maximumRefinement, std::abs(reference - referenceArea(cut, 16)));
    }
    // Same rounding budget, including the independent 16-segment refinement.
    requireSimulationNear(failures, "127 interior cuts, 8 vs 16 segments", maximumRefinement, 0., 6.e-14, "m²");
    requireSimulationNear(failures, "127 interior cuts, trapezoids vs integral", maximumError, 0., 6.e-14, "m²");
}

void checkOffsetCell(int& failures, const WorldGrid& grid) {
    // The width-two upper-right cell is [0,1]². At the base u = b, the
    // integral over v of the Jacobian is 1 / ((1+b²) sqrt(2+b²)).
    const auto cell = world::surfaceIndex(2, 0, 1, 1);
    // Off-centre cut. For 0 <= u <= 1/4 integrate the Jacobian over u <= v <= 1-u.
    double reference{};
    for (unsigned segment = 0; segment < 4; ++segment) {
        world::integrateSegment((2 * segment + 1) / 32., 1. / 32., [&](double across, double weight) {
            const double factor = 1. + across * across;
            const auto primitive = [&](double along) {
                return along / (factor * std::sqrt(factor + along * along));
            };
            reference += weight * (primitive(1. - across) - primitive(across));
        });
    }
    const auto asymmetric = interfacePosition(grid, cell, {1., 0.25, 0.7}).value();
    requireSimulationNear(failures, "Width 2, upper-right cell, cut 1/4", asymmetric.coveredAreaSquareMeters,
                          reference * radius * radius, 6.e-14, "m²");
    for (unsigned side : {0u, 1u}) {
        const double distance = side == 0 ? 0x1p-56 : 0x1p-44;
        const double cut = side == 0 ? distance : 1. - distance;
        const double derivative = radius * radius / ((1. + side) * std::sqrt(2. + side));
        const auto position = interfacePosition(grid, cell, {1., cut, 0.5}).value();
        // Width shrinks by 2 times distance and |d log(J)/du| <= 1.5. Include operation roundoff.
        const double tolerance = (6. * distance + 16. * std::numeric_limits<double>::epsilon()) * derivative;
        requireSimulationNear(failures, side == 0 ? "2^-56 from zero" : "2^-44 from one",
                              position.coveredAreaSquareMeters / distance, derivative, tolerance, "m² per tangent");
        requireSimulationCondition(failures, position.side == side, "Thin strip belongs to its entry side");
        const auto ray = interfaceDirection(grid, cell, side, position.coveredAreaSquareMeters).value();
        requireSimulationNear(failures, "Thin cut along the sector midline", ray.coordinateY / ray.coordinateX, cut,
                              4. * std::numeric_limits<double>::epsilon() * cut, "tangent");
    }
}

void checkGrid(int& failures, const WorldGrid& grid) {
    const unsigned width = grid.panelWidth;
    double closure{}, inverseError{};
    unsigned seams{};
    for (unsigned cell = 0; cell < grid.totalCellCount; ++cell) {
        const auto address = world::columnAddress(grid, grid.transitionIntervals, cell);
        const auto bounds = world::metricBounds(grid, address.block, world::volumeBounds(address));
        const auto center = world::orientVector(address.block, (bounds.lower[0] + bounds.upper[0]) / 2.,
                                                (bounds.lower[1] + bounds.upper[1]) / 2., 1.);
        const auto full = interfacePosition(grid, cell, world::normalizeVector(center)).value();
        if (full.side != 0 || full.coveredAreaSquareMeters != interfaceSector(grid, cell, 0).value().areaSquareMeters) {
            throw std::runtime_error("Side zero must own the full tangent rectangle centre");
        }
        double sum{};
        for (unsigned side = 0; side < 4; ++side) {
            const auto sector = interfaceSector(grid, cell, side).value();
            sum += sector.areaSquareMeters;
            const auto across = world::acrossFace(grid, world::faceRegion(address, side)).value();
            const auto neighbor = world::touchingRoot(across);
            const auto other = world::surfaceIndex(width, neighbor.block, neighbor.root[0], neighbor.root[1]);
            seams += address.block != neighbor.block;
            const auto edge = interfaceDirection(grid, cell, side, 0.).value();
            const auto start = interfacePosition(grid, cell, edge).value();
            if (start.side != side || start.coveredAreaSquareMeters != 0. ||
                edge != interfaceDirection(grid, other, across.side, 0.).value() ||
                sector.edgeLengthMeters != interfaceSector(grid, other, across.side).value().edgeLengthMeters ||
                interfaceDirection(grid, cell, side, sector.areaSquareMeters).value() !=
                    world::normalizeVector(center)) {
                std::fprintf(stderr, "Width %u cell %u side %u neighbor %u side %u\n", width, cell, side, other,
                             across.side);
                throw std::runtime_error("Inconsistent closed edge, length or common apex");
            }
            const auto corner = grid.cellPolygonCornerDirections[cell][side];
            const unsigned owner = side == 0 || side == 3 ? 0 : 1;
            const auto boundary = interfacePosition(grid, cell, corner).value();
            const auto diagonal = world::addVectors(
                world::scaleVector(corner, 1. / world::projectAxis(corner, world::frameAxes(address.block)[2])),
                center);
            if (boundary.side != owner || boundary.coveredAreaSquareMeters != 0. ||
                interfacePosition(grid, cell, world::normalizeVector(diagonal)).value().side != owner) {
                throw std::runtime_error("Lowest side index must own each diagonal and corner");
            }
            for (double fraction : {1.e-9, 0.25, 0.9, std::nextafter(1., 0.)}) {
                const auto ray = interfaceDirection(grid, cell, side, sector.areaSquareMeters * fraction).value();
                const auto position = interfacePosition(grid, cell, ray).value();
                if (position.side != side ||
                    std::abs(world::computeVectorLength(ray) - 1.) > world::projectionRoundoff) {
                    throw std::runtime_error("Interior inverse must be a unit ray in the requested sector");
                }
                inverseError = std::max(
                    inverseError, std::abs(position.coveredAreaSquareMeters / sector.areaSquareMeters - fraction));
            }
        }
        closure = std::max(closure, std::abs(sum / grid.cellAreasSquareMeters[cell] - 1.));
    }
    char inputs[96];
    std::snprintf(inputs, sizeof(inputs), "Width %u, %u directed panel joins", width, seams);
    requireSimulationCondition(failures, seams == 24 * width, inputs);
    // Area closure includes two triangulations. Inversion also projects a unit ray over a shrinking tangent span.
    requireSimulationNear(failures, inputs, closure, 0., 4. * world::projectionRoundoff * width, "cell fraction");
    requireSimulationNear(failures, inputs, inverseError, 0., 4. * world::projectionRoundoff * width,
                          "sector fraction");
}

void checkAdjacentCuts(int& failures, const WorldGrid& grid) {
    // At width 7, exercise both sides of the change in triangulation, including adjacent binary64 cuts.
    double maximumDrop{};
    const unsigned width = grid.panelWidth;
    for (unsigned cell = 0; cell < width * width; ++cell) {
        const auto bounds = world::metricBounds(grid, 0, world::volumeBounds(world::columnAddress(grid, 0, cell)));
        const double middle = (bounds.lower[1] + bounds.upper[1]) * 0.5;
        const double apex = (bounds.lower[0] + bounds.upper[0]) * 0.5;
        const auto area = [&](double cut) {
            return interfacePosition(grid, cell, {1., cut, middle}).value().coveredAreaSquareMeters;
        };
        for (double edge : {bounds.lower[0], bounds.upper[0]}) {
            for (double fraction : {0.001, 0.25, 0.49, 0.5, 0.51, 0.6, 0.91}) {
                const double cut = std::lerp(edge, apex, fraction);
                const double current = area(cut);
                maximumDrop = std::max({maximumDrop, area(std::nextafter(cut, edge)) - current,
                                        current - area(std::nextafter(cut, apex))});
            }
        }
    }
    if (maximumDrop != 0.) {
        std::fprintf(stderr, "Width 7 maximum decrease %.17g m², expected exactly zero\n", maximumDrop);
    }
    requireSimulationCondition(failures, maximumDrop == 0., "Adjacent cuts never decrease coverage");
}

void checkRejections(int& failures, WorldGrid grid) {
    const double area = interfaceSector(grid, 0, 0).value().areaSquareMeters;
    requireSimulationCondition(failures,
                               !interfaceSector(grid, grid.totalCellCount, 0) && !interfaceSector(grid, 0, 4) &&
                                   !interfaceDirection(grid, 0, 4, 0.) &&
                                   !interfaceDirection(grid, grid.totalCellCount, 0, 0.) &&
                                   !interfacePosition(grid, grid.totalCellCount, {1., 0., 0.}),
                               "Reject invalid cell and radial sides");
    for (double invalid : {-1., std::nextafter(area, 2. * area), std::numeric_limits<double>::infinity(),
                           std::numeric_limits<double>::quiet_NaN()}) {
        requireSimulationCondition(failures, !interfaceDirection(grid, 0, 0, invalid),
                                   "Reject out-of-range covered area");
    }
    for (auto direction : std::array<Vector3Double, 6>{
             {{}, {-1., 0., 0.}, {1., 0.5, 0.}, {1., -1.01, 0.}, {INFINITY, 0., 0.}, {1., NAN, 0.}}}) {
        requireSimulationCondition(failures, !interfacePosition(grid, 0, direction), "Reject invalid or foreign ray");
    }
    grid.planetRadiusMeters = 0.;
    requireSimulationCondition(failures, !interfaceSector(grid, 0, 0), "Reject zero reference radius");
    grid.planetRadiusMeters = radius;
    grid.panelWidth = 0;
    requireSimulationCondition(failures,
                               !interfacePosition(grid, 0, {1., 0., 0.}) && !interfaceDirection(grid, 0, 0, 0.),
                               "Reject malformed grid before projection");
}

} // namespace

int runInterfaceSectorTests() {
    int failures{};
    const auto single = testGrid(1);
    const auto split = testGrid(2);
    checkQuadrature(failures, *single);
    checkOffsetCell(failures, *split);
    checkGrid(failures, *single);
    checkGrid(failures, *split);
    const auto fine = testGrid(7);
    checkGrid(failures, *fine);
    checkAdjacentCuts(failures, *fine);
    checkRejections(failures, *split);
    return failures;
}

} // namespace derivean::simulation::test
