#include "SimulationTestSupport.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-terrain-base/fn/TerrainBase.hpp"

#include <limits>
#include <stdexcept>

namespace derivean::simulation::test {
namespace {

constexpr double radiusMeters = 128.;
constexpr std::array radiiMeters{64., radiusMeters, 256.};

// Integral of r² dr / R². Integer fixture radii give exact cubes before division.
double shellThickness(double height) {
    const double outer = radiusMeters + height;
    return (outer * outer * outer - radiusMeters * radiusMeters * radiusMeters) / (3. * radiusMeters * radiusMeters);
}

// NIST DLMF §3.5(v), Table 3.5.2. Integrate in the tangent plane with ten nodes per
// subinterval, independently of the angular coordinates and six-node production weights.
void integrateTangent(double lower, double upper, unsigned segments, const auto& sample) {
    constexpr std::array nodes{.14887433898163121, .43339539412924719, .67940956829902441, .86506336668898451,
                               .97390652851717172};
    constexpr std::array weights{.29552422471475287, .26926671930999636, .21908636251598204, .14945134915058059,
                                 .06667134430868814};
    const double half = (upper - lower) / (2. * segments);
    for (unsigned segment = 0; segment < segments; ++segment) {
        const double center = lower + (2. * segment + 1.) * half;
        for (unsigned node = 0; node < nodes.size(); ++node) {
            sample(center - half * nodes[node], half * weights[node]);
            sample(center + half * nodes[node], half * weights[node]);
        }
    }
}

double meanThickness(const world::WorldGrid& grid, const world::TerrainBase& base, std::uint32_t cell,
                     unsigned segments) {
    const auto width = grid.panelWidth;
    const auto panel = cell / (width * width);
    const auto column = cell % width;
    const auto row = cell / width % width;
    double integral = 0.;
    const auto integrate = [&](unsigned start, const auto& sample) {
        integrateTangent(world::tangentCoordinate(start, width), world::tangentCoordinate(start + 1, width), segments,
                         sample);
    };
    integrate(column, [&](double across, double horizontalWeight) {
        integrate(row, [&](double up, double verticalWeight) {
            const auto ray = world::orientVector(panel, across, up, 1.);
            const double length = world::computeVectorLength(ray);
            std::uint32_t owner{};
            const double value = world::terrainBaseThicknessMeters(base, world::normalizeVector(ray), owner);
            if (owner != cell || !(value >= shellThickness(base.minimumHeightMeters) &&
                                   value <= shellThickness(base.maximumHeightMeters))) {
                throw std::runtime_error("Interior terrain sample has the wrong owner or escaped the radial bounds");
            }
            integral += value * horizontalWeight * verticalWeight / (length * length * length);
        });
    });
    return integral * radiusMeters * radiusMeters / grid.cellAreasSquareMeters[cell];
}

void checkJoins(int& failures, const world::WorldGrid& grid, const world::TerrainBase& base) {
    double largestGap = 0.;
    bool ownersAgree = true;
    for (std::uint32_t cell = 0; cell < grid.totalCellCount; ++cell) {
        const auto& corners = grid.cellPolygonCornerDirections[cell];
        for (unsigned corner = 0; corner < 4; ++corner) {
            // Include the eight triple points and a noncentral position on every edge, from every incident cell.
            for (double fraction : {0., .31}) {
                const auto edge =
                    world::normalizeVector(world::addVectors(world::scaleVector(corners[corner], 1. - fraction),
                                                             world::scaleVector(corners[(corner + 1) % 4], fraction)));
                const auto inside = world::normalizeVector(
                    world::addVectors(edge, world::scaleVector(grid.cellDirections[cell], 1.e-11)));
                std::uint32_t owner{};
                const double boundary = world::terrainBaseThicknessMeters(base, edge, owner);
                ownersAgree &= owner == world::locateSurfaceCell(grid, edge);
                const double nearby = world::terrainBaseThicknessMeters(base, inside, owner);
                ownersAgree &= owner == cell;
                largestGap = std::max(largestGap, std::abs(boundary - nearby));
            }
        }
    }
    requireSimulationCondition(failures, ownersAgree, "Terrain owner at exact grid cuts and just inside each cell");
    // A 1e-11 step towards the centre times the bilinear and bubble slopes for a 16 m input range.
    requireSimulationNear(failures, "One-sided limits along and across panels, including corners", largestGap, 0.,
                          5.e-9, "m");
}

void checkGrid(int& failures, std::uint32_t width) {
    const auto grid = world::buildWorldGrid(width, radiiMeters, radiusMeters);
    const auto stencil = grid ? world::buildTerrainStencil(*grid) : nullptr;
    if (!stencil) {
        throw std::runtime_error("Valid terrain stencil rejected");
    }
    std::vector<double> heights(grid->totalCellCount);
    for (std::uint32_t cell = 0; cell < heights.size(); ++cell) {
        heights[cell] = (5 * cell) % 17 - 8.;
    }
    const auto base = world::buildTerrainBase(*grid, *stencil, heights).value();
    checkJoins(failures, *grid, base);
    const unsigned segments = width == 1 ? 6 : width == 3 ? 2 : 1;
    const auto checkCell = [&](std::uint32_t cell) {
        char inputs[128];
        std::snprintf(inputs, sizeof(inputs), "Signed shell volume per area, width %u cell %u", width, cell);
        // Binary64 projection, summation of up to 3600 samples and independent spherical triangle areas.
        requireSimulationNear(failures, inputs, meanThickness(*grid, base, cell, segments),
                              shellThickness(heights[cell]), 3.e-13, "m");
    };
    if (width == 42) {
        for (unsigned cell : {0U, 4452U, 8842U, 6194U, 6236U, 10583U}) {
            checkCell(cell);
        }
    } else if (width == 10) {
        // First width where a single 1/6-radian angular interval spans a whole cell.
        checkCell(99);
    } else {
        for (unsigned cell = 0; cell < heights.size(); ++cell) {
            checkCell(cell);
        }
    }
    requireSimulationNear(failures, "Double independent integration resolution at the panel corner",
                          meanThickness(*grid, base, 0, 2 * segments), meanThickness(*grid, base, 0, segments), 3.e-13,
                          "m");
    std::uint32_t owner{};
    if (width == 1) {
        const auto triple = world::normalizeVector({1., 1., 1.});
        const double expected =
            (shellThickness(heights[0]) + shellThickness(heights[2]) + shellThickness(heights[4])) / 3.;
        requireSimulationNear(failures, "Three symmetric incident cells at the positive cube vertex",
                              world::terrainBaseThicknessMeters(base, triple, owner), expected, 3.e-14, "m");
    } else {
        const auto seam = world::panelDirection(0, width, 1., width);
        const auto slope = world::projectOntoTangentPlane({0., 0., 4.}, seam);
        for (unsigned cell = 0; cell < heights.size(); ++cell) {
            const double mean = world::computeDotProduct(slope, grid->cellNormalIntegrals[cell]) * radiusMeters *
                                radiusMeters / grid->cellAreasSquareMeters[cell];
            heights[cell] = radiusMeters * (std::cbrt(1. + 3. * mean / radiusMeters) - 1.);
        }
        const auto linear = world::buildTerrainBase(*grid, *stencil, heights).value();
        // An affine function of tangent position averages to its value at the projected centroid.
        requireSimulationNear(failures, "Tangential linear field at an asymmetric seam vertex",
                              world::terrainBaseThicknessMeters(linear, seam, owner), 0., 2.e-13, "m");
    }
}

void checkInputs(int& failures) {
    const auto grid = world::buildWorldGrid(1, radiiMeters, radiusMeters);
    const auto stencil = world::buildTerrainStencil(*grid);
    const auto reference = world::buildTerrainBase(*grid, *stencil, {}).value();
    std::uint32_t owner{};
    requireSimulationCondition(failures,
                               world::terrainBaseThicknessMeters(reference, {0., 0., -1.}, owner) == 0. && owner == 5 &&
                                   reference.minimumHeightMeters == 0. && reference.maximumHeightMeters == 0.,
                               "No displacements preserve the reference sphere and its cell ownership");
    std::vector<double> heights(grid->totalCellCount, 5.);
    const auto uniform = world::buildTerrainBase(*grid, *stencil, heights).value();
    requireSimulationNear(failures, "Uniform radial displacement gives the spherical volume per area",
                          world::terrainBaseThicknessMeters(uniform, grid->cellDirections[0], owner),
                          shellThickness(5.), 2.e-15, "m");
    requireSimulationCondition(failures, !world::buildTerrainStencil({}), "Reject an empty grid");
    const auto other = world::buildWorldGrid(2, radiiMeters, radiusMeters);
    requireSimulationCondition(failures, !world::buildTerrainBase(*other, *stencil, {}),
                               "Reject a stencil from another grid width");
    auto damaged = *grid;
    damaged.cellAreasSquareMeters[0] = 0.;
    requireSimulationCondition(failures, !world::buildTerrainStencil(damaged), "Reject zero reference area");
    damaged = *grid;
    damaged.cellNormalIntegrals[1] = {};
    requireSimulationCondition(failures, !world::buildTerrainStencil(damaged), "Reject a missing centroid");
    damaged = *grid;
    damaged.cellPolygonCornerDirections[0][0] = damaged.cellPolygonCornerDirections[0][1];
    requireSimulationCondition(failures, !world::buildTerrainStencil(damaged), "Reject a split shared corner");
    const auto rejected = [&] {
        return !world::buildTerrainBase(*grid, *stencil, heights);
    };
    // A single raised face makes all four of its corners equal. A quarter of the way
    // across, the centred polynomial (1 - x^4) has 15/16 of its central amplitude.
    heights[0] = 8.;
    const auto raised = world::buildTerrainBase(*grid, *stencil, heights).value();
    const double center = world::terrainBaseThicknessMeters(raised, grid->cellDirections[0], owner);
    const double edge = (shellThickness(8.) + 2. * shellThickness(5.)) / 3.;
    requireSimulationNear(failures, "Single raised panel at a quarter of its angular width",
                          world::terrainBaseThicknessMeters(raised, world::panelDirection(0, .25, .5, 1), owner),
                          edge + (center - edge) * (15. / 16.), 2.e-14, "m");
    heights[0] = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures, rejected(), "Reject a nonfinite displacement");
    heights[0] = std::numeric_limits<double>::max();
    requireSimulationCondition(failures, rejected(), "Reject overflow of signed shell volume");
    heights[0] = -radiusMeters;
    requireSimulationCondition(failures, rejected(), "Reject a surface reaching the origin");
    heights[0] = -.5 * radiusMeters;
    requireSimulationCondition(failures, rejected(), "Reject a conservative patch crossing the origin");
    heights.erase(heights.begin());
    requireSimulationCondition(failures, rejected(), "Reject a truncated field");
}

} // namespace

int runTerrainBaseTests() {
    int failures = 0;
    checkInputs(failures);
    checkGrid(failures, 1);
    checkGrid(failures, 3);
    checkGrid(failures, 10);
    checkGrid(failures, 42);
    return failures;
}

} // namespace derivean::simulation::test
