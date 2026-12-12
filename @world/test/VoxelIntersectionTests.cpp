#include "SimulationTestSupport.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-volume/fn/Coordinates.hpp"
#include "world-voxel/constant/VoxelSize.hpp"
#include "world-voxel/fn/IntersectCube.hpp"

#include <limits>
#include <map>

namespace derivean::simulation::test {
namespace {

using namespace world;
constexpr std::array aligned{Vector3Double{1, 0, 0}, Vector3Double{0, 1, 0}, Vector3Double{0, 0, 1}};
constexpr double edge = voxelEdgeMeters;
constexpr double volume = edge * edge * edge;

VoxelIntersection measure(int& failures, const WorldGrid& grid, const MetricCube& cube,
                          const VolumePartition& cuts = {}) {
    const auto result = intersectCube(grid, cuts, cube);
    if (!result) {
        requireSimulationCondition(failures, false, "Voxel intersection must resolve");
        return {};
    }
    const double expected = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    double sum = result->outsideCubicMeters;
    bool positive = result->outsideCubicMeters >= 0.;
    std::optional<VolumeAddress> previous;
    for (const auto& part : result->parts) {
        positive &= part.volumeCubicMeters > 0. && validAddress(grid, part.address) && !cuts.contains(part.address) &&
                    (!previous || *previous < part.address);
        previous = part.address;
        sum += part.volumeCubicMeters;
    }
    requireSimulationCondition(failures, positive, "Only distinct positive leaf volumes");
    requireSimulationNear(failures, "Closed oriented cube", sum, expected, expected * 1.e-11, "m^3");
    return *result;
}

void checkSphere(int& failures, const WorldGrid& grid) {
    // At the pole of a tangent square, the mean drop of the sphere is
    // E[(y²+z²)/(2R)] = L²/(12R). The omitted fraction is O((L/R)^3).
    const double radius = grid.planetRadiusMeters;
    auto read = measure(failures, grid, {{radius, 0., 0.}, aligned, edge});
    double inside = 0.;
    for (auto part : read.parts) {
        if (part.address.root[2] == grid.transitionIntervals) {
            inside += part.volumeCubicMeters;
        }
    }
    requireSimulationNear(failures, "Tangent square includes spherical curvature", inside / volume,
                          0.5 - edge / (12. * radius), 2.e-12, "fraction");
    const auto contained = measure(failures, grid, {{radius + edge, 0., 0.}, aligned, edge});
    requireSimulationCondition(failures, contained.parts.size() == 1 && contained.parts[0].volumeCubicMeters == volume,
                               "A contained voxel belongs entirely to one leaf");
    const double outer = grid.outerRadiusMeters;
    const auto boundary = measure(failures, grid, {{outer, 0., 0.}, aligned, edge});
    requireSimulationNear(failures, "Exterior is measured independently", boundary.outsideCubicMeters / volume,
                          0.5 + edge / (12. * outer), 2.e-12, "fraction");
    const auto touching = measure(failures, grid, {{outer + edge / 2., 0., 0.}, aligned, edge});
    requireSimulationCondition(failures, touching.parts.empty(), "Tangent point outside the world owns no volume");
    // A one-metre cube barely grazing the world intersects a spherical cap.
    const double center = outer + 0.5 - 1. / (32. * outer);
    const double height = outer - center + 0.5;
    const auto grazing = measure(failures, grid, {{center, 0., 0.}, aligned, 1.});
    const double cap = std::numbers::pi * height * height * (outer - height / 3.);
    requireSimulationNear(failures, "Grazing cap", 1. - grazing.outsideCubicMeters, cap, 3.e-12, "m^3");
    const auto above = measure(failures, grid, {{outer + edge, 0., 0.}, aligned, edge});
    requireSimulationCondition(failures, above.parts.empty() && above.outsideCubicMeters == volume,
                               "Entire cube outside");
}

void checkOffsetCap(int& failures, const WorldGrid& grid) {
    for (double radius : {grid.planetRadiusMeters, grid.outerRadiusMeters}) {
        for (double length : {edge, 4.}) {
            // The complete circular section fits in one quadrant, between the quadrature samples.
            const double center = radius + length / 2. - 0.029 * length * length / radius;
            const double height = (radius - center) + length / 2.;
            const auto result = measure(failures, grid, {{center, length / 4., length / 4.}, aligned, length});
            double inside = 0.;
            for (const auto& part : result.parts) {
                if (radius == grid.outerRadiusMeters || part.address.root[2] == grid.transitionIntervals) {
                    inside += part.volumeCubicMeters;
                }
            }
            const double cap = std::numbers::pi * height * height * (radius - height / 3.);
            if (height == 0.) {
                requireSimulationCondition(failures, inside == 0., "Offset point contact");
            } else {
                requireSimulationNear(failures, "Offset spherical cap", inside, cap, 3.e-12 * length * length * length,
                                      "m^3");
            }
        }
    }
}

void checkTransition(int& failures, const WorldGrid& grid) {
    // At the panel axis, s = a + b*s/r. Its quadratic drop is b*(y²+z²)/(2*(a+b)²).
    const unsigned cut = grid.transitionIntervals / 2;
    const auto [plane, sphere] = radialCoefficients(grid, cut);
    const double scale = plane + sphere;
    const auto result = measure(failures, grid, {{scale, 0., 0.}, aligned, edge});
    double inside = 0.;
    for (const auto& part : result.parts) {
        if (part.address.root[2] < cut) {
            inside += part.volumeCubicMeters;
        }
    }
    const double signedOffset = (scale - plane) - sphere;
    requireSimulationNear(failures, "Blended cap curvature", inside / volume,
                          0.5 - signedOffset / edge - edge * sphere / (12. * scale * scale), 2.e-11, "fraction");
}

void checkCenter(int& failures, const WorldGrid& grid) {
    const auto origin = measure(failures, grid, {{}, aligned, edge});
    requireSimulationCondition(failures, origin.parts.size() == 8, "Even central grid has eight octants");
    for (auto part : origin.parts) {
        requireSimulationNear(failures, "Octant", part.volumeCubicMeters, volume / 8., 1.e-16, "m^3");
    }
    for (unsigned axes = 1; axes <= 3; ++axes) {
        const auto half = edge / 2.;
        const auto contact =
            measure(failures, grid, {{half, axes > 1 ? half : 0., axes > 2 ? half : 0.}, aligned, edge});
        requireSimulationCondition(failures, contact.parts.size() == (8u >> axes),
                                   "Face, edge and corner touches are empty");
    }
    const double halfWidth = grid.centerHalfWidthMeters;
    const auto seam = measure(failures, grid, {{halfWidth, halfWidth, halfWidth}, aligned, edge});
    for (auto part : seam.parts) {
        const auto fraction = part.address.block == centerBlock ? 1. / 8. : 7. / 24.;
        requireSimulationNear(failures, "Three panels meet central box", part.volumeCubicMeters / volume, fraction,
                              1.e-11, "fraction");
    }
    requireSimulationCondition(failures, seam.parts.size() == 4, "Central corner crosses four blocks");
}

void checkAngularCuts(int& failures, const WorldGrid& grid) {
    const double position = grid.planetRadiusMeters * 0.9;
    const auto corner = measure(failures, grid, {{position * 0.6, position * 0.6, position * 0.6}, aligned, edge});
    requireSimulationCondition(failures, corner.parts.size() == 3, "Three equal dominant axes");
    for (auto part : corner.parts) {
        requireSimulationNear(failures, "Cyclic symmetry", part.volumeCubicMeters / volume, 1. / 3., 1.e-11,
                              "fraction");
    }
    // Uniform square. The half-space x>y after a half-edge shift leaves a
    // triangle of legs L/2 in the other panel.
    const auto seam = measure(failures, grid, {{position * 0.75 + edge / 2., position * 0.75, 0.}, aligned, edge});
    double smaller = 0.;
    for (auto part : seam.parts) {
        if (part.address.block == 2) {
            smaller += part.volumeCubicMeters;
        }
    }
    requireSimulationNear(failures, "Off-centre diagonal", smaller / volume, 1. / 8., 1.e-12, "fraction");
}

void checkNested(int& failures, const WorldGrid& grid) {
    const double diagonal = std::sqrt(0.5);
    const MetricCube cube{{grid.planetRadiusMeters, 0., 0.},
                          {Vector3Double{diagonal, diagonal, 0.}, Vector3Double{-diagonal, diagonal, 0.}, aligned[2]},
                          edge};
    const auto whole = measure(failures, grid, cube);
    std::map<VolumeAddress, double> sums;
    for (unsigned index = 0; index < 8; ++index) {
        auto child = cube;
        child.edgeMeters *= 0.5;
        for (unsigned axis = 0; axis < 3; ++axis) {
            child.centerMeters = addVectors(child.centerMeters,
                                            scaleVector(child.axes[axis], ((index >> axis) & 1u ? .25 : -.25) * edge));
        }
        const auto pieces = measure(failures, grid, child);
        for (auto part : pieces.parts) {
            sums[part.address] += part.volumeCubicMeters;
        }
    }
    requireSimulationCondition(failures, sums.size() == whole.parts.size(), "Nested cuts give the same owners");
    // Eight independently rounded centres can differ by a few binary64 steps at planetary radius.
    for (auto part : whole.parts) {
        requireSimulationNear(failures, "Nested oriented cube", sums[part.address], part.volumeCubicMeters,
                              volume * 4.e-8, "m^3");
    }
    VolumePartition cuts;
    for (const auto& part : whole.parts) {
        if (part.address.root[2] != grid.transitionIntervals) {
            continue;
        }
        requireSimulationCondition(
            failures,
            splitVolume(grid, cuts, part.address, Division::Horizontal) &&
                splitVolume(grid, cuts, childVolume(part.address, Division::Horizontal, 0), Division::Depth),
            "Local cuts");
    }
    const auto original = cuts;
    const auto fine = measure(failures, grid, cube, cuts);
    sums.clear();
    for (auto part : fine.parts) {
        sums[baseVolume(part.address)] += part.volumeCubicMeters;
    }
    requireSimulationCondition(failures, original == cuts && fine.parts.size() > whole.parts.size(),
                               "Virtual cut is read-only");
    for (auto part : whole.parts) {
        requireSimulationNear(failures, "Leaf aggregation", sums[part.address], part.volumeCubicMeters, volume * 1.e-11,
                              "m^3");
    }
}

} // namespace

int runVoxelIntersectionTests() {
    int failures = 0;
    const std::array radii{3480000., 6700000., 6800000.};
    const auto odd = buildWorldGrid(3, radii, radii[1]);
    const auto even = buildWorldGrid(4, radii, radii[1]);
    checkSphere(failures, *odd);
    checkTransition(failures, *even);
    checkOffsetCap(failures, *odd);
    checkOffsetCap(failures, *even);
    checkCenter(failures, *even);
    checkAngularCuts(failures, *even);
    checkNested(failures, *odd);
    auto skewed = aligned;
    skewed[0] = aligned[2];
    requireSimulationCondition(
        failures,
        !intersectCube(*odd, {}, {{}, aligned, odd->centerHalfWidthMeters}) &&
            !intersectCube(*odd, {}, {{}, aligned, 0.}) && !intersectCube(*odd, {}, {{}, skewed, edge}) &&
            !intersectCube(*odd, {}, {{std::numeric_limits<double>::quiet_NaN(), 0., 0.}, aligned, edge}),
        "A malformed cube has no geometric answer");
    return failures;
}
} // namespace derivean::simulation::test
