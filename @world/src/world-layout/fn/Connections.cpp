#include "world-layout/fn/Connections.hpp"
#include "world-body/fn/Surface.hpp"
#include "world-face/fn/Connectivity.hpp"
#include "world-layout/fn/MaterialWindow.hpp"
#include "world-layout/fn/Pieces.hpp"
#include <numeric>

namespace derivean::world {
namespace {

bool located(const MaterialShare& share) {
    return share.region.state != MaterialState::Separate && share.region.state != MaterialState::Unavailable;
}

std::optional<CutPlane> oppositeCut(const std::vector<CutPlane>& first, const std::vector<CutPlane>& second) {
    for (const auto& wall : first) {
        for (const auto& other : second) {
            if (wall.distanceMeters == -other.distanceMeters &&
                computeVectorLengthSquared(addVectors(wall.normal, other.normal)) == 0.) {
                return wall;
            }
        }
    }
    return {};
}

SurfaceMeasure radialSurface(const ContactWindow& window, const MetricCube& cube, bool inward) {
    const auto& cut = inward ? window.lower : window.upper;
    if (!cut || !cut->sphereMeters) {
        return {std::numeric_limits<double>::quiet_NaN(), {}};
    }
    auto measure = intersection::capArea(window, cube, *cut);
    if (inward) {
        measure.vector = scaleVector(measure.vector, -1.);
    }
    return measure;
}

SurfaceMeasure sharedSurface(const MaterialInventory& inventory, const MetricCube& cube, const SpatialPiece& first,
                             const SpatialPiece& second) {
    using namespace intersection;
    const auto& grid = *inventory.grid;
    if (first.root == second.root) {
        const auto [lower, upper] = first.radialLimitsMeters;
        const auto [otherLower, otherUpper] = second.radialLimitsMeters;
        const bool inward = lower && lower == otherUpper;
        if (inward || (upper && upper == otherLower)) {
            auto window = materialWindow(inventory, cube, first.root);
            clipPiece(window, inventory, cube, first);
            clipPiece(window, inventory, cube, second);
            return radialSurface(window, cube, inward);
        }
        if ((upper && upper < otherLower) || (otherUpper && otherUpper < lower)) {
            return {};
        }
        if (first.interface && first.interface == second.interface && first.cut->inside != second.cut->inside) {
            auto window = materialWindow(inventory, cube, first.root);
            clipPiece(window, inventory, cube, first);
            clipPiece(window, inventory, cube, second);
            window.cuts.clear();
            return carriedArea(window, cube, *first.cut);
        }
        // Siblings from a curved cut may still meet across part of a helper plane.
        std::optional<CutPlane> plane;
        if (first.bounds.lower == second.bounds.lower && first.bounds.upper == second.bounds.upper) {
            // Descendants of a cut inherit exactly opposite half-spaces, even
            // when the two material frames use unrelated axes.
            plane = oppositeCut(first.boundaries, second.boundaries);
            if (!plane) {
                plane = oppositeCut(first.separators, second.separators);
            }
        } else {
            plane = touchingPlane(inventory.layouts.at(first.root), cube, first, second);
        }
        if (!plane) {
            return {};
        }
        auto window = materialWindow(inventory, cube, first.root);
        clipPiece(window, inventory, cube, first);
        clipPiece(window, inventory, cube, second);
        return planeArea(window, cube, *plane);
    }
    // Root order fixes one frame across panel seams and the Cartesian join.
    const int firstSide = surfaceSide(grid, first.root);
    const int secondSide = surfaceSide(grid, second.root);
    for (unsigned side = 0; side < 6; ++side) {
        const bool columns = side < 4 && firstSide && secondSide;
        const auto adjacent = acrossFace(grid, faceRegion(first.root, side));
        auto target = second.root;
        if (columns) {
            target.root[2] = first.root.root[2];
        }
        if (!adjacent || touchingRoot(*adjacent) != target) {
            continue;
        }
        // An internal layer can hide a root's radial face. Only the two
        // pieces actually adjacent to the root cut share its spherical area.
        if (side >= 4 && (first.radialLimitsMeters[side % 2] || second.radialLimitsMeters[adjacent->side % 2])) {
            return {};
        }
        auto window = materialWindow(inventory, cube, first.root);
        if (columns) {
            // Clip each vertical contact to the radial overlap. A step can
            // also expose a face between materials in different intervals.
            const auto radius = [&](const VolumeAddress& root, bool outer) {
                return grid.sphericalRadiiMeters[root.root[2] - grid.transitionIntervals + outer] +
                       radialDisplacementMeters(inventory, root, outer);
            };
            const double lower = radius(first.root, false), upper = radius(first.root, true);
            const double otherLower = radius(second.root, false), otherUpper = radius(second.root, true);
            if (otherUpper <= lower || upper <= otherLower) {
                return {};
            }
            const auto other = materialWindow(inventory, cube, second.root);
            if (otherUpper < upper) {
                window.upper = other.upper;
            }
            if (otherLower > lower) {
                window.lower = other.lower;
            }
        }
        clipPiece(window, inventory, cube, first);
        clipPiece(window, inventory, cube, second);
        if (columns && window.upper && window.lower && window.upper->sphereMeters <= window.lower->sphereMeters) {
            return {};
        }
        if (first.root.block == centerBlock || side < 4 || (side == 4 && !first.root.root[2])) {
            return planeArea(window, cube, cellPlane(grid, cube, first.root, side));
        }
        return radialSurface(window, cube, side == 4);
    }
    return {};
}

bool boundaryAreas(MaterialComponent& component, const MetricCube& cube, const ContactWindow& window,
                   double tolerance) {
    for (unsigned side = 0; side < 6; ++side) {
        const auto normal = scaleVector(cube.axes[side / 2], side % 2 ? 1. : -1.);
        const auto surface = intersection::planeArea(window, cube, {normal, cube.edgeMeters * 0.5});
        if (!std::isfinite(surface.area) || surface.area < -tolerance) {
            return false;
        }
        if (surface.area > tolerance) {
            component.boundarySquareMeters[side] += surface.area;
        }
    }
    return true;
}

bool connect(MaterialSample& sample, const MetricCube& cube, const auto& pieces, const auto& contactArea,
             const auto& windowFor) {
    const double area = cube.edgeMeters * cube.edgeMeters;
    const double tolerance = area * 1.e-12;
    if (pieces.size() == 1 && located(sample.shares.front()) &&
        sample.shares.front().volumeCubicMeters == area * cube.edgeMeters) {
        sample.components.emplace_back().boundarySquareMeters.fill(area);
        return true;
    }
    std::vector<std::size_t> parents(pieces.size());
    std::iota(parents.begin(), parents.end(), 0);
    const auto representative = [&](std::size_t index) {
        while (parents[index] != index) {
            parents[index] = parents[parents[index]];
            index = parents[index];
        }
        return index;
    };
    for (std::size_t first = 0; first < pieces.size(); ++first) {
        const auto& source = pieces[first];
        if (!located(sample.shares[source.share])) {
            continue;
        }
        for (std::size_t second = first + 1; second < pieces.size(); ++second) {
            const auto& target = pieces[second];
            if (!located(sample.shares[target.share])) {
                continue;
            }
            const auto measure = contactArea(source, target);
            if (!std::isfinite(measure.area) || measure.area < -tolerance ||
                !(computeVectorLength(measure.vector) <= measure.area + tolerance)) {
                return false;
            }
            if (measure.area <= tolerance) {
                continue;
            }
            if (source.share == target.share) {
                parents[representative(second)] = representative(first);
            } else {
                sample.contacts.push_back({source.share, target.share, measure.area, measure.vector, first, second});
            }
        }
    }
    std::map<std::size_t, std::size_t> indices;
    for (std::size_t index = 0; index < pieces.size(); ++index) {
        const auto& piece = pieces[index];
        if (!located(sample.shares[piece.share])) {
            continue;
        }
        const auto [entry, inserted] = indices.emplace(representative(index), sample.components.size());
        if (inserted) {
            sample.components.push_back({piece.share});
        }
        if (!boundaryAreas(sample.components[entry->second], cube, windowFor(piece), tolerance)) {
            return false;
        }
    }
    // Resolve endpoints only after all same-fill cuts have been joined.
    for (auto& contact : sample.contacts) {
        contact.firstComponent = indices.at(representative(contact.firstComponent));
        contact.secondComponent = indices.at(representative(contact.secondComponent));
    }
    return true;
}

} // namespace

bool connectPieces(MaterialSample& sample, const MaterialInventory& inventory, const MetricCube& cube,
                   const std::vector<SpatialPiece>& pieces) {
    const auto contactArea = [&](const SpatialPiece& first, const SpatialPiece& second) {
        return sharedSurface(inventory, cube, first, second);
    };
    return connect(sample, cube, pieces, contactArea, [&](const SpatialPiece& piece) {
        auto window = materialWindow(inventory, cube, piece.root);
        clipPiece(window, inventory, cube, piece);
        return window;
    });
}

bool connectTerrainPieces(MaterialSample& sample, const MetricCube& cube, const std::vector<TerrainFragment>& pieces) {
    const auto windowFor = [](const TerrainFragment& piece) -> const ContactWindow& {
        return piece.geometry.window;
    };
    const auto contactArea = [&](const TerrainFragment& first, const TerrainFragment& second) -> SurfaceMeasure {
        const auto& source = windowFor(first);
        const auto& target = windowFor(second);
        const auto wall = oppositeCut(source.planes, target.planes);
        if (!wall) {
            return {};
        }
        auto overlap = source;
        for (const auto& plane : target.planes) {
            intersection::restrictWindow(overlap, plane);
        }
        return intersection::planeArea(overlap, cube, *wall);
    };
    return connect(sample, cube, pieces, contactArea, windowFor);
}
} // namespace derivean::world
