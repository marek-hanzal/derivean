#include "matter-exposure/fn/MatterExposure.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-exposure/fn/SubtractCoveredFace.hpp"
#include "matter-section/fn/SectionClipping.hpp"
#include <cmath>

namespace derivean::world {
namespace {
struct Face {
    std::size_t volumeIndex;
    std::size_t boundaryIndex;
    const BoundaryPlane* boundary;
    const LocalMatterPlane* plane;
    SpaceBox bounds;
};

bool coplanar(const BoundaryPlane& first, const BoundaryPlane& second) {
    const auto& corners = first.cornersMeters;
    return std::ranges::all_of(second.cornersMeters, [&](Vector3Double point) {
        return std::ranges::find(corners, point) != corners.end() ||
               orientationSign({corners[0], corners[1]}, {corners[0], corners[2]}, {corners[0], point}) == 0;
    });
}

bool sharesProjectedArea(SpaceBox source, SpaceBox cover, SpaceBox crop, std::size_t heightAxis) {
    for (auto coordinate : coordinateAxes) {
        if (coordinate == coordinateAxes[heightAxis]) {
            continue;
        }
        const double lower =
            std::max({source.lowerMeters.*coordinate, cover.lowerMeters.*coordinate, crop.lowerMeters.*coordinate});
        const double upper =
            std::min({source.upperMeters.*coordinate, cover.upperMeters.*coordinate, crop.upperMeters.*coordinate});
        if (lower >= upper) {
            return false;
        }
    }
    return true;
}

bool couldCover(const Face& source, const Face& other, SpaceBox region) {
    const auto heightAxis = source.plane->dominantAxis;
    const auto height = coordinateAxes[heightAxis];
    return source.volumeIndex != other.volumeIndex &&
           (source.plane->inward.*height > 0) != (other.plane->inward.*height > 0) &&
           boxesOverlap(source.bounds, other.bounds, true) &&
           sharesProjectedArea(source.bounds, other.bounds, region, heightAxis);
}

bool ownsBoundary(SpaceBox box, SpaceBox faceBounds, std::size_t heightAxis, double inwardHeight) {
    const auto height = coordinateAxes[heightAxis];
    const double lower = faceBounds.lowerMeters.*height;
    if (lower != faceBounds.upperMeters.*height) {
        return true;
    }
    return (lower != box.lowerMeters.*height || inwardHeight > 0) &&
           (lower != box.upperMeters.*height || inwardHeight < 0);
}
} // namespace

LocalMatterBoundary localMatterBoundary(std::span<const LocalMatterVolume> volumes, SpaceBox region) {
    std::vector<Face> faces;
    for (std::size_t volumeIndex = 0; volumeIndex < volumes.size(); ++volumeIndex) {
        const auto& volume = volumes[volumeIndex];
        for (std::size_t index = 0; index < volume.boundaries.size(); ++index) {
            const auto& boundary = volume.boundaries[index];
            const auto& corners = boundary.cornersMeters;
            const auto bounds = volumeBounds({{corners[0], corners[1], corners[2], corners[0]}});
            if (boxesOverlap(bounds, region, true)) {
                faces.push_back({volumeIndex, index, &boundary, &volume.localPlanes[index], bounds});
            }
        }
    }
    LocalMatterBoundary result;
    std::vector<const BoundaryPlane*> oppositeFaces;
    for (const auto& face : faces) {
        const auto heightAxis = face.plane->dominantAxis;
        const double inwardHeight = face.plane->inward.*coordinateAxes[heightAxis];
        if (!ownsBoundary(region, face.bounds, heightAxis, inwardHeight)) {
            continue;
        }
        oppositeFaces.clear();
        bool fullyCovered = false;
        for (const auto& other : faces) {
            if (!couldCover(face, other, region) || !coplanar(*face.boundary, *other.boundary)) {
                continue;
            }
            if (face.volumeIndex < other.volumeIndex) {
                SpaceBox commonBounds;
                for (auto coordinate : coordinateAxes) {
                    commonBounds.lowerMeters.*coordinate =
                        std::max(face.bounds.lowerMeters.*coordinate, other.bounds.lowerMeters.*coordinate);
                    commonBounds.upperMeters.*coordinate =
                        std::min(face.bounds.upperMeters.*coordinate, other.bounds.upperMeters.*coordinate);
                }
                result.contacts.push_back(
                    {face.volumeIndex, face.boundaryIndex, other.volumeIndex, other.boundaryIndex, commonBounds});
            }
            if (face.boundary->cornersMeters == other.boundary->cornersMeters) {
                fullyCovered = true;
                break;
            }
            oppositeFaces.push_back(other.boundary);
        }
        if (!fullyCovered) {
            auto surface = subtractCoveredFace(volumes[face.volumeIndex].point, *face.boundary, face.bounds, heightAxis,
                                               inwardHeight, region, oppositeFaces);
            if (surface.exact) {
                result.exposed.push_back(std::move(surface));
            }
        }
    }
    return result;
}

namespace {
enum class ProjectedBoxSide { outside, inside, straddling };

ProjectedBoxSide projectedBoxSide(const SectionInequality& inequality, SectionCoordinate lower,
                                  SectionCoordinate upper) {
    const double minimum = sectionValue(inequality, {inequality.horizontal > 0 ? lower.horizontal : upper.horizontal,
                                                     inequality.vertical > 0 ? lower.vertical : upper.vertical});
    const double maximum = sectionValue(inequality, {inequality.horizontal > 0 ? upper.horizontal : lower.horizontal,
                                                     inequality.vertical > 0 ? upper.vertical : lower.vertical});
    const double scale =
        std::abs(inequality.offset) +
        std::abs(inequality.horizontal) * std::max(std::abs(lower.horizontal), std::abs(upper.horizontal)) +
        std::abs(inequality.vertical) * std::max(std::abs(lower.vertical), std::abs(upper.vertical));
    const double roundoff = 16 * std::numeric_limits<double>::epsilon() * scale;
    if (maximum < -roundoff) {
        return ProjectedBoxSide::outside;
    }
    return minimum > roundoff ? ProjectedBoxSide::inside : ProjectedBoxSide::straddling;
}

bool couldCoverQuery(const ExposedMatterSurface& surface, SpaceBox box) {
    return std::ranges::any_of(surface.coverBounds, [&](SpaceBox cover) {
        return boxesOverlap(cover, box, true) &&
               sharesProjectedArea(surface.planetBounds, cover, box, surface.heightAxis);
    });
}
} // namespace

double clippedExposure(const ExposedMatterSurface& surface, SpaceBox planetBox) {
    if (!boxesOverlap(surface.planetBounds, planetBox, true) ||
        !ownsBoundary(planetBox, surface.planetBounds, surface.heightAxis, surface.inwardHeight)) {
        return 0;
    }
    if (couldCoverQuery(surface, planetBox)) {
        // Exact area removes any dependence on which pieces survived the regional crop.
        return preciseExposedArea(surface, planetBox);
    }
    const auto height = coordinateAxes[surface.heightAxis];
    const auto across = coordinateAxes[(surface.heightAxis + 1) % coordinateAxes.size()];
    const auto up = coordinateAxes[(surface.heightAxis + 2) % coordinateAxes.size()];
    const auto relative = relativeBox(planetBox, surface.faceOriginMeters);
    const SectionCoordinate lower{relative.lowerMeters.*across, relative.lowerMeters.*up};
    const SectionCoordinate upper{relative.upperMeters.*across, relative.upperMeters.*up};
    const double width = planetBox.upperMeters.*across - planetBox.lowerMeters.*across;
    const double depth = planetBox.upperMeters.*up - planetBox.lowerMeters.*up;
    // Begin with the query footprint. A rounded regional polygon would introduce
    // different intersection vertices for the same box after a change of region.
    SectionPolygon projected{{0, 0}, {width, 0}, {width, depth}, {0, depth}};
    for (std::size_t index = 0; index < surface.sourceEdges.size(); ++index) {
        auto edge = surface.sourceEdges[index];
        const auto side = projectedBoxSide(edge, lower, upper);
        if (side == ProjectedBoxSide::outside) {
            return 0;
        }
        if (side == ProjectedBoxSide::straddling) {
            edge.offset = preciseEdgeValue(surface, index, planetBox.lowerMeters);
            projected = clipSectionPolygon(projected, edge);
        }
    }

    if (surface.planetBounds.lowerMeters.*height != surface.planetBounds.upperMeters.*height) {
        const auto& elevation = surface.heightMeters;
        // A rounded subnormal slope can move a cut across the entire footprint.
        if ((elevation.horizontal == 0 && elevation.vertical == 0) ||
            std::fpclassify(elevation.horizontal) == FP_SUBNORMAL ||
            std::fpclassify(elevation.vertical) == FP_SUBNORMAL) {
            return preciseExposedArea(surface, planetBox);
        }
        const auto lowerHeight = projectedBoxSide(
            {-(relative.lowerMeters.*height), elevation.horizontal, elevation.vertical, 0}, lower, upper);
        const auto upperHeight = projectedBoxSide(
            {relative.upperMeters.*height, -elevation.horizontal, -elevation.vertical, 0}, lower, upper);
        if (lowerHeight == ProjectedBoxSide::outside || upperHeight == ProjectedBoxSide::outside) {
            return 0;
        }
        if (lowerHeight == ProjectedBoxSide::straddling) {
            const auto offset = preciseHeightAbove(surface, planetBox.lowerMeters);
            projected = clipSectionPolygon(projected, {offset, elevation.horizontal, elevation.vertical, 0});
        }
        if (upperHeight == ProjectedBoxSide::straddling) {
            auto point = planetBox.lowerMeters;
            point.*height = planetBox.upperMeters.*height;
            const auto offset = preciseHeightAbove(surface, point);
            projected = clipSectionPolygon(projected, {-offset, -elevation.horizontal, -elevation.vertical, 0});
        }
    }

    const double area = sectionPolygonArea(projected);
    const double boxScale = std::max(width, depth);
    const double smallArea = 64 * std::numeric_limits<double>::epsilon() * boxScale * boxScale;
    if (area <= smallArea) {
        return preciseExposedArea(surface, planetBox);
    }
    return area * surface.areaScale;
}
} // namespace derivean::world
