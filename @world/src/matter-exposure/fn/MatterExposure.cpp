#include "matter-exposure/fn/MatterExposure.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-exposure/fn/SubtractCoveredFace.hpp"
#include "matter-section/fn/SectionClipping.hpp"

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

bool couldCover(const Face& source, const Face& other, SpaceBox region) {
    const auto height = coordinateAxes[source.plane->dominantAxis];
    if (source.volumeIndex == other.volumeIndex ||
        (source.plane->inward.*height > 0) == (other.plane->inward.*height > 0) ||
        !boxesOverlap(source.bounds, other.bounds, true)) {
        return false;
    }
    for (auto coordinate : coordinateAxes) {
        if (coordinate == height) {
            continue;
        }
        const double lower = std::max({source.bounds.lowerMeters.*coordinate, other.bounds.lowerMeters.*coordinate,
                                       region.lowerMeters.*coordinate});
        const double upper = std::min({source.bounds.upperMeters.*coordinate, other.bounds.upperMeters.*coordinate,
                                       region.upperMeters.*coordinate});
        if (lower >= upper) {
            return false;
        }
    }
    return true;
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
            if (!surface.polygons.empty()) {
                result.exposed.push_back(std::move(surface));
            }
        }
    }
    return result;
}

double clippedExposure(const ExposedMatterSurface& surface, SpaceBox planetBox, SpaceBox localBox) {
    if (!boxesOverlap(surface.planetBounds, planetBox, true) ||
        !ownsBoundary(planetBox, surface.planetBounds, surface.heightAxis, surface.inwardHeight)) {
        return 0;
    }
    const auto height = coordinateAxes[surface.heightAxis];
    const auto across = coordinateAxes[(surface.heightAxis + 1) % coordinateAxes.size()];
    const auto up = coordinateAxes[(surface.heightAxis + 2) % coordinateAxes.size()];
    const auto& lower = localBox.lowerMeters;
    const auto& upper = localBox.upperMeters;
    const auto& elevation = surface.heightMeters;
    const SectionCoordinate minimum{elevation.horizontal > 0 ? lower.*across : upper.*across,
                                    elevation.vertical > 0 ? lower.*up : upper.*up};
    const SectionCoordinate maximum{elevation.horizontal > 0 ? upper.*across : lower.*across,
                                    elevation.vertical > 0 ? upper.*up : lower.*up};
    const double heightScale = std::abs(elevation.offset) + std::abs(elevation.horizontal) * (upper.*across) +
                               std::abs(elevation.vertical) * (upper.*up) + upper.*height;
    const double heightRoundoff = 16 * std::numeric_limits<double>::epsilon() * heightScale;
    const double minimumHeight = sectionValue(elevation, minimum);
    const double maximumHeight = sectionValue(elevation, maximum);
    if (minimumHeight - upper.*height > heightRoundoff || lower.*height - maximumHeight > heightRoundoff) {
        return 0;
    }
    std::array<SectionInequality, 6> cuts{SectionInequality{-(lower.*across), 1, 0, 0},
                                          {-(lower.*up), 0, 1, 0},
                                          {upper.*across, -1, 0, 0},
                                          {upper.*up, 0, -1, 0}};
    std::size_t cutCount = 4;
    if (surface.planetBounds.lowerMeters.*height != surface.planetBounds.upperMeters.*height) {
        if (elevation.horizontal == 0 && elevation.vertical == 0) {
            return preciseExposedArea(surface, planetBox);
        }
        // Height cuts close to the plane need its offset relative to the exact crop boundary.
        // Subtracting separately rounded heights can erase the full cut on a shallow face.
        if (minimumHeight - lower.*height <= heightRoundoff) {
            cuts[cutCount++] = {preciseHeightAbove(surface, planetBox.lowerMeters.*height), elevation.horizontal,
                                elevation.vertical, 0};
        }
        if (upper.*height - maximumHeight <= heightRoundoff) {
            cuts[cutCount++] = {-preciseHeightAbove(surface, planetBox.upperMeters.*height), -elevation.horizontal,
                                -elevation.vertical, 0};
        }
    }
    double area = 0;
    for (const auto& polygon : surface.polygons) {
        auto clipped = polygon;
        for (const auto& cut : std::span{cuts.data(), cutCount}) {
            clipped = clipSectionPolygon(clipped, cut);
            if (clipped.empty()) {
                break;
            }
        }
        area += sectionPolygonArea(clipped);
    }
    const double coordinateScale = std::max({upper.coordinateX, upper.coordinateY, upper.coordinateZ});
    const double boxScale = std::max({upper.coordinateX - lower.coordinateX, upper.coordinateY - lower.coordinateY,
                                      upper.coordinateZ - lower.coordinateZ});
    const double smallArea = 64 * std::numeric_limits<double>::epsilon() * coordinateScale * boxScale;
    // Near a box edge or corner, binary64 projection can both invent and erase a tiny fragment.
    // The threshold selects the arithmetic and does not remove a positive area.
    if (area <= smallArea) {
        return preciseExposedArea(surface, planetBox);
    }
    return area * surface.areaScale;
}
} // namespace derivean::world
