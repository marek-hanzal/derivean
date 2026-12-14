#include "local-intersection/fn/ClipConvexVolume.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <vector>

namespace derivean::world {
double evaluateLocalPlane(const LocalMatterPlane& plane, Vector3Double point) {
    return std::fma(plane.inward.coordinateX, point.coordinateX,
                    std::fma(plane.inward.coordinateY, point.coordinateY,
                             std::fma(plane.inward.coordinateZ, point.coordinateZ, plane.offsetMeters)));
}

namespace {
using Polygon = std::vector<Vector3Double>;
using Polyhedron = std::vector<Polygon>;

Polyhedron boxPolygons(SpaceBox box) {
    const auto& lower = box.lowerMeters;
    const auto& upper = box.upperMeters;
    const Vector3Double bottomNearRight{upper.coordinateX, lower.coordinateY, lower.coordinateZ};
    const Vector3Double bottomFarLeft{lower.coordinateX, upper.coordinateY, lower.coordinateZ};
    const Vector3Double bottomFarRight{upper.coordinateX, upper.coordinateY, lower.coordinateZ};
    const Vector3Double topNearLeft{lower.coordinateX, lower.coordinateY, upper.coordinateZ};
    const Vector3Double topNearRight{upper.coordinateX, lower.coordinateY, upper.coordinateZ};
    const Vector3Double topFarLeft{lower.coordinateX, upper.coordinateY, upper.coordinateZ};
    return {{lower, bottomNearRight, bottomFarRight, bottomFarLeft},
            {topNearLeft, topNearRight, upper, topFarLeft},
            {lower, bottomNearRight, topNearRight, topNearLeft},
            {bottomFarLeft, bottomFarRight, upper, topFarLeft},
            {lower, bottomFarLeft, topFarLeft, topNearLeft},
            {bottomNearRight, bottomFarRight, upper, topNearRight}};
}

Vector3Double cutEdge(Vector3Double inside, double insideDistance, Vector3Double outside, double outsideDistance) {
    const double fraction = insideDistance / (insideDistance - outsideDistance);
    return {std::lerp(inside.coordinateX, outside.coordinateX, fraction),
            std::lerp(inside.coordinateY, outside.coordinateY, fraction),
            std::lerp(inside.coordinateZ, outside.coordinateZ, fraction)};
}

void includeCutPoint(Polygon& cut, Vector3Double point) {
    if (std::ranges::find(cut, point) == cut.end()) {
        cut.push_back(point);
    }
}

Polygon clipPolygon(const Polygon& polygon, const LocalMatterPlane& plane, Polygon& cut) {
    Polygon retained;
    retained.reserve(polygon.size() + 1);
    auto previous = polygon.back();
    double previousDistance = evaluateLocalPlane(plane, previous);
    for (const auto point : polygon) {
        const double distance = evaluateLocalPlane(plane, point);
        if ((distance > 0 && previousDistance < 0) || (distance < 0 && previousDistance > 0)) {
            // Always start at the inside endpoint. The two faces using the same edge get the same vertex.
            const auto boundary = distance > 0 ? cutEdge(point, distance, previous, previousDistance)
                                               : cutEdge(previous, previousDistance, point, distance);
            retained.push_back(boundary);
            includeCutPoint(cut, boundary);
        }
        if (distance >= 0) {
            retained.push_back(point);
            if (distance == 0) {
                includeCutPoint(cut, point);
            }
        }
        previous = point;
        previousDistance = distance;
    }
    return retained;
}

void clipPolyhedron(Polyhedron& faces, const LocalMatterPlane& plane) {
    Polygon cut;
    bool removed = false;
    for (auto& face : faces) {
        if (std::ranges::none_of(face, [&](auto point) {
                return evaluateLocalPlane(plane, point) < 0;
            })) {
            for (auto point : face) {
                if (evaluateLocalPlane(plane, point) == 0) {
                    includeCutPoint(cut, point);
                }
            }
            continue;
        }
        removed = true;
        face = clipPolygon(face, plane, cut);
    }
    std::erase_if(faces, [](const Polygon& face) {
        return face.size() < 3;
    });
    if (!removed || faces.empty() || cut.size() < 3) {
        return;
    }
    // Project the cap on its best-conditioned coordinate plane. Angle sort about its interior mean
    // produces one convex ring. The cone integral below accepts either winding.
    const auto across = coordinateAxes[(plane.dominantAxis + 1) % coordinateAxes.size()];
    const auto up = coordinateAxes[(plane.dominantAxis + 2) % coordinateAxes.size()];
    auto center = cut.front();
    Vector3Double offsets{};
    for (auto point : cut) {
        offsets = addVectors(offsets, subtractVectors(point, center));
    }
    center = addVectors(center, scaleVector(offsets, 1.0 / static_cast<double>(cut.size())));
    std::ranges::sort(cut, {}, [&](auto point) {
        return std::atan2(point.*up - center.*up, point.*across - center.*across);
    });
    faces.push_back(std::move(cut));
}
} // namespace

double clipConvexVolume(SpaceBox box, std::span<const LocalMatterPlane> planes) {
    auto faces = boxPolygons(box);
    for (const auto& plane : planes) {
        clipPolyhedron(faces, plane);
        if (faces.empty()) {
            return 0;
        }
    }
    const auto origin = faces.front().front();
    double volume = 0;
    for (const auto& face : faces) {
        const auto first = subtractVectors(face.front(), origin);
        for (std::size_t corner = 2; corner < face.size(); ++corner) {
            const auto second = subtractVectors(face[corner - 1], origin);
            const auto third = subtractVectors(face[corner], origin);
            volume += std::abs(computeDotProduct(first, orientedAreaVector(second, third)));
        }
    }
    return volume / 6;
}
} // namespace derivean::world
