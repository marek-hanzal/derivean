#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ContactPolygon.hpp"
#include "matter-contact/fn/RoundFaceRoot.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

namespace derivean::world {
namespace {
using FaceCorners = std::array<Vector3Double, 3>;

bool validCrop(SpaceBox box) {
    return finitePosition(box.lowerMeters) && finitePosition(box.upperMeters) &&
           std::ranges::all_of(coordinateAxes, [&](auto axis) {
               return box.lowerMeters.*axis <= box.upperMeters.*axis;
           });
}

SpaceBox cropFaceBounds(const FaceCorners& face, SpaceBox crop) {
    auto bounds = volumeBounds({{face[0], face[1], face[2], face[0]}});
    for (auto axis : coordinateAxes) {
        bounds.lowerMeters.*axis = std::max(bounds.lowerMeters.*axis, crop.lowerMeters.*axis);
        bounds.upperMeters.*axis = std::min(bounds.upperMeters.*axis, crop.upperMeters.*axis);
    }
    return bounds;
}

int faceSide(const FaceCorners& face, Vector3Double position) {
    if (std::ranges::find(face, position) != face.end()) {
        return 0;
    }
    return orientationSign({face[0], face[1]}, {face[0], face[2]}, {face[0], position});
}

std::optional<FaceCorners> oppositeFace(const FaceCorners& face, int outward, const MaterialVolume& other) {
    FaceCorners corners;
    std::size_t count = 0;
    for (const auto position : other.cornersMeters) {
        const int side = faceSide(face, position);
        if (side == -outward) {
            return std::nullopt;
        }
        if (side == 0) {
            corners[count++] = position;
        }
    }
    if (count != corners.size()) {
        return std::nullopt;
    }
    return corners;
}

ContactTriangle exactTriangle(const FaceCorners& corners) {
    return {exactFacePosition(corners[0]), exactFacePosition(corners[1]), exactFacePosition(corners[2])};
}

bool appendPatch(MatterContactReading& reading, const ContactPolygon& polygon, std::optional<std::uint32_t> opposite,
                 Vector3Double outwardNormal, int outward) {
    const auto twiceArea = twiceContactAreaVector(polygon);
    const double area = roundFaceRoot(faceDotProduct(twiceArea, twiceArea) / 4);
    if (!(area > 0) || !std::isfinite(area)) {
        return false;
    }
    const auto center = contactCentroid(polygon, twiceArea);
    MatterContactPatch patch{opposite, {}, roundFacePosition(center), outwardNormal, area};
    patch.polygonMeters.reserve(polygon.size());
    for (const auto& corner : polygon) {
        patch.polygonMeters.push_back(roundFacePosition(corner));
    }
    if (outward < 0) {
        std::ranges::reverse(patch.polygonMeters);
    }
    reading.patches.push_back(std::move(patch));
    return true;
}

bool appendFace(MatterContactReading& reading, const MatterSnapshot& snapshot, const FaceCorners& face,
                Vector3Double inside, SpaceBox region) {
    const SpaceBox bounds = cropFaceBounds(face, region);
    if (!validCrop(bounds)) {
        return true;
    }
    const auto triangle = exactTriangle(face);
    const auto cropped = cropContactPolygon(triangle, bounds);
    const auto croppedArea = twiceContactAreaVector(cropped);
    if (croppedArea == FacePosition{}) {
        return true;
    }
    const int outward = -faceSide(face, inside);
    const auto normal = scaleVector(unitFaceNormal(croppedArea), static_cast<double>(outward));
    std::vector<ContactPolygon> exposed{cropped};
    for (const auto other : candidates(snapshot, closedIndexSearch(bounds))) {
        if (other == reading.point) {
            continue;
        }
        const auto& volume = snapshot.fields->extents[other];
        if (!boxesOverlap(volumeBounds(volume), bounds, true)) {
            continue;
        }
        const auto opposite = oppositeFace(face, outward, volume);
        if (!opposite) {
            continue;
        }
        const auto cover = exactTriangle(*opposite);
        const auto overlap = intersectContactPolygon(cropped, cover);
        if (twiceContactAreaVector(overlap) == FacePosition{}) {
            continue;
        }
        if (!appendPatch(reading, overlap, other, normal, outward)) {
            return false;
        }
        std::vector<ContactPolygon> remainder;
        for (const auto& piece : exposed) {
            subtractContactPolygon(piece, cover, remainder);
        }
        exposed = std::move(remainder);
    }
    return std::ranges::all_of(exposed, [&](const ContactPolygon& piece) {
        return appendPatch(reading, piece, std::nullopt, normal, outward);
    });
}
} // namespace

std::expected<MatterContactReading, std::string> readMatterContacts(const MatterView& view, std::uint32_t point,
                                                                    SpaceBox region) {
    if (!view || !view->fields || point >= view->fields->extents.size() || !validCrop(region)) {
        return std::unexpected("matter contact requires a committed owner and finite ordered bounds");
    }
    MatterContactReading reading{view->fields, point, {}};
    const auto& corners = view->fields->extents[point].cornersMeters;
    for (std::size_t index = 0; index < corners.size(); ++index) {
        const FaceCorners face{corners[(index + 1) % corners.size()], corners[(index + 2) % corners.size()],
                               corners[(index + 3) % corners.size()]};
        if (!appendFace(reading, *view, face, corners[index], region)) {
            return std::unexpected("unrepresentable positive contact area");
        }
    }
    return reading;
}
} // namespace derivean::world
