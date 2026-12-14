#include "matter-contact/fn/ReadMatterContacts.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "material-geometry/schema/MaterialVolume.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-contact/fn/ContactPolygon.hpp"
#include "matter-contact/schema/MatterContactPatch.hpp"
#include "matter-contact/schema/MatterContactReading.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/schema/MaterialFieldSample.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "matter-section/fn/RoundFaceRoot.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "spatial-index/schema/MatterSnapshot.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <optional>
#include <string>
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
            if (count == corners.size()) {
                return std::nullopt;
            }
            corners[count++] = position;
        }
    }
    if (count != corners.size()) {
        return std::nullopt;
    }
    return corners;
}

ContactTriangle exactTriangle(const FaceCorners& corners) {
    return {exactPlanePosition(corners[0]), exactPlanePosition(corners[1]), exactPlanePosition(corners[2])};
}

std::expected<void, std::string> appendPatch(MatterContactReading& reading, ContactPolygon&& polygon,
                                             const ExactPosition& twiceArea, std::optional<std::uint32_t> opposite,
                                             Vector3Double outwardNormal, int outward, bool retainExactGeometry) {
    const double area = roundFaceRoot(faceDotProduct(twiceArea, twiceArea) / 4);
    if (!(area > 0) || !std::isfinite(area)) {
        return std::unexpected("unrepresentable positive contact area");
    }
    auto center = contactCentroid(polygon, twiceArea);
    auto ownerState = sampleExactMaterialField(*reading.fields, reading.point, center);
    if (!ownerState) {
        return std::unexpected("contact owner trace: " + ownerState.error());
    }
    std::optional<MaterialFieldSample> oppositeState;
    if (opposite) {
        auto state = sampleExactMaterialField(*reading.fields, *opposite, center);
        if (!state) {
            return std::unexpected("contact opposite trace: " + state.error());
        }
        oppositeState = std::move(*state);
    }
    MatterContactPatch patch{opposite,
                             {},
                             roundExactPosition(center),
                             outwardNormal,
                             area,
                             std::move(*ownerState),
                             std::move(oppositeState)};
    patch.polygonMeters.reserve(polygon.size());
    for (const auto& corner : polygon) {
        patch.polygonMeters.push_back(roundExactPosition(corner));
    }
    if (outward < 0) {
        std::ranges::reverse(patch.polygonMeters);
    }
    reading.patches.push_back(std::move(patch));
    if (retainExactGeometry) {
        if (outward < 0) {
            std::ranges::reverse(polygon);
        }
        reading.exactCentroidsMeters.push_back(std::move(center));
        reading.exactPolygonsMeters.push_back(std::move(polygon));
    }
    return {};
}

std::expected<void, std::string> appendFace(MatterContactReading& reading, const MatterSnapshot& snapshot,
                                            const FaceCorners& face, Vector3Double inside, SpaceBox region,
                                            bool retainExactGeometry) {
    const SpaceBox bounds = cropFaceBounds(face, region);
    if (!validCrop(bounds)) {
        return {};
    }
    const auto triangle = exactTriangle(face);
    const auto cropped = cropContactPolygon(triangle, bounds);
    const auto croppedArea = twiceContactAreaVector(cropped);
    if (croppedArea == ExactPosition{}) {
        return {};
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
        auto overlap = intersectContactPolygon(cropped, cover);
        const auto overlapArea = twiceContactAreaVector(overlap);
        if (overlapArea == ExactPosition{}) {
            continue;
        }
        if (auto appended =
                appendPatch(reading, std::move(overlap), overlapArea, other, normal, outward, retainExactGeometry);
            !appended) {
            return appended;
        }
        // The clipped convex overlap is contained in the crop. Equal exact area leaves no exposed area.
        if (overlapArea == croppedArea) {
            exposed.clear();
            continue;
        }
        std::vector<ContactPolygon> remainder;
        for (const auto& piece : exposed) {
            subtractContactPolygon(piece, cover, remainder);
        }
        exposed = std::move(remainder);
    }
    for (auto& piece : exposed) {
        const auto twiceArea = twiceContactAreaVector(piece);
        if (auto appended =
                appendPatch(reading, std::move(piece), twiceArea, std::nullopt, normal, outward, retainExactGeometry);
            !appended) {
            return appended;
        }
    }
    return {};
}

std::expected<MatterContactReading, std::string> readContacts(const MatterView& view, std::uint32_t point,
                                                              SpaceBox region, bool retainExactGeometry) {
    if (!view || !view->fields || point >= view->fields->extents.size() || !validCrop(region)) {
        return std::unexpected("matter contact requires a committed owner and finite ordered bounds");
    }
    MatterContactReading reading{view->fields, point, {}};
    const auto& corners = view->fields->extents[point].cornersMeters;
    for (std::size_t index = 0; index < corners.size(); ++index) {
        const FaceCorners face{corners[(index + 1) % corners.size()], corners[(index + 2) % corners.size()],
                               corners[(index + 3) % corners.size()]};
        if (auto appended = appendFace(reading, *view, face, corners[index], region, retainExactGeometry); !appended) {
            return std::unexpected(std::move(appended.error()));
        }
    }
    return reading;
}
} // namespace

std::expected<MatterContactReading, std::string> readMatterContacts(const MatterView& view, std::uint32_t point,
                                                                    SpaceBox region) {
    return readContacts(view, point, region, false);
}

std::expected<MatterContactReading, std::string> readMatterContactsWithExactCentroids(const MatterView& view,
                                                                                      std::uint32_t point,
                                                                                      SpaceBox region) {
    return readContacts(view, point, region, true);
}
} // namespace derivean::world
