#include "matter-section/fn/ReadExactSection.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "material-geometry/schema/ExactPosition.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-section/fn/ClipExactPolygon.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "matter-section/fn/ReadSectionTrace.hpp"
#include "matter-section/fn/RoundFaceRoot.hpp"
#include "matter-section/schema/SectionPrecision.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::world {
namespace {
using ExactSectionCoordinate = std::array<FaceRational, 2>;
using ExactSectionPolygon = std::vector<ExactSectionCoordinate>;

struct SectionFrame {
    ExactPosition origin;
    ExactPosition horizontal;
    ExactPosition vertical;
    ExactPosition normal;
};

SectionFrame exactFrame(const SectionPlane& plane) {
    auto horizontal = exactPlanePosition(plane.horizontalSpanMeters);
    auto vertical = exactPlanePosition(plane.verticalSpanMeters);
    auto normal = faceCrossProduct(horizontal, vertical);
    return {exactPlanePosition(plane.originMeters), std::move(horizontal), std::move(vertical), std::move(normal)};
}

bool finitePlane(const SectionPlane& plane) {
    return finitePosition(plane.originMeters) && finitePosition(plane.horizontalSpanMeters) &&
           finitePosition(plane.verticalSpanMeters);
}

ExactPosition exactSectionPosition(const SectionFrame& frame, const ExactSectionCoordinate& coordinate) {
    ExactPosition position;
    for (std::size_t axis = 0; axis < position.size(); ++axis) {
        position[axis] =
            frame.origin[axis] + coordinate[0] * frame.horizontal[axis] + coordinate[1] * frame.vertical[axis];
    }
    return position;
}

template <typename Visit>
bool visitSectionInequalities(const MaterialVolume& volume, const SectionFrame& frame, const Visit& visit) {
    std::array<ExactPosition, 4> corners;
    std::ranges::transform(volume.cornersMeters, corners.begin(), exactPlanePosition);
    for (std::size_t index = 0; index < corners.size(); ++index) {
        const auto& anchor = corners[(index + 1) % corners.size()];
        const auto normal = faceCrossProduct(faceDifference(corners[(index + 2) % corners.size()], anchor),
                                             faceDifference(corners[(index + 3) % corners.size()], anchor));
        const int inward = faceDotProduct(normal, faceDifference(corners[index], anchor)).sign();
        const FaceRational offset = inward * faceDotProduct(normal, faceDifference(frame.origin, anchor));
        const FaceRational horizontal = inward * faceDotProduct(normal, frame.horizontal);
        const FaceRational vertical = inward * faceDotProduct(normal, frame.vertical);
        const FaceRational side = inward * faceDotProduct(normal, frame.normal);
        if (!visit(offset, horizontal, vertical, side)) {
            return false;
        }
    }
    return true;
}

bool selectedHalfSpace(const FaceRational& offset, const FaceRational& side, bool positiveSide) {
    return offset > 0 || (offset == 0 && (side > 0) == positiveSide);
}

FaceRational sectionDeterminant(const ExactSectionCoordinate& origin, const ExactSectionCoordinate& first,
                                const ExactSectionCoordinate& second) {
    return (first[0] - origin[0]) * (second[1] - origin[1]) - (first[1] - origin[1]) * (second[0] - origin[0]);
}

bool appendExactPatch(SectionReading& reading, const SectionFrame& frame, std::uint32_t point) {
    ExactSectionPolygon polygon{{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    const auto& volume = reading.fields->extents[point];
    const bool hasFootprint = visitSectionInequalities(
        volume, frame, [&](const auto& offset, const auto& horizontal, const auto& vertical, const auto& side) {
            if (horizontal == 0 && vertical == 0) {
                return selectedHalfSpace(offset, side, reading.plane.positiveNormalSide);
            }
            polygon = clipExactPolygon(polygon, [&](const ExactSectionCoordinate& coordinate) {
                return offset + horizontal * coordinate[0] + vertical * coordinate[1];
            });
            return polygon.size() >= 3;
        });
    if (!hasFootprint) {
        return true;
    }
    FaceRational twiceArea = 0;
    for (std::size_t index = 2; index < polygon.size(); ++index) {
        twiceArea += sectionDeterminant(polygon.front(), polygon[index - 1], polygon[index]);
    }
    if (twiceArea == 0) {
        return true;
    }
    const double area = roundFaceRoot(twiceArea * twiceArea * faceDotProduct(frame.normal, frame.normal) / 4);
    if (!(area > 0) || !std::isfinite(area)) {
        return false;
    }
    SectionPatch patch{point, {}, area};
    patch.polygon.reserve(polygon.size());
    for (const auto& coordinate : polygon) {
        patch.polygon.push_back({roundRationalToBinary64(coordinate[0]), roundRationalToBinary64(coordinate[1])});
    }
    reading.patches.push_back(std::move(patch));
    return true;
}

bool containsLegacyPatch(const SectionPatch& patch, const ExactSectionCoordinate& coordinate) {
    int winding = 0;
    for (std::size_t index = 0; index < patch.polygon.size(); ++index) {
        const auto start = patch.polygon[index];
        const auto end = patch.polygon[(index + 1) % patch.polygon.size()];
        const ExactSectionCoordinate first{rationalCoordinate(start.horizontal), rationalCoordinate(start.vertical)};
        const ExactSectionCoordinate second{rationalCoordinate(end.horizontal), rationalCoordinate(end.vertical)};
        const auto direction = sectionDeterminant(first, second, coordinate);
        if (direction == 0 && coordinate[0] >= std::min(first[0], second[0]) &&
            coordinate[0] <= std::max(first[0], second[0]) && coordinate[1] >= std::min(first[1], second[1]) &&
            coordinate[1] <= std::max(first[1], second[1])) {
            return true;
        }
        if (first[1] <= coordinate[1] && second[1] > coordinate[1] && direction > 0) {
            ++winding;
        }
        if (second[1] <= coordinate[1] && first[1] > coordinate[1] && direction < 0) {
            --winding;
        }
    }
    return winding != 0;
}
} // namespace

std::expected<SectionReading, std::string> readExactSection(const MatterView& view, SectionPlane plane) {
    if (!view || !view->fields || !finitePlane(plane)) {
        return std::unexpected("section requires committed matter and finite plane parameters");
    }
    const auto frame = exactFrame(plane);
    if (frame.normal == ExactPosition{}) {
        return std::unexpected("section requires two independent spans");
    }
    constexpr std::array coordinates{SectionCoordinate{0, 0}, SectionCoordinate{1, 0}, SectionCoordinate{1, 1},
                                     SectionCoordinate{0, 1}};
    MaterialVolume rectangle;
    for (std::size_t index = 0; index < coordinates.size(); ++index) {
        const auto coordinate = coordinates[index];
        const auto corner =
            roundExactPosition(exactSectionPosition(frame, {coordinate.horizontal, coordinate.vertical}));
        if (!finitePosition(corner)) {
            return std::unexpected("non-finite section corner");
        }
        rectangle.cornersMeters[index] = corner;
    }
    SectionReading reading{view->fields, plane, {}, SectionPrecision::exactGeometry};
    for (const auto point : candidates(*view, closedIndexSearch(volumeBounds(rectangle)))) {
        if (!appendExactPatch(reading, frame, point)) {
            return std::unexpected("unrepresentable positive section area");
        }
    }
    return reading;
}

std::expected<MaterialFieldSample, std::string> readSectionTrace(const SectionReading& section, std::size_t patchIndex,
                                                                 SectionCoordinate coordinate) {
    if (!section.fields || patchIndex >= section.patches.size() || !finitePlane(section.plane) ||
        !(coordinate.horizontal >= 0 && coordinate.horizontal <= 1 && coordinate.vertical >= 0 &&
          coordinate.vertical <= 1)) {
        return std::unexpected("section trace requires a patch and finite coordinates inside the rectangle");
    }
    const auto& patch = section.patches[patchIndex];
    if (patch.point >= section.fields->extents.size()) {
        return std::unexpected("section trace requires a known owner");
    }
    const ExactSectionCoordinate exactCoordinate{rationalCoordinate(coordinate.horizontal),
                                                 rationalCoordinate(coordinate.vertical)};
    const auto frame = exactFrame(section.plane);
    if (frame.normal == ExactPosition{}) {
        return std::unexpected("section trace requires two independent spans");
    }
    const auto position = exactSectionPosition(frame, exactCoordinate);
    if (section.precision == SectionPrecision::roundedProjection) {
        if (!pointFieldGradients(*section.fields, patch.point).empty()) {
            return std::unexpected("affine section traces require exact section geometry");
        }
        if (!containsLegacyPatch(patch, exactCoordinate)) {
            return std::unexpected("section coordinate is outside the selected patch");
        }
        // The selected S01 side is uniform even within the rounded contact band.
        return sampleExactMaterialField(*section.fields, patch.point, position);
    }
    const auto& owner = section.fields->extents[patch.point];
    const bool contains = visitSectionInequalities(
        owner, frame, [&](const auto& offset, const auto& horizontal, const auto& vertical, const auto& side) {
            if (horizontal == 0 && vertical == 0) {
                return selectedHalfSpace(offset, side, section.plane.positiveNormalSide);
            }
            return offset + horizontal * exactCoordinate[0] + vertical * exactCoordinate[1] >= 0;
        });
    if (!contains) {
        return std::unexpected("section coordinate is outside the selected owner's exact support");
    }
    return sampleExactMaterialField(*section.fields, patch.point, position);
}
} // namespace derivean::world
