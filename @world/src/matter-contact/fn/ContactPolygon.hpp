#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "matter-section/fn/ClipExactPolygon.hpp"
#include "world-vector/schema/Vector3Double.hpp"
#include <array>
#include <vector>

namespace derivean::world {
using FacePosition = std::array<FaceRational, 3>;
using ContactPolygon = std::vector<FacePosition>;
using ContactTriangle = std::array<FacePosition, 3>;

[[nodiscard]] FacePosition exactFacePosition(Vector3Double position);
[[nodiscard]] Vector3Double roundFacePosition(const FacePosition& position);
[[nodiscard]] FacePosition faceDifference(const FacePosition& first, const FacePosition& second);
[[nodiscard]] FacePosition faceCrossProduct(const FacePosition& first, const FacePosition& second);
[[nodiscard]] FaceRational faceDotProduct(const FacePosition& first, const FacePosition& second);
[[nodiscard]] ContactPolygon cropContactPolygon(const ContactTriangle& triangle, SpaceBox box);
[[nodiscard]] FacePosition twiceContactAreaVector(const ContactPolygon& polygon);
[[nodiscard]] FacePosition contactCentroid(const ContactPolygon& polygon, const FacePosition& twiceAreaVector);
[[nodiscard]] Vector3Double unitFaceNormal(const FacePosition& normal);
[[nodiscard]] ContactPolygon intersectContactPolygon(const ContactPolygon& source, const ContactTriangle& cover);
void subtractContactPolygon(const ContactPolygon& source, const ContactTriangle& cover,
                            std::vector<ContactPolygon>& exposed);
} // namespace derivean::world
