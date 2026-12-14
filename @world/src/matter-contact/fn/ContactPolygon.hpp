#pragma once
#include "material-geometry/schema/ExactPosition.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include <array>
#include <vector>

namespace derivean::world {
using ContactPolygon = std::vector<ExactPosition>;
using ContactTriangle = std::array<ExactPosition, 3>;

[[nodiscard]] ContactPolygon cropContactPolygon(const ContactTriangle& triangle, SpaceBox box);
[[nodiscard]] ExactPosition twiceContactAreaVector(const ContactPolygon& polygon);
[[nodiscard]] ExactPosition contactCentroid(const ContactPolygon& polygon, const ExactPosition& twiceAreaVector);
[[nodiscard]] ContactPolygon intersectContactPolygon(const ContactPolygon& source, const ContactTriangle& cover);
void subtractContactPolygon(const ContactPolygon& source, const ContactTriangle& cover,
                            std::vector<ContactPolygon>& exposed);
} // namespace derivean::world
