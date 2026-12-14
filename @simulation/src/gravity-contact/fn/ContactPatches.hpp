#pragma once
#include "gravity-contact/schema/ContactPatch.hpp"
#include "gravity-contact/schema/PlateGeometry.hpp"
#include "gravity-interaction/schema/GravityBody.hpp"
#include <optional>
#include <vector>

namespace derivean::simulation::gravity {
[[nodiscard]] std::optional<PlateGeometry> plateGeometry(const GravityBody& body);
[[nodiscard]] std::vector<ContactPatch> contactPatches(const GravityBody& target, const GravityBody& source,
                                                       world::Vector3Double direction);
} // namespace derivean::simulation::gravity
