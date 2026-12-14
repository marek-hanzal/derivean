#pragma once
#include "material-geometry/schema/MaterialVolume.hpp"
#include "moving-contact/schema/ContactAxis.hpp"
#include "moving-contact/schema/ContactInstant.hpp"
#include <expected>
#include <optional>
#include <string>

namespace derivean::world::moving {
// The complete linear path must be regular, even if its endpoint is a valid tetrahedron.
[[nodiscard]] bool preservesOrientation(const MaterialVolume& start, const MaterialVolume& end);

[[nodiscard]] std::expected<std::optional<ContactInstant>, std::string> sweptContact(const CornerPaths& paths,
                                                                                     bool commonComponent);
// Strict overlap at an infinitesimal positive time along the supplied corner rates.
[[nodiscard]] bool closesImmediately(const MaterialVolume& first, const MaterialVolume& second,
                                     const std::array<Vector3Double, 4>& firstRates,
                                     const std::array<Vector3Double, 4>& secondRates);
// Exact closed support, including zero-area contact. Never creates a pressure patch.
[[nodiscard]] std::optional<ContactInstant> touchingFeature(const MaterialVolume& first, const MaterialVolume& second);
} // namespace derivean::world::moving
