#include "motion-contact/fn/OpeningFace.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-contact/fn/ClosedContacts.hpp"

namespace derivean::simulation::motion {
std::optional<OpeningFace> openingFace(const ContactPatch& patch, const SlidingSurface& surface,
                                       std::span<const CornerVectors> velocities, double uncertainty) {
    // When the zero set of the affine normal rate is an edge of one face, its
    // other vertex has the entire opening rate divided by its barycentric weight.
    for (std::size_t side = 0; side < 2; ++side) {
        for (std::size_t corner = 0; corner < 4; ++corner) {
            if (corner == surface.oppositeCorners[side]) {
                continue;
            }
            unsigned active = 0;
            double magnitude = 0;
            bool matched = true;
            for (std::size_t site = 1; site < patch.rows.size(); ++site) {
                const auto& row = patch.rows[site];
                const auto speed = normalRate(patch.contact, row, velocities);
                const auto weight = std::abs(computeDotProduct(surface.normal, row[side][corner]));
                if (weight == 0 && std::abs(speed) <= uncertainty) {
                    ++active;
                } else if (weight > 0 && speed > uncertainty &&
                           (magnitude == 0 || std::abs(speed - weight * magnitude) <= uncertainty)) {
                    magnitude = speed / weight;
                } else {
                    matched = false;
                    break;
                }
            }
            if (matched && active >= 2 && magnitude > 0 && std::isfinite(magnitude)) {
                return OpeningFace{side, corner, side == 0 ? -magnitude : magnitude};
            }
        }
    }
    return std::nullopt;
}
} // namespace derivean::simulation::motion
