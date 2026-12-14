#include "planet-restoration/fn/RestoreInventory.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include <algorithm>
#include <array>
#include <format>

namespace derivean::engine::planetRestoration {
std::expected<void, std::string> checkShellMapping(std::span<const world::MaterialVolume> extents,
                                                   std::span<const std::size_t> layers, unsigned surfaceRefinements) {
    // The production graph retains the four-shell S09 partition. Each refinement splits a base face into four.
    constexpr std::size_t shellCount = 4;
    constexpr std::array<std::size_t, 3> faceCounts{20, 80, 320};
    constexpr std::size_t outerPointsPerFace = 3;
    if (surfaceRefinements >= faceCounts.size()) {
        return std::unexpected("Unsupported surface refinement for S09 shell mapping");
    }
    const auto faceCount = faceCounts[surfaceRefinements];
    const auto pointCount = faceCount * (1 + outerPointsPerFace * (shellCount - 1));
    if (extents.size() != pointCount || layers.size() != pointCount) {
        return std::unexpected(std::format("Surface refinement {} requires {} S01 points and shell references",
                                           surfaceRefinements, pointCount));
    }
    for (std::size_t face = 0; face < faceCount; ++face) {
        if (layers[face] != 0 || extents[face].cornersMeters.front() != world::Vector3Double{}) {
            return std::unexpected(std::format("Invalid central shell reference or origin at point {}", face));
        }
    }
    for (std::size_t shell = 1; shell < shellCount; ++shell) {
        const auto start = faceCount * (1 + outerPointsPerFace * (shell - 1));
        for (std::size_t face = 0; face < faceCount; ++face) {
            const auto point = start + outerPointsPerFace * face;
            if (layers[point] != shell || layers[point + 1] != shell || layers[point + 2] != shell) {
                return std::unexpected(
                    std::format("Invalid shell {} reference in S01 points beginning at {}", shell, point));
            }
            // The final three corners of the preceding face bound the adjoining shell on its inside.
            const auto previous = shell == 1 ? face : point - outerPointsPerFace * faceCount + 2;
            const auto& below = extents[previous].cornersMeters;
            const auto& inner = extents[point].cornersMeters;
            const auto& middle = extents[point + 1].cornersMeters;
            const auto& outer = extents[point + 2].cornersMeters;
            if (inner != std::array{below[1], below[2], below[3], inner[3]} ||
                middle != std::array{inner[1], inner[2], inner[3], middle[3]} ||
                outer != std::array{inner[2], inner[3], middle[3], outer[3]}) {
                return std::unexpected(std::format("Invalid shell {} face {} links in S01 point order", shell, face));
            }
        }
    }
    return {};
}

std::expected<world::MatterView, std::string> restoreInventory(const world::MaterialFields& fields) {
    if (world::hasMaterialFieldGradients(fields)) {
        return std::unexpected("Planet restoration cannot preserve spatial material gradients");
    }
    const auto pointCount = fields.extents.size();
    std::vector<world::MaterialPointInput> points;
    points.reserve(pointCount);
    double widthMeters = 0;
    double radiusMeters = 0;
    for (std::size_t point = 0; point < pointCount; ++point) {
        const auto& extent = fields.extents[point];
        const auto bounds = world::volumeBounds(extent);
        const auto width = subtractVectors(bounds.upperMeters, bounds.lowerMeters);
        widthMeters = std::max({widthMeters, width.coordinateX, width.coordinateY, width.coordinateZ});
        for (const auto& corner : extent.cornersMeters) {
            radiusMeters = std::max(radiusMeters, computeVectorLength(corner));
        }
        const auto components = world::pointComponents(fields, point);
        points.push_back({extent,
                          {components.begin(), components.end()},
                          fields.internalEnergyJoules[point],
                          fields.momentumKilogramMetersPerSecond[point]});
    }

    // The S09 index has zero empty margin and at most three references per axis per point.
    const world::SpaceBox coverage{{-radiusMeters, -radiusMeters, -radiusMeters},
                                   {radiusMeters, radiusMeters, radiusMeters}};
    const world::SpatialLayout layout{coverage, widthMeters, 27 * pointCount};
    // An archive has not passed the committed inventory's overlap check. makeMatterView checks all volumes together.
    return world::makeMatterView(points, fields.revision, layout);
}
} // namespace derivean::engine::planetRestoration
