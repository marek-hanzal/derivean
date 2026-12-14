#include "planet-restoration/fn/ArchivedLayout.hpp"
#include "hydrostatic-geometry/fn/ShellSurface.hpp"
#include "planet-motion/fn/MotionLayout.hpp"
#include "planet-restoration/fn/PartitionedSupports.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include "planet-run/fn/PlanetDerivation.hpp"
#include <algorithm>
#include <array>
#include <format>
#include <map>
#include <set>

namespace derivean::engine::planetRestoration {
namespace {
constexpr std::size_t layerCount = 4;
constexpr std::size_t supportsPerFace = 1 + 3 * (layerCount - 1);
using Vertex = std::array<double, 3>;

Vertex key(world::Vector3Double point) {
    return {point.coordinateX, point.coordinateY, point.coordinateZ};
}

std::expected<void, std::string> checkOrigin(std::span<const world::MaterialVolume> supports) {
    const auto& counts = planetRun::initialPointCounts;
    const auto resolution = std::ranges::find(counts, supports.size());
    if (resolution == counts.end()) {
        return std::unexpected("Unknown S07 starting mesh");
    }
    // Use S06 directions only as vertex identities. Neither distances nor directions constrain
    // the relaxed S07 positions, and no generated coordinate enters the restored inventory.
    const auto faces = simulation::hydrostatic::unitShellSurface(static_cast<unsigned>(resolution - counts.begin()));
    if (faces.size() * supportsPerFace != supports.size()) {
        return std::unexpected("S07 starting mesh has the wrong number of faces");
    }
    std::set<Vertex> occupied{Vertex{}};
    std::array<std::map<Vertex, Vertex>, layerCount> vertices;
    for (std::size_t face = 0; face < faces.size(); ++face) {
        const auto& central = supports[face].cornersMeters;
        if (central.front() != world::Vector3Double{}) {
            return std::unexpected(std::format("Missing S07 central vertex at point {}", face));
        }
        simulation::hydrostatic::ShellFace boundary{central[1], central[2], central[3]};
        for (std::size_t layer = 0; layer < layerCount; ++layer) {
            if (layer > 0) {
                // Three successive windows of (a, b, c, A, B, C) connect one inner face to the next.
                const auto first = faces.size() + 3 * ((layer - 1) * faces.size() + face);
                for (std::size_t part = 0; part < 3; ++part) {
                    const auto& corners = supports[first + part].cornersMeters;
                    if (!std::equal(boundary.begin(), boundary.end(), corners.begin())) {
                        return std::unexpected(std::format("Inconsistent S07 shared vertex at point {}", first + part));
                    }
                    boundary = {boundary[1], boundary[2], corners.back()};
                }
            }
            for (std::size_t slot = 0; slot < boundary.size(); ++slot) {
                const auto position = key(boundary[slot]);
                const auto [entry, added] = vertices[layer].try_emplace(key(faces[face][slot]), position);
                if (entry->second != position || (added && !occupied.insert(position).second)) {
                    return std::unexpected(
                        std::format("Inconsistent S07 shared vertex at layer {} face {} corner {}", layer, face, slot));
                }
            }
        }
    }
    return {};
}
} // namespace

std::expected<world::SpatialLayout, std::string> archivedLayout(const world::MaterialFields& fields,
                                                                std::span<const std::size_t> layers,
                                                                std::size_t initialPointCount) {
    if (initialPointCount < supportsPerFace || fields.extents.empty() || layers.size() != fields.extents.size()) {
        return std::unexpected("Incomplete S01 points or layer references");
    }
    for (std::size_t owner = 0; owner < layers.size(); ++owner) {
        if (layers[owner] >= layerCount) {
            return std::unexpected(std::format("Invalid S09 layer {} reference at point {}", layers[owner], owner));
        }
    }
    const auto maximumPoints = planetRun::planetRefinementLimits(initialPointCount).matter.maximumResultPoints;
    if (fields.extents.size() < initialPointCount || fields.extents.size() > maximumPoints ||
        (fields.revision == 1 && fields.extents.size() != initialPointCount)) {
        return std::unexpected(std::format("Planet has {} actual tetrahedra for {} initial supports",
                                           fields.extents.size(), initialPointCount));
    }
    // S06 emits one central tetrahedron and three per outer shell for each face. S09e retains
    // the first child at the original index. These labels survive motion even across radial bands.
    const std::size_t faceCount = initialPointCount / supportsPerFace;
    for (std::size_t owner = 0; owner < initialPointCount; ++owner) {
        const auto expected = (owner / faceCount + 2) / 3;
        if (layers[owner] != expected) {
            return std::unexpected(
                std::format("S09 layer {} reference at point {} disagrees with its S08 support", layers[owner], owner));
        }
    }
    if (fields.revision == 1) {
        if (auto valid = checkOrigin(fields.extents); !valid) {
            return std::unexpected(std::move(valid.error()));
        }
    } else if (auto valid = checkPartition(fields, layers, initialPointCount); !valid) {
        return std::unexpected(std::move(valid.error()));
    }
    auto layout = simulation::motion::motionLayout(fields.extents);
    if (!layout) {
        return std::unexpected(std::move(layout.error().reason));
    }
    return *layout;
}
} // namespace derivean::engine::planetRestoration
