#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "surface-collision-tile/fn/InternalSurfaceCollisionTileHelpers.hpp"

#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/Shape/StaticCompoundShape.h>

#include <algorithm>
#include <cstddef>
#include <expected>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>

namespace derivean::engine::surfaceExplorer {
namespace {

void appendHorizontalQuad(JPH::TriangleList& triangles, float elevationMeters, float westMeters, float northMeters,
                          float eastMeters, float southMeters) {
    const JPH::Float3 northWest{westMeters, elevationMeters, northMeters};
    const JPH::Float3 southWest{westMeters, elevationMeters, southMeters};
    const JPH::Float3 southEast{eastMeters, elevationMeters, southMeters};
    const JPH::Float3 northEast{eastMeters, elevationMeters, northMeters};
    triangles.emplace_back(northWest, southWest, southEast);
    triangles.emplace_back(northWest, southEast, northEast);
}

void appendUniformTile(JPH::TriangleList& triangles, float elevationMeters) {
    // Match every 0.25 m perimeter vertex of a mixed continuous neighbor so Jolt welds flat seams cleanly.
    constexpr int width = detail::surfaceCollisionTileWidth;
    constexpr float cellMeters = detail::surfaceCollisionCellMeters;
    constexpr float sideMeters = static_cast<float>(width) * cellMeters;
    triangles.reserve(4U * static_cast<std::size_t>(width));
    const JPH::Float3 center{0.5f * sideMeters, elevationMeters, 0.5f * sideMeters};
    for (int cell = 0; cell < width; ++cell) {
        const float startMeters = static_cast<float>(cell) * cellMeters;
        const float endMeters = startMeters + cellMeters;
        triangles.emplace_back(center, JPH::Float3{0.0f, elevationMeters, startMeters},
                               JPH::Float3{0.0f, elevationMeters, endMeters});
        triangles.emplace_back(center, JPH::Float3{startMeters, elevationMeters, sideMeters},
                               JPH::Float3{endMeters, elevationMeters, sideMeters});
        triangles.emplace_back(center, JPH::Float3{sideMeters, elevationMeters, endMeters},
                               JPH::Float3{sideMeters, elevationMeters, startMeters});
        triangles.emplace_back(center, JPH::Float3{endMeters, elevationMeters, 0.0f},
                               JPH::Float3{startMeters, elevationMeters, 0.0f});
    }
}

[[nodiscard]] std::expected<JPH::RefConst<JPH::Shape>, std::string> buildMeshExpected(
    const JPH::TriangleList& triangles) {
    const auto shape = JPH::MeshShapeSettings(triangles).Create();
    if (shape.HasError()) {
        return std::unexpected(std::string(shape.GetError()));
    }
    return shape.Get();
}

[[nodiscard]] JPH::RefConst<JPH::Shape> unwrapCollisionShapeOrThrow(
    std::expected<JPH::RefConst<JPH::Shape>, std::string> builtShape) {
    if (!builtShape.has_value()) {
        throw std::runtime_error(builtShape.error());
    }
    return std::move(builtShape.value());
}

} // namespace

namespace detail {

std::expected<JPH::RefConst<JPH::Shape>, std::string> tryBuildContinuousSurfaceCollisionTileShape(
    const SurfaceCollisionTileElevations& elevations) {
    constexpr int width = surfaceCollisionTileWidth;
    constexpr int verticesPerSide = surfaceCollisionTileVerticesPerSide;
    constexpr float cellMeters = surfaceCollisionCellMeters;
    JPH::VertexList vertices;
    JPH::IndexedTriangleList triangles;
    vertices.reserve(static_cast<std::size_t>(verticesPerSide) * static_cast<std::size_t>(verticesPerSide));
    triangles.reserve(2U * static_cast<std::size_t>(width) * static_cast<std::size_t>(width));

    for (int southGrid = 0; southGrid < verticesPerSide; ++southGrid) {
        const float southMeters = static_cast<float>(southGrid) * cellMeters;
        for (int eastGrid = 0; eastGrid < verticesPerSide; ++eastGrid) {
            const float eastMeters = static_cast<float>(eastGrid) * cellMeters;
            vertices.emplace_back(eastMeters,
                                  elevations[static_cast<std::size_t>(southGrid)][static_cast<std::size_t>(eastGrid)],
                                  southMeters);
        }
    }

    // Match render::world::buildSurfaceIndexGrid() diagonal split (SW-NE) and outward +Y winding identically.
    for (int row = 0; row < width; ++row) {
        for (int column = 0; column < width; ++column) {
            const auto corner = static_cast<JPH::uint32>(row * verticesPerSide + column);
            const auto nextRow = corner + static_cast<JPH::uint32>(verticesPerSide);
            triangles.emplace_back(corner, nextRow, corner + 1U);
            triangles.emplace_back(corner + 1U, nextRow, nextRow + 1U);
        }
    }

    const auto shape = JPH::MeshShapeSettings(vertices, triangles).Create();
    if (shape.HasError()) {
        return std::unexpected(std::string(shape.GetError()));
    }
    return shape.Get();
}

JPH::RefConst<JPH::Shape> buildContinuousSurfaceCollisionTileShape(const SurfaceCollisionTileElevations& elevations) {
    return unwrapCollisionShapeOrThrow(tryBuildContinuousSurfaceCollisionTileShape(elevations));
}

SurfaceCollisionTile finalizeSurfaceCollisionTile(const SurfaceCollisionTileElevations& elevations,
                                                  double minimumElevationMeters, double maximumElevationMeters) {
    if (maximumElevationMeters - minimumElevationMeters <= surfaceCollisionUniformToleranceMeters) {
        return static_cast<float>(0.5 * (minimumElevationMeters + maximumElevationMeters));
    }
    return buildContinuousSurfaceCollisionTileShape(elevations);
}

std::expected<JPH::RefConst<JPH::Shape>, std::string> tryBuildSingleSurfaceCollisionTileShape(
    const SurfaceCollisionTile& tile) {
    if (const auto* mesh = std::get_if<JPH::RefConst<JPH::Shape>>(&tile)) {
        return *mesh;
    }
    JPH::TriangleList triangles;
    appendUniformTile(triangles, std::get<float>(tile));
    return buildMeshExpected(triangles);
}

JPH::RefConst<JPH::Shape> buildSingleSurfaceCollisionTileShape(const SurfaceCollisionTile& tile) {
    return unwrapCollisionShapeOrThrow(tryBuildSingleSurfaceCollisionTileShape(tile));
}

} // namespace detail

std::expected<JPH::RefConst<JPH::Shape>, std::string> tryBuildSurfaceCollisionTile(const SurfaceExplorer& explorer,
                                                                                   const SurfaceRelief* relief,
                                                                                   double radiusMeters,
                                                                                   glm::ivec2 minimumCell) {
    try {
        return detail::tryBuildSingleSurfaceCollisionTileShape(
            readSurfaceCollisionTile(explorer, relief, radiusMeters, minimumCell));
    } catch (const std::runtime_error& error) {
        return std::unexpected(std::string(error.what()));
    }
}

JPH::RefConst<JPH::Shape> buildSurfaceCollisionTile(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                                    double radiusMeters, glm::ivec2 minimumCell) {
    return unwrapCollisionShapeOrThrow(tryBuildSurfaceCollisionTile(explorer, relief, radiusMeters, minimumCell));
}

std::expected<JPH::RefConst<JPH::Shape>, std::string> tryBuildSurfaceCollisionPatch(const SurfaceCollisionPatch& patch,
                                                                                    JPH::TempAllocator& allocator) {
    constexpr float sideMeters = smallestSurfaceChunkMeters;
    const auto& firstTile = patch.tiles.front().front();
    if (const auto* uniformElevationMeters = std::get_if<float>(&firstTile)) {
        const bool allUniformEqual = std::ranges::all_of(patch.tiles, [&](const auto& row) {
            return std::ranges::all_of(row, [&](const auto& tile) {
                return tile == firstTile;
            });
        });
        if (allUniformEqual) {
            constexpr float extentMeters = static_cast<float>(SurfaceCollisionPatch::width) * sideMeters;
            JPH::TriangleList triangles;
            appendHorizontalQuad(triangles, *uniformElevationMeters, 0.0f, 0.0f, extentMeters, extentMeters);
            return buildMeshExpected(triangles);
        }
    }

    JPH::StaticCompoundShapeSettings settings;
    for (int south = 0; south < SurfaceCollisionPatch::width; ++south) {
        for (int east = 0; east < SurfaceCollisionPatch::width; ++east) {
            auto tileShape = detail::tryBuildSingleSurfaceCollisionTileShape(
                patch.tiles[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)]);
            if (!tileShape.has_value()) {
                return std::unexpected(std::move(tileShape.error()));
            }
            settings.AddShape({static_cast<float>(east) * sideMeters, 0.0f, static_cast<float>(south) * sideMeters},
                              JPH::Quat::sIdentity(), tileShape.value());
        }
    }
    const auto shape = settings.Create(allocator);
    if (shape.HasError()) {
        return std::unexpected(std::string(shape.GetError()));
    }
    return shape.Get();
}

JPH::RefConst<JPH::Shape> buildSurfaceCollisionPatch(const SurfaceCollisionPatch& patch,
                                                     JPH::TempAllocator& allocator) {
    return unwrapCollisionShapeOrThrow(tryBuildSurfaceCollisionPatch(patch, allocator));
}

} // namespace derivean::engine::surfaceExplorer
