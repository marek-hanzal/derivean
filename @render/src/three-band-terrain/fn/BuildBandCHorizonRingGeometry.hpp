#pragma once

#include "horizon-envelope-pyramid/schema/HorizonEnvelopePyramid.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "three-band-terrain/schema/HorizonRingGpuVertex.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::world {

// Built Band C (65.5..262.1 km) curved spherical horizon ring payload plus its resident ridge-preserving pyramid.
struct BuiltBandCHorizonRingPayload {
    glm::dvec2 centerOriginChartMeters{0.0, 0.0};
    double innerHalfExtentMeters = 0.0;
    double outerHalfExtentMeters = 0.0;
    engine::horizonEnvelopePyramid::HorizonEnvelopePyramid pyramid{};
    std::vector<HorizonRingGpuVertex> vertices;
    std::vector<std::uint32_t> triangleIndices;
    std::uint32_t ringSurfaceVertexCount = 0U;
    std::uint32_t perimeterVertexCount = 0U;
    double maximumRingElevationMeters = 0.0;
    bool valid = false;
};

// Snaps observerChartMeters to the nearest power-of-two Band C anchor stride so inner (65,536 m) and outer (262,144 m)
// square seams align cleanly to static surface quadtree chunks with zero straddling tiles.
[[nodiscard]] glm::dvec2 snapBandCHorizonRingCenterMeters(glm::dvec2 observerChartMeters) noexcept;

// Builds the Band C ridge-and-scarp-preserving HorizonEnvelopePyramid and watertight CurvedHorizonRingMesh across
// 65.5..262.1 km with live bolide/seismic relief sampling, pinned inner/outer seams, downward sealing skirts, and
// precomputed directional distant-ridge shadow visibility.
[[nodiscard]] BuiltBandCHorizonRingPayload buildBandCHorizonRingGeometry(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceRelief& relief,
    double planetRadiusMeters, glm::dvec2 centerOriginChartMeters, glm::dvec3 solarDirectionChartUnit,
    core::WorkQueue* workQueue = nullptr, double innerHalfExtentMeters = 0.0, double outerHalfExtentMeters = 0.0);

// Recomputes distant-ridge directional shadow visibility across the resident Band C ring vertices and skirt bottoms in
// sub-millisecond time when the solar direction rotates during DayTime without rebuilding the pyramid.
void refreshBandCHorizonSolarShadows(BuiltBandCHorizonRingPayload& payload, glm::dvec3 solarDirectionChartUnit,
                                     core::WorkQueue* workQueue = nullptr);

} // namespace derivean::render::world
