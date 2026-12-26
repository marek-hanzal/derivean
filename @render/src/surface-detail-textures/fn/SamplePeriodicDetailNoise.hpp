#pragma once

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"
#include "surface-detail-textures/schema/PeriodicDetailVoronoiSample.hpp"
#include "surface-detail-textures/schema/PeriodicGradientLattice2d.hpp"
#include "surface-detail-textures/schema/PeriodicVoronoiLattice2d.hpp"
#include "surface-detail-textures/schema/SurfaceDetailHeightField.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::render::world {

// Pure periodic 2D gradient noise (Perlin 2002), exact-bisector Voronoi cellular distance (Worley 1996),
// and deterministic hash utilities (Jarzynski & Olano 2020 — see docs/credits.md).

[[nodiscard]] inline float smoothstepRange(float edgeLow, float edgeHigh, float inputValue) noexcept {
    const float span = edgeHigh - edgeLow;
    if (span <= 1.0e-6f) {
        return inputValue >= edgeHigh ? 1.0f : 0.0f;
    }
    const float normalized = std::clamp((inputValue - edgeLow) / span, 0.0f, 1.0f);
    return normalized * normalized * (3.0f - 2.0f * normalized);
}

template <typename EvaluateTexel> void evaluatePeriodicSurfaceDetailGrid(EvaluateTexel&& evaluateTexel) {
    constexpr float inverseExtent = 1.0f / static_cast<float>(surfaceDetailTextureWidthTexels);
    for (std::uint32_t rowY = 0U; rowY < surfaceDetailTextureHeightTexels; ++rowY) {
        const float normalizedY = (static_cast<float>(rowY) + 0.5f) * inverseExtent;
        const std::size_t rowOffset = static_cast<std::size_t>(rowY) * surfaceDetailTextureWidthTexels;
        for (std::uint32_t columnX = 0U; columnX < surfaceDetailTextureWidthTexels; ++columnX) {
            const float normalizedX = (static_cast<float>(columnX) + 0.5f) * inverseExtent;
            evaluateTexel(rowOffset + columnX, normalizedX, normalizedY);
        }
    }
}

[[nodiscard]] std::uint32_t hashSurfaceDetailKey(std::uint32_t keyValue) noexcept;

[[nodiscard]] float hashSurfaceDetailUnitFloat(std::uint32_t keyValue) noexcept;

[[nodiscard]] SurfaceDetailHeightField allocateSurfaceDetailHeightField(float normalReliefSlopeScale,
                                                                        float horizonHeightScaleTexels,
                                                                        float curvatureEdgeWearScale,
                                                                        bool preserveAbsoluteHeightRange = false);

[[nodiscard]] PeriodicGradientLattice2d buildPeriodicGradientLattice2d(int periodCellsX, int periodCellsY,
                                                                       std::uint32_t seedSalt);

[[nodiscard]] PeriodicVoronoiLattice2d buildPeriodicVoronoiLattice2d(int periodCellsX, int periodCellsY,
                                                                     float jitterStrength, std::uint32_t seedSalt);

// Returns signed periodic 2D gradient noise in approximately [-1.0, 1.0].
[[nodiscard]] float samplePeriodicGradientNoise2d(const PeriodicGradientLattice2d& lattice, float normalizedX,
                                                  float normalizedY) noexcept;

// Returns 3-octave periodic fractional Brownian motion in approximately [-1.0, 1.0].
[[nodiscard]] float samplePeriodicFractalNoise2d(float normalizedX, float normalizedY,
                                                 const PeriodicGradientLattice2d& octaveLow,
                                                 const PeriodicGradientLattice2d& octaveMiddle,
                                                 const PeriodicGradientLattice2d& octaveHigh) noexcept;

// Returns 3-octave periodic ridged multifractal noise in [0.0, 1.0] with sharp crests near 1.0.
[[nodiscard]] float samplePeriodicRidgedNoise2d(float normalizedX, float normalizedY,
                                                const PeriodicGradientLattice2d& octaveLow,
                                                const PeriodicGradientLattice2d& octaveMiddle,
                                                const PeriodicGradientLattice2d& octaveHigh) noexcept;

// Evaluates exact perpendicular bisector distance and nearest cell attributes on a periodic 2D Voronoi lattice.
[[nodiscard]] PeriodicDetailVoronoiSample samplePeriodicVoronoi2d(const PeriodicVoronoiLattice2d& lattice,
                                                                  float normalizedX, float normalizedY) noexcept;

} // namespace derivean::render::world
