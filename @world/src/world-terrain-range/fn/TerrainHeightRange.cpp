#include "world-terrain-range/fn/TerrainHeightRange.hpp"

#include "world-lava/fn/LavaRelief.hpp"
#include "world-terrain-base/fn/InteriorBubble.hpp"
#include "world-terrain-base/fn/TerrainBase.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/RiftSection.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::world {
namespace {

// Each angular cut can move by projectionRoundoff * width. Allow that at both ends,
// and six more such budgets for the affine chart, normalization, panel ties and ratios
// (denominator >= 1/sqrt(3) up to ties). The same unit-ray margin covers frame dots.
constexpr double directionPadding = 8. * projectionRoundoff;

// Each interior ray is a positive combination of the corner rays. Normalizing a
// convex combination can only increase its distance from a plane through the origin
// when all corners lie beyond the same side of the strip.
bool outsideStrip(const std::array<Vector3Double, 4>& corners, Vector3Double axis, double halfSpan) noexcept {
    const double limit = halfSpan + directionPadding;
    const auto [lower, upper] = std::minmax({computeDotProduct(corners[0], axis), computeDotProduct(corners[1], axis),
                                             computeDotProduct(corners[2], axis), computeDotProduct(corners[3], axis)});
    return lower > limit || upper < -limit;
}

bool excludesRifts(const Terrain& terrain, std::uint32_t cell, const std::array<Vector3Double, 4>& corners) noexcept {
    for (const auto index : terrainRiftIndices(terrain, cell)) {
        const auto& rift = terrain.rifts[index];
        const auto& axes = rift.frame.axes;
        // |strike| <= |sin(atan2(strike, outward))| <= |atan2(strike, outward)| for a unit ray.
        // This necessary condition remains conservative across the angle cut.
        if (!outsideStrip(corners, axes[0], riftHalfWidthMeters(rift) / terrain.radiusMeters) &&
            !outsideStrip(corners, axes[1], rift.halfLengthMeters / terrain.radiusMeters)) {
            return false;
        }
    }
    return true;
}

double farthestFromCenter(double lower, double upper) noexcept {
    return 0.5 - lower > upper - 0.5 ? lower : upper;
}

} // namespace

std::optional<TerrainHeightRange> terrainHeightRange(const Terrain& terrain,
                                                     const std::array<Vector3Double, 4>& corners,
                                                     std::uint32_t& commonCell) noexcept {
    const auto width = terrain.base.panelWidth;
    const auto invalidCell = surfaceCellCount(width);
    commonCell = invalidCell;
    auto cell = invalidCell;
    double left = 1., right = 0., bottom = 1., top = 0.;
    // The outward denominator is positive on one panel. Both tangent ratios are
    // weighted averages of the corner ratios (Boyd and Vandenberghe, Convex Optimization,
    // p. 40, perspective of a segment). angularIndex is monotone.
    for (const auto corner : corners) {
        double across{}, up{};
        const auto owner = locateTerrainPatch(width, corner, across, up);
        if (owner == invalidCell || (cell != invalidCell && cell != owner)) {
            return {};
        }
        cell = owner;
        left = std::min(left, across);
        right = std::max(right, across);
        bottom = std::min(bottom, up);
        top = std::max(top, up);
    }
    commonCell = cell;
    const double padding = directionPadding * width;
    left -= padding;
    right += padding;
    bottom -= padding;
    top += padding;
    // The entire lobe can lie inside the hull without reaching a single corner.
    if (left <= 0. || right >= 1. || bottom <= 0. || top >= 1. || !excludesRifts(terrain, cell, corners) ||
        (!terrain.lava.lobes.empty() && !excludesLava(terrain.lava, cell, terrain.radiusMeters, corners))) {
        return {};
    }
    if (terrain.base.patches.empty()) {
        return TerrainHeightRange{0., 0.};
    }

    const auto& patch = terrain.base.patches[cell];
    const auto [minimum, maximum] =
        std::minmax({interpolateTerrainCorners(patch, left, bottom), interpolateTerrainCorners(patch, right, bottom),
                     interpolateTerrainCorners(patch, left, top), interpolateTerrainCorners(patch, right, top)});
    // The bilinear extrema occur at rectangle corners. The bubble increases
    // towards the centre along either axis, even across a centre line.
    const double smallest = interiorBubble(farthestFromCenter(left, right), farthestFromCenter(bottom, top));
    const double largest = interiorBubble(std::clamp(0.5, left, right), std::clamp(0.5, bottom, top));
    const auto [lowerCorrection, upperCorrection] =
        std::minmax({smallest * patch.correctionMeters, largest * patch.correctionMeters});

    // Scale by inputs to cover cancellation in the two linear blends and signed bubble.
    // Use the near-surface branch of radialHeightMeters only. In radius units |h| < 1/60,
    // so the initial Newton error is below 3e-4. Each iteration bounds the next error by
    // 1.1 times its square, below 2e-28 after three. Allow 128 binary64 epsilons of the
    // larger input scale on each side of the inverse for arithmetic roundoff.
    const double radius = terrain.radiusMeters;
    double scale = std::max(radius, std::abs(patch.correctionMeters));
    for (double value : patch.cornerThicknessMeters) {
        scale = std::max(scale, std::abs(value));
    }
    const double roundoff = 8. * projectionRoundoff * scale;
    const double lower = minimum + lowerCorrection - roundoff;
    const double upper = maximum + upperCorrection + roundoff;
    if (!(lower >= -radius / 64. && lower <= upper && upper <= radius / 64.)) {
        return {};
    }
    return TerrainHeightRange{radialHeightMeters(radius, lower) - roundoff,
                              radialHeightMeters(radius, upper) + roundoff};
}

} // namespace derivean::world
