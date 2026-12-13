#include "world-terrain-base/fn/TerrainBase.hpp"

#include "world-terrain-base/fn/InteriorBubble.hpp"
#include "world-terrain-base/schema/TerrainStencil.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"

namespace derivean::world {
namespace {

double cornerThickness(const TerrainCorner& corner, std::span<const double> thicknesses) noexcept {
    const double first = thicknesses[corner.incidentCells[0]];
    double adjustment = 0.;
    for (unsigned index = 0; index < 3; ++index) {
        adjustment += corner.differenceWeights[index] * (thicknesses[corner.incidentCells[index + 1]] - first);
    }
    return first + adjustment;
}

bool boundHeights(TerrainBase& base, double radius, double minimumThickness, double maximumThickness) {
    // Allow binary64 roundoff in two linear interpolations, the bubble and the inverse radial map.
    const double padding = projectionRoundoff * std::max(std::abs(minimumThickness), std::abs(maximumThickness));
    if (!(minimumThickness - padding > -radius / 3.)) {
        return false;
    }
    base.minimumHeightMeters = radialHeightMeters(radius, minimumThickness - padding);
    base.maximumHeightMeters = radialHeightMeters(radius, maximumThickness + padding);
    return std::isfinite(base.minimumHeightMeters) && std::isfinite(base.maximumHeightMeters) &&
           base.minimumHeightMeters > -radius && base.minimumHeightMeters <= base.maximumHeightMeters;
}

} // namespace

std::optional<TerrainBase> buildTerrainBase(const WorldGrid& grid, const TerrainStencil& stencil,
                                            std::span<const double> surfaceDisplacementsMeters) {
    const auto width = grid.panelWidth;
    const auto count = grid.totalCellCount;
    const double radius = grid.planetRadiusMeters;
    if (!width || width > planetPanelWidth || count != surfaceCellCount(width) || width != stencil.panelWidth ||
        radius != stencil.planetRadiusMeters || stencil.cellCorners.size() != count ||
        stencil.corners.size() != count + 2 || stencil.panelCorrectionWeights.size() != width * width ||
        (!surfaceDisplacementsMeters.empty() && surfaceDisplacementsMeters.size() != count)) {
        return {};
    }
    TerrainBase base;
    base.panelWidth = width;
    if (surfaceDisplacementsMeters.empty()) {
        return base;
    }

    std::vector<double> thicknesses;
    thicknesses.reserve(count);
    for (double height : surfaceDisplacementsMeters) {
        const double thickness = equivalentHeightMeters(radius, height);
        if (!(height > -radius) || !std::isfinite(thickness)) {
            return {};
        }
        thicknesses.push_back(thickness);
    }
    std::vector<double> corners;
    corners.reserve(stencil.corners.size());
    for (const auto& corner : stencil.corners) {
        corners.push_back(cornerThickness(corner, thicknesses));
    }

    double minimumThickness = std::numeric_limits<double>::infinity();
    double maximumThickness = -minimumThickness;
    base.patches.reserve(count);
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        const auto& weights = stencil.panelCorrectionWeights[cell % (width * width)];
        TerrainPatch patch;
        // The four basis functions sum to one. Integrating differences enforces the cell's
        // signed volume exactly for constant fields and avoids subtracting two large integrals.
        for (unsigned index = 0; index < 4; ++index) {
            const double value = corners[stencil.cellCorners[cell][index]];
            patch.cornerThicknessMeters[index] = value;
            patch.correctionMeters += weights[index] * (thicknesses[cell] - value);
        }
        if (!std::isfinite(patch.correctionMeters)) {
            return {};
        }
        // Bilinear interpolation is convex and the interior bubble lies in [0,1].
        const auto [lower, upper] = std::ranges::minmax(patch.cornerThicknessMeters);
        minimumThickness = std::min(minimumThickness, lower + std::min(0., patch.correctionMeters));
        maximumThickness = std::max(maximumThickness, upper + std::max(0., patch.correctionMeters));
        base.patches.push_back(patch);
    }
    if (!boundHeights(base, radius, minimumThickness, maximumThickness)) {
        return {};
    }
    return base;
}

double terrainBaseThicknessMeters(const TerrainBase& base, Vector3Double direction, std::uint32_t& cellIndex) noexcept {
    double across{}, up{};
    cellIndex = locateTerrainPatch(base.panelWidth, direction, across, up);
    if (cellIndex == surfaceCellCount(base.panelWidth)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (base.patches.empty()) {
        return 0.;
    }
    const auto& patch = base.patches[cellIndex];
    return interpolateTerrainCorners(patch, across, up) + interiorBubble(across, up) * patch.correctionMeters;
}

} // namespace derivean::world
