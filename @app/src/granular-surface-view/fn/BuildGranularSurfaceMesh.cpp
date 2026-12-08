#include "granular-surface-view/fn/BuildGranularSurfaceMesh.hpp"

#include "granular-surface-lab/fn/MeasureAxialCellEast.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::application::ui {

namespace {

using simulation::granularSurfaceLab::AxialCell;

struct ProjectedColumn {
    std::array<Rml::Vector2f, 6> footprint;
    Rml::Vector2f center;
    std::size_t cellIndex;
};

void appendPanel(Rml::Mesh& mesh, std::span<const Rml::Vector2f> corners, Rml::ColourbPremultiplied color) {
    const auto firstVertex = static_cast<int>(mesh.vertices.size());
    for (const auto& corner : corners) {
        mesh.vertices.push_back({corner, color, {}});
    }
    for (int corner = 1; corner + 1 < static_cast<int>(corners.size()); ++corner) {
        mesh.indices.insert(mesh.indices.end(), {firstVertex, firstVertex + corner, firstVertex + corner + 1});
    }
}

[[nodiscard]] double neighboringElevation(std::span<const AxialCell> cells, std::span<const double> surfaceElevations,
    AxialCell cell, AxialCell offset, double outsideElevation) {
    const auto neighbor = std::ranges::find_if(cells, [=](AxialCell candidate) {
        return candidate.column == cell.column + offset.column && candidate.row == cell.row + offset.row;
    });
    return neighbor == cells.end() ? outsideElevation : surfaceElevations[static_cast<std::size_t>(neighbor - cells.begin())];
}

} // namespace

Rml::Mesh buildGranularSurfaceMesh(std::span<const AxialCell> cells, std::span<const double> bedElevationsMeters,
    std::span<const double> heightsMeters,
    double spacingMeters, double referenceHeightMeters, double azimuthRadians, Rml::Vector2f viewportPixels) {
    if (cells.empty() || cells.size() != heightsMeters.size() || cells.size() != bedElevationsMeters.size() ||
        viewportPixels.x <= 0.0f || viewportPixels.y <= 0.0f) {
        return {};
    }
    constexpr double elevationRadians = 32.0 * std::numbers::pi / 180.0;
    const double sineAzimuth = std::sin(azimuthRadians);
    const double cosineAzimuth = std::cos(azimuthRadians);
    const double sineElevation = std::sin(elevationRadians);
    const double cosineElevation = std::cos(elevationRadians);
    const double circumradius = spacingMeters / std::numbers::sqrt3;
    const auto rotate = [&](double east, double north) {
        return Rml::Vector2f{static_cast<float>(east * cosineAzimuth - north * sineAzimuth),
            static_cast<float>(east * sineAzimuth + north * cosineAzimuth)};
    };

    std::vector<ProjectedColumn> columns;
    std::vector<double> surfaceElevations;
    const double lowestBed = *std::ranges::min_element(bedElevationsMeters);
    double minimumHorizontal = std::numeric_limits<double>::infinity();
    double maximumHorizontal = -minimumHorizontal;
    double minimumVertical = minimumHorizontal;
    double maximumVertical = maximumHorizontal;
    for (std::size_t cellIndex = 0; cellIndex < cells.size(); ++cellIndex) {
        const auto [column, row] = cells[cellIndex];
        const double east = simulation::granularSurfaceLab::axialCellEastMeters(cells[cellIndex], spacingMeters);
        const double north = spacingMeters * (std::numbers::sqrt3 / 2.0) * row;
        const double bed = bedElevationsMeters[cellIndex];
        surfaceElevations.push_back(bed + heightsMeters[cellIndex]);
        // Frame the initial peak and allow the shoulders to grow within the same camera scale.
        const double envelopeHeight = column == 0 && row == 0 ? referenceHeightMeters : 0.5 * referenceHeightMeters;
        ProjectedColumn projected{{}, rotate(east, north), cellIndex};
        for (std::size_t corner = 0; corner < projected.footprint.size(); ++corner) {
            const double angle = (static_cast<double>(corner) + 0.5) * std::numbers::pi / 3.0;
            const auto location = rotate(east + circumradius * std::cos(angle), north + circumradius * std::sin(angle));
            projected.footprint[corner] = location;
            minimumHorizontal = std::min(minimumHorizontal, static_cast<double>(location.x));
            maximumHorizontal = std::max(maximumHorizontal, static_cast<double>(location.x));
            minimumVertical = std::min(minimumVertical, sineElevation * location.y -
                cosineElevation * (bed + std::max(envelopeHeight, heightsMeters[cellIndex])));
            maximumVertical = std::max(maximumVertical, sineElevation * location.y - cosineElevation * lowestBed);
        }
        columns.push_back(projected);
    }
    const double scale = 0.90 * std::min(viewportPixels.x / (maximumHorizontal - minimumHorizontal),
        viewportPixels.y / (maximumVertical - minimumVertical));
    const double horizontalCenter = std::midpoint(minimumHorizontal, maximumHorizontal);
    const double verticalCenter = std::midpoint(minimumVertical, maximumVertical);
    const auto project = [&](Rml::Vector2f location, double height) {
        return Rml::Vector2f{
            static_cast<float>(0.5 * viewportPixels.x + scale * (location.x - horizontalCenter)),
            static_cast<float>(0.5 * viewportPixels.y + scale * (sineElevation * location.y - cosineElevation * height - verticalCenter)),
        };
    };

    Rml::Mesh mesh;
    std::ranges::stable_sort(columns, {}, [](const ProjectedColumn& column) { return column.center.y; });
    constexpr std::array<AxialCell, 6> offsets{{{0, 1}, {-1, 1}, {-1, 0}, {0, -1}, {1, -1}, {1, 0}}};
    const std::array<Rml::ColourbPremultiplied, 6> faceColors{{
        {180, 122, 60, 255}, {159, 102, 48, 255}, {127, 80, 39, 255},
        {127, 80, 39, 255}, {143, 92, 45, 255}, {166, 110, 53, 255},
    }};
    constexpr float bedFootprintScale = 0.975f;
    const Rml::ColourbPremultiplied bedTop{64, 81, 102, 255};
    const Rml::ColourbPremultiplied bedWall{42, 55, 73, 255};
    const auto appendWall = [&](Rml::Vector2f first, Rml::Vector2f second, double bottom, double top,
        Rml::ColourbPremultiplied color) {
        const std::array wall{project(first, bottom), project(second, bottom), project(second, top), project(first, top)};
        appendPanel(mesh, wall, color);
    };
    // Draw both materials back to front, showing only the part of each wall above the adjacent surface.
    for (const auto& column : columns) {
        const double bed = bedElevationsMeters[column.cellIndex];
        const double top = surfaceElevations[column.cellIndex];
        const bool hasSand = heightsMeters[column.cellIndex] > 0.0;
        std::array<Rml::Vector2f, 6> surface;
        for (std::size_t side = 0; side < offsets.size(); ++side) {
            const auto first = column.footprint[side];
            const auto second = column.footprint[(side + 1) % offsets.size()];
            surface[side] = project(hasSand ? first : column.center + (first - column.center) * bedFootprintScale, top);
            if (0.5f * (first.y + second.y) <= column.center.y) {
                continue;
            }
            const double adjacent = neighboringElevation(cells, surfaceElevations, cells[column.cellIndex], offsets[side], lowestBed);
            if (bed > adjacent) {
                appendWall(first, second, adjacent, bed, bedWall);
            }
            if (hasSand && top > adjacent) {
                appendWall(first, second, std::max(bed, adjacent), top, faceColors[side]);
            }
        }
        appendPanel(mesh, surface, hasSand ? Rml::ColourbPremultiplied{212, 161, 98, 255} : bedTop);
    }
    return mesh;
}

} // namespace derivean::application::ui
