#include "section/fn/ProjectGravity.hpp"
#include "gravity/fn/Gravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "section/fn/OrthographicFrame.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace derivean::render {
namespace {
using world::computeDotProduct;
using world::scaleVector;
using world::Vector3Double;

std::expected<Vector3Double, std::string> arrowMeters(const ThermalProjection& projection, const GravityProbe& probe,
                                                      double scaleSecondsSquared) {
    if (!probe.field || !projection.fields || probe.field->fields != projection.fields) {
        return std::unexpected("gravity probe must use the exact projected material fields");
    }
    const auto offset = scaleVector(probe.sample.accelerationMetersPerSecondSquared, scaleSecondsSquared);
    if (!(scaleSecondsSquared > 0) || !world::finitePosition(offset)) {
        return std::unexpected("gravity arrow needs a finite positive scale and representable length");
    }
    return offset;
}

// sectionPosition rounds the final addition to the stored origin on each planet axis.
// Only the part of that rounding interval parallel to the normal can change plane distance.
double planeDistanceToleranceMeters(Vector3Double position, Vector3Double relative, Vector3Double unitNormal) {
    const auto contribution = [](double coordinate, double normalComponent) {
        if (normalComponent == 0) {
            return 0.0;
        }
        const double magnitude = std::abs(coordinate);
        const double spacing = std::nextafter(magnitude, std::numeric_limits<double>::infinity()) - magnitude;
        return 0.5 * spacing * std::abs(normalComponent);
    };
    return contribution(position.coordinateX, unitNormal.coordinateX) +
           contribution(position.coordinateY, unitNormal.coordinateY) +
           contribution(position.coordinateZ, unitNormal.coordinateZ) +
           32 * std::numeric_limits<double>::epsilon() * world::computeVectorLength(relative);
}

// Coordinates within the viewport, in pixels down from the top left. The arrow head and shaft share
// one depth gradient along the projected acceleration. The circular probe stays at its own depth.
template <typename Append>
bool drawArrow(double column, double row, double depth, double across, double down, double depthChange, Append append) {
    constexpr SDL_FColor arrow{118.0f / 255, 221.0f / 255, 203.0f / 255, 1};
    constexpr SDL_FColor marker{1, 1, 1, 1};
    const double length = std::hypot(across, down);
    if (!std::isfinite(length)) {
        return false;
    }
    if (length >= 1) {
        const double horizontal = across / length;
        const double vertical = down / length;
        const auto vertex = [&](double distance, double side) {
            return append(column + distance * horizontal - side * vertical,
                          row + distance * vertical + side * horizontal, depth + (distance / length) * depthChange,
                          arrow);
        };
        const double headLength = std::min(16.0, length * 0.4);
        const double shoulder = length - headLength;
        const double halfWidth = headLength * 0.18;
        const double start = std::min(5.0, shoulder);
        if (!vertex(start, halfWidth) || !vertex(start, -halfWidth) || !vertex(shoulder, halfWidth) ||
            !vertex(shoulder, halfWidth) || !vertex(start, -halfWidth) || !vertex(shoulder, -halfWidth) ||
            !vertex(shoulder, headLength * 0.6) || !vertex(shoulder, -headLength * 0.6) || !vertex(length, 0)) {
            return false;
        }
    }
    constexpr int segments = 24;
    const auto rim = [&](int index) {
        const double angle = 2 * std::numbers::pi * index / segments;
        return append(column + 6 * std::cos(angle), row + 6 * std::sin(angle), depth, marker);
    };
    for (int index = 0; index < segments; ++index) {
        if (!append(column, row, depth, marker) || !rim(index) || !rim(index + 1)) {
            return false;
        }
    }
    return true;
}
} // namespace

std::expected<GravityProbe, std::string> readGravityProbe(const simulation::gravity::GravityView& field,
                                                          Vector3Double positionMeters) {
    const auto sample = simulation::gravity::gravityAt(field, positionMeters);
    if (!sample) {
        return std::unexpected(sample.error());
    }
    const auto& [horizontal, vertical, axial] = sample->accelerationMetersPerSecondSquared;
    const double magnitude = std::hypot(horizontal, vertical, axial);
    if (!std::isfinite(magnitude)) {
        return std::unexpected("gravity magnitude outside representable range");
    }
    return GravityProbe{field, positionMeters, *sample, magnitude};
}

std::expected<OpaqueSurface, std::string> projectGravitySurface(const ThermalProjection& projection,
                                                                const ThermalLighting& lighting,
                                                                const OrthographicView& view, SDL_Rect viewport,
                                                                const GravityProbe& probe,
                                                                double arrowScaleSecondsSquared) {
    const auto offset = arrowMeters(projection, probe, arrowScaleSecondsSquared);
    if (!offset) {
        return std::unexpected(offset.error());
    }
    auto surface = projectThermalSurface(projection, lighting, view, viewport);
    if (!surface) {
        return surface;
    }
    const auto frame = orthographicFrame(view, viewport);
    if (!frame) {
        return std::unexpected(frame.error());
    }
    const auto relative = world::subtractVectors(probe.positionMeters, view.centerMeters);
    const double halfWidth = viewport.w * 0.5;
    const double halfHeight = viewport.h * 0.5;
    const auto append = [&](double column, double row, double depth, SDL_FColor color) {
        const double horizontal = column / halfWidth - 1;
        const double vertical = 1 - row / halfHeight;
        constexpr double limit = std::numeric_limits<float>::max();
        if (!(std::abs(horizontal) <= limit && std::abs(vertical) <= limit && std::abs(depth) <= limit)) {
            return false;
        }
        surface->triangles.push_back(
            {{static_cast<float>(horizontal), static_cast<float>(vertical), static_cast<float>(depth)}, color});
        return true;
    };
    if (!drawArrow(halfWidth * (1 + computeDotProduct(relative, frame->horizontal)),
                   halfHeight * (1 - computeDotProduct(relative, frame->vertical)),
                   0.5 - computeDotProduct(relative, frame->depth),
                   halfWidth * computeDotProduct(*offset, frame->horizontal),
                   -halfHeight * computeDotProduct(*offset, frame->vertical), -computeDotProduct(*offset, frame->depth),
                   append)) {
        return std::unexpected("gravity arrow outside representable clip coordinates");
    }
    return surface;
}

std::expected<std::vector<SDL_Vertex>, std::string> projectGravitySection(const ThermalProjection& projection,
                                                                          const ThermalLighting& lighting,
                                                                          const world::SectionReading& section,
                                                                          SDL_Rect viewport, const GravityProbe& probe,
                                                                          double arrowScaleSecondsSquared) {
    const auto offset = arrowMeters(projection, probe, arrowScaleSecondsSquared);
    if (!offset) {
        return std::unexpected(offset.error());
    }
    auto vertices = projectThermalSection(projection, lighting, section,
                                          {static_cast<float>(viewport.x), static_cast<float>(viewport.y),
                                           static_cast<float>(viewport.w), static_cast<float>(viewport.h)});
    if (!vertices) {
        return vertices;
    }
    const auto& plane = section.plane;
    const auto relative = world::subtractVectors(probe.positionMeters, plane.originMeters);
    const auto normal = world::orientedAreaVector(plane.horizontalSpanMeters, plane.verticalSpanMeters);
    const double area = world::computeVectorLength(normal);
    const auto unitNormal = scaleVector(normal, 1 / area);
    const double tolerance = planeDistanceToleranceMeters(probe.positionMeters, relative, unitNormal);
    if (!(std::abs(computeDotProduct(unitNormal, relative)) <= tolerance) || !std::isfinite(tolerance)) {
        return std::unexpected("gravity probe outside the section plane");
    }
    // Dual basis of the section, including skew spans. Drop the normal component only in the image.
    const auto horizontal =
        scaleVector(world::orientedAreaVector(plane.verticalSpanMeters, unitNormal), viewport.w / area);
    const auto down = scaleVector(world::orientedAreaVector(plane.horizontalSpanMeters, unitNormal), viewport.h / area);
    const auto append = [&](double column, double row, double, SDL_FColor color) {
        if (!(column >= 0 && column <= viewport.w && row >= 0 && row <= viewport.h)) {
            return false;
        }
        vertices->push_back(
            {{static_cast<float>(column + viewport.x), static_cast<float>(row + viewport.y)}, color, {}});
        return true;
    };
    if (!drawArrow(computeDotProduct(relative, horizontal), viewport.h + computeDotProduct(relative, down), 0,
                   computeDotProduct(*offset, horizontal), computeDotProduct(*offset, down), 0, append)) {
        return std::unexpected("gravity arrow outside the section viewport");
    }
    return vertices;
}
} // namespace derivean::render
