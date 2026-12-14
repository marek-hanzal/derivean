#include "hydrostatic-geometry/fn/HydrostaticGeometry.hpp"
#include "hydrostatic-geometry/constant/LayerVolumeTolerance.hpp"
#include "hydrostatic-geometry/fn/ShellSurface.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <algorithm>
#include <cmath>
#include <format>
#include <limits>
#include <stdexcept>

namespace derivean::simulation::hydrostatic {
namespace {
bool fitsPointIndices(std::size_t layerCount, unsigned surfaceRefinements) {
    std::size_t capacity = std::numeric_limits<std::uint32_t>::max() / 20;
    for (unsigned level = 0; level < surfaceRefinements && capacity > 0; ++level) {
        capacity /= 4;
    }
    return layerCount > 0 && layerCount <= (capacity + 2) / 3;
}

double unitPolyhedronVolume(std::span<const ShellFace> faces) {
    world::CompensatedSum volume;
    for (const auto& [first, second, third] : faces) {
        accumulate(volume, world::materialVolumeCubicMeters({{world::Vector3Double{}, first, second, third}}));
    }
    return combined(volume);
}

ShellFace scaled(const ShellFace& face, double scaleMeters) {
    return {scaleVector(face[0], scaleMeters), scaleVector(face[1], scaleMeters), scaleVector(face[2], scaleMeters)};
}

void measureSurface(HydrostaticGeometry& geometry, const ShellFace& face) {
    const auto [first, second, third] = face;
    // The nearest point on each acute face is the perpendicular projection of the origin.
    const auto normal = orientedAreaVector(subtractVectors(second, first), subtractVectors(third, first));
    const auto unitNormal =
        scaleVector(normal, 1 / std::hypot(normal.coordinateX, normal.coordinateY, normal.coordinateZ));
    geometry.minimumSurfaceRadiusMeters =
        std::min(geometry.minimumSurfaceRadiusMeters, std::abs(computeDotProduct(unitNormal, first)));
    for (const auto& vertex : face) {
        geometry.maximumSurfaceRadiusMeters =
            std::max(geometry.maximumSurfaceRadiusMeters, computeVectorLength(vertex));
    }
}

std::string appendLayer(HydrostaticGeometry& geometry, std::span<const ShellFace> faces,
                        std::span<const GeometryLayer> layers, std::size_t index, double innerMeters,
                        double outerMeters) {
    const auto& layer = layers[index];
    std::vector<world::ComponentMass> components(layer.components.begin(), layer.components.end());
    std::ranges::sort(components, {}, &world::ComponentMass::component);
    if (std::ranges::adjacent_find(components, {}, &world::ComponentMass::component) != components.end()) {
        return "duplicate component";
    }
    const double massKilograms = world::componentMassKilograms(components);
    if (!(massKilograms > 0) || !std::isfinite(massKilograms) || !std::isfinite(layer.internalEnergyJoules) ||
        std::ranges::any_of(components, [](auto component) {
            return component.kilograms < 0;
        })) {
        return "invalid shell inventory";
    }

    world::CompensatedSum occupied;
    const auto append = [&](world::MaterialVolume extent) {
        const double volume = materialVolumeCubicMeters(extent);
        accumulate(occupied, volume);
        const double fraction = volume / layer.volumeCubicMeters;
        if (!(fraction > 0 && fraction < 1)) {
            return false;
        }
        auto& point = geometry.points.emplace_back(extent, components, layer.internalEnergyJoules * fraction,
                                                   world::Vector3Double{});
        geometry.layerByPoint.push_back(index);
        for (auto& component : point.components) {
            if (component.kilograms > 0) {
                component.kilograms *= fraction;
                if (!std::isnormal(component.kilograms)) {
                    return false;
                }
            }
        }
        return layer.internalEnergyJoules == 0 || std::isnormal(point.internalEnergyJoules);
    };

    for (const auto& face : faces) {
        const auto outer = scaled(face, outerMeters);
        if (index + 1 == layers.size()) {
            measureSurface(geometry, outer);
        }
        const auto [first, second, third] = outer;
        // The global line order fixes the diagonal of every shared wall (docs/hydrostatic-geometry.md).
        if (index == 0) {
            if (!append({{world::Vector3Double{}, first, second, third}})) {
                return "unrepresentable central tetrahedron";
            }
        } else {
            const auto [innerFirst, innerSecond, innerThird] = scaled(face, innerMeters);
            if (!append({{innerFirst, innerSecond, innerThird, first}}) ||
                !append({{innerSecond, innerThird, first, second}}) || !append({{innerThird, first, second, third}})) {
                return "unrepresentable shell tetrahedron";
            }
        }
    }
    const double error = std::abs(combined(occupied) - layer.volumeCubicMeters) / layer.volumeCubicMeters;
    if (!(error <= relativeLayerVolumeTolerance)) {
        return std::format("relative volume error {:.17g} exceeds {:.17g} (occupied {:.17g} m³, requested {:.17g} m³)",
                           error, relativeLayerVolumeTolerance, combined(occupied), layer.volumeCubicMeters);
    }
    geometry.maximumRelativeLayerVolumeError = std::max(geometry.maximumRelativeLayerVolumeError, error);
    return {};
}

bool prepareLayout(HydrostaticGeometry& geometry, double emptyMarginMeters) {
    double widthMeters = 0;
    for (const auto& point : geometry.points) {
        const auto bounds = volumeBounds(point.extent);
        const auto span = subtractVectors(bounds.upperMeters, bounds.lowerMeters);
        widthMeters = std::max({widthMeters, span.coordinateX, span.coordinateY, span.coordinateZ});
    }
    const double limit = geometry.maximumSurfaceRadiusMeters + emptyMarginMeters;
    const world::SpaceBox coverage{{-limit, -limit, -limit}, {limit, limit, limit}};
    // At most two cells per axis in exact arithmetic. Allow a third for grid-plane rounding.
    geometry.layout = {coverage, widthMeters, 27 * geometry.points.size()};
    return validBox(coverage) && limit / widthMeters <= std::numeric_limits<std::int32_t>::max();
}
} // namespace

std::expected<HydrostaticGeometry, GeometryError> buildHydrostaticGeometry(std::span<const GeometryLayer> layers,
                                                                           unsigned surfaceRefinements,
                                                                           double emptyMarginMeters) try {
    if (!fitsPointIndices(layers.size(), surfaceRefinements)) {
        return std::unexpected(
            GeometryError{"hydrostatic geometry requires a nonempty mesh within S01 point capacity"});
    }
    if (!std::isfinite(emptyMarginMeters) || emptyMarginMeters < 0) {
        return std::unexpected(GeometryError{"invalid empty margin in meters"});
    }
    const auto faces = unitShellSurface(surfaceRefinements);
    const auto pointCount = faces.size() * (3 * layers.size() - 2);
    HydrostaticGeometry geometry{};
    geometry.minimumSurfaceRadiusMeters = std::numeric_limits<double>::infinity();
    geometry.points.reserve(pointCount);
    geometry.layerByPoint.reserve(pointCount);
    world::CompensatedSum enclosed;
    const double unitVolume = unitPolyhedronVolume(faces);
    double innerMeters = 0;
    for (std::size_t index = 0; index < layers.size(); ++index) {
        const double volume = layers[index].volumeCubicMeters;
        accumulate(enclosed, volume);
        const double outerMeters = std::cbrt(combined(enclosed) / unitVolume);
        if (!(volume > 0 && outerMeters > innerMeters) || !std::isfinite(outerMeters)) {
            return std::unexpected(GeometryError{
                std::format(
                    "invalid volume or unresolved radial separation ({:.17g} m³, inner {:.17g} m, outer {:.17g} m)",
                    volume, innerMeters, outerMeters),
                index});
        }
        if (auto reason = appendLayer(geometry, faces, layers, index, innerMeters, outerMeters); !reason.empty()) {
            return std::unexpected(GeometryError{std::move(reason), index});
        }
        innerMeters = outerMeters;
    }
    if (!prepareLayout(geometry, emptyMarginMeters)) {
        return std::unexpected(GeometryError{"hydrostatic mesh and margin exceed S01 coverage limits"});
    }
    return geometry;
} catch (const std::bad_alloc&) {
    return std::unexpected(GeometryError{"hydrostatic geometry allocation failed"});
} catch (const std::length_error&) {
    return std::unexpected(GeometryError{"hydrostatic geometry storage capacity exceeded"});
}
} // namespace derivean::simulation::hydrostatic
