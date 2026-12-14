#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-section/fn/ReadSection.hpp"
#include "planet-view/fn/Camera.hpp"
#include "planet-view/fn/PointValues.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <limits>

namespace derivean::engine::planetView {
namespace {
world::SectionPlane sectionPlane(const Camera& camera) {
    const auto horizontal = world::scaleVector(camera.right, camera.widthMeters);
    const auto vertical = world::scaleVector(camera.up, camera.heightMeters);
    // S01 assigns an exact face contact by the first nonzero normal coordinate.
    const auto normal = world::orientedAreaVector(horizontal, vertical);
    const double first = normal.coordinateX != 0   ? normal.coordinateX
                         : normal.coordinateY != 0 ? normal.coordinateY
                                                   : normal.coordinateZ;
    return {imagePosition(camera, 0, 1), horizontal, vertical, first > 0};
}

std::expected<void, std::string> placeMarker(const Source& source, const Selection& selection, Projection& projection) {
    const auto& camera = projection.camera;
    const auto relative = world::subtractVectors(selection.positionMeters, camera.centerMeters);
    if (!world::finitePosition(relative)) {
        return std::unexpected("planet selection requires finite coordinates");
    }
    const double horizontal = 0.5 + world::computeDotProduct(relative, camera.right) / camera.widthMeters;
    const double vertical = 0.5 - world::computeDotProduct(relative, camera.up) / camera.heightMeters;
    const double forward = world::computeDotProduct(relative, camera.towardCamera);
    if (!(horizontal >= 0 && horizontal <= 1 && vertical >= 0 && vertical <= 1 &&
          std::abs(forward) <= camera.depthMeters / 2)) {
        return {};
    }
    // Only the marker tolerates projection and back-projection roundoff. Never displace a material query.
    const double toleranceMeters = 128 * std::numeric_limits<double>::epsilon() * camera.depthMeters;
    if (projection.section) {
        if (std::abs(forward) > toleranceMeters) {
            return {};
        }
    } else {
        const auto ray = cameraRay(camera, horizontal, vertical);
        const auto reading = world::readSurfaceRay(source.matter, ray.originMeters, ray.direction);
        if (!reading) {
            return std::unexpected(reading.error());
        }
        if (!reading->crossings.empty() &&
            reading->crossings.front().distanceMeters + toleranceMeters < camera.depthMeters / 2 - forward) {
            return {};
        }
    }
    projection.marker = world::SectionCoordinate{horizontal, vertical};
    return {};
}
} // namespace

std::expected<Projection, std::string> project(const Source& source, const View& view, double aspectRatio) {
    auto camera = makeCamera(source, view, aspectRatio);
    if (!camera) {
        return std::unexpected(camera.error());
    }
    if (source.material.empty()) {
        return std::unexpected("planet projection needs thermodynamic measurements");
    }
    if (view.layer < Layer::iron || view.layer > Layer::speed) {
        return std::unexpected("unknown section layer");
    }
    Projection result{source.matter->fields, *camera, {}, scaleFor(view.layer), {}, {}};
    if (view.section) {
        if (requiresAcceleration(view.layer) && !source.motion()) {
            return std::unexpected("no endpoint acceleration for this section");
        }
        auto section = world::readSection(source.matter, sectionPlane(*camera));
        if (!section) {
            return std::unexpected(section.error());
        }
        result.section.emplace(std::move(*section));
        result.valuesByPoint.reserve(source.material.size());
        for (std::size_t point = 0; point < source.material.size(); ++point) {
            const double value = pointValue(source, point, view.layer);
            if (!std::isfinite(value)) {
                return std::unexpected("unrepresentable section value at point " + std::to_string(point));
            }
            result.valuesByPoint.push_back(value);
        }
    }
    if (view.selection) {
        if (auto marked = placeMarker(source, *view.selection, result); !marked) {
            return std::unexpected(marked.error());
        }
    }
    return result;
}
} // namespace derivean::engine::planetView
