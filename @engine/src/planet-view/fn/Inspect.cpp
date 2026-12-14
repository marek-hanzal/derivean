#include "gravity/fn/Gravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-query/fn/ReadMatter.hpp"
#include "planet-view/fn/Neighborhoods.hpp"
#include "planet-view/fn/ObserveMaterial.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "planet-view/fn/PointValues.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include <algorithm>

namespace derivean::engine::planetView {
namespace {
std::expected<void, std::string> readSite(const Source& source, const Selection& selection, Reading& result) {
    if (selection.surfaceRay && selection.anchorMeters == selection.positionMeters) {
        const auto& ray = *selection.surfaceRay;
        auto surface = world::readSurfaceRay(source.matter, ray.originMeters, ray.direction);
        if (!surface) {
            return std::unexpected(surface.error());
        }
        // Only the same crossing can supply a one-sided reading. The rounded XYZ may be just outside S01.
        const auto hit =
            std::ranges::find(surface->crossings, selection.positionMeters, &world::SurfaceCrossing::positionMeters);
        if (hit != surface->crossings.end()) {
            auto sample = world::sampleMaterialField(*source.matter->fields, hit->point, hit->positionMeters);
            if (!sample) {
                return std::unexpected(sample.error());
            }
            result.velocityMetersPerSecond = sample->velocityMetersPerSecond;
            result.material = world::pointProperties(*source.matter->fields, hit->point);
            result.crossings = std::move(surface->crossings);
            result.depthMeters = 0;
            return {};
        }
    }
    const auto point = world::readPosition(source.matter, selection.positionMeters);
    if (!point) {
        return std::unexpected(point.error());
    }
    if (point->quality == world::QueryNumericalQuality::unresolved) {
        return std::unexpected(point->reason);
    }
    if (point->material) {
        auto depth = world::readRadialDepth(source.matter, source.reference, selection.positionMeters,
                                            selection.centerDirection);
        if (!depth) {
            return std::unexpected(depth.error());
        }
        result.material = point->material;
        if (point->sample) {
            result.velocityMetersPerSecond = point->sample->velocityMetersPerSecond;
        }
        result.depthMeters = *depth;
    }
    return {};
}
} // namespace

std::expected<Reading, std::string> inspect(const Source& source, const Selection& selection,
                                            std::span<const double> halfWidthsMeters) {
    if (auto valid = validateSource(source); !valid) {
        return std::unexpected(valid.error());
    }
    Reading result{};
    result.reference = source.reference;
    result.positionMeters = selection.positionMeters;
    result.signedHeightMeters = world::signedHeightMeters(result.reference, result.positionMeters);
    if (!std::isfinite(result.signedHeightMeters)) {
        return std::unexpected("unrepresentable height at the selected position");
    }
    if (auto site = readSite(source, selection, result); !site) {
        return std::unexpected(site.error());
    }
    if (result.material) {
        const auto point = result.material->point;
        if (source.motion()) {
            result.acceleration = source.motion()->acceleration[point];
            result.resultantMetersPerSecondSquared = resultantAcceleration(*result.acceleration);
            if (!world::finitePosition(result.acceleration->pressureMetersPerSecondSquared) ||
                !world::finitePosition(result.acceleration->gravityMetersPerSecondSquared) ||
                !world::finitePosition(*result.resultantMetersPerSecondSquared)) {
                return std::unexpected("unrepresentable acceleration at selected volume");
            }
        }
        result.ironMassPercent = pointValue(source, point, Layer::iron);
        result.meanGravityMetersPerSecondSquared = pointValue(source, point, Layer::gravity);
        if (!source.material.empty()) {
            result.state = source.material[point];
            result.liquidMassPercent = pointValue(source, point, Layer::liquid);
        }
    }

    result.trackedMaterial = observeMaterial(source, selection, result);

    // S05 supports a local probe even outside occupied space. Keep the point and volume supports separate.
    auto gravity = simulation::gravity::gravityAt(source.mechanics.field, result.positionMeters);
    if (!gravity) {
        return std::unexpected(gravity.error());
    }
    result.gravity = *gravity;
    result.gravityMetersPerSecondSquared = world::computeVectorLength(gravity->accelerationMetersPerSecondSquared);
    if (!std::isfinite(result.gravityMetersPerSecondSquared) ||
        (result.meanGravityMetersPerSecondSquared && !std::isfinite(*result.meanGravityMetersPerSecondSquared))) {
        return std::unexpected("gravity magnitude exceeds representable range");
    }
    if (halfWidthsMeters.empty()) {
        return result;
    }
    auto neighborhoods = readNeighborhoods(source, result.positionMeters, halfWidthsMeters);
    if (!neighborhoods) {
        return std::unexpected(neighborhoods.error());
    }
    result.neighborhoods = std::move(*neighborhoods);
    return result;
}
} // namespace derivean::engine::planetView
