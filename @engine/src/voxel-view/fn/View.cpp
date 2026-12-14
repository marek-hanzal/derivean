#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-view/fn/PlanetView.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <limits>
#include <utility>

namespace derivean::engine::voxelView {
namespace {
constexpr double quarterTurnRadians = std::numbers::pi_v<double> / 2;
constexpr double fullTurnRadians = 4 * quarterTurnRadians;
constexpr double directionTolerance = 16 * std::numeric_limits<double>::epsilon();

bool validView(const View& view) {
    return world::finitePosition(view.surfaceMeters) && world::finitePosition(view.focusOffsetMeters) &&
           std::abs(world::computeVectorLengthSquared(view.outwardDirection) - 1) <= directionTolerance &&
           std::isfinite(view.azimuthRadians) && std::abs(view.elevationRadians) <= quarterTurnRadians &&
           view.spanMeters >= minimumSpanMeters && view.spanMeters <= maximumSpanMeters;
}

std::pair<double, double> orbitCircle(double angleRadians) {
    const double angle = std::remainder(angleRadians, fullTurnRadians);
    if (angle == 0 || std::abs(angle) == 2 * quarterTurnRadians) {
        return {angle == 0 ? 1 : -1, 0};
    }
    if (std::abs(angle) == quarterTurnRadians) {
        return {0, std::copysign(1., angle)};
    }
    return {std::cos(angle), std::sin(angle)};
}

std::pair<world::Vector3Double, world::Vector3Double> rightAndTowardCamera(const View& view) {
    const auto outward = view.outwardDirection;
    // The projected planet +X has a fixed limit at both Z poles. Use +Y where +X approaches the radial line.
    const auto reference = std::abs(outward.coordinateX) <= std::numbers::sqrt2_v<double> / 2
                               ? world::Vector3Double{1, 0, 0}
                               : world::Vector3Double{0, 1, 0};
    const auto initialRight = world::normalizeVector(world::projectOntoTangentPlane(reference, outward));
    const auto azimuthTangent = world::computeCrossProduct(outward, initialRight);
    const auto [azimuthCosine, azimuthSine] = orbitCircle(view.azimuthRadians);
    const auto right = world::addVectors(world::scaleVector(initialRight, azimuthCosine),
                                         world::scaleVector(azimuthTangent, azimuthSine));
    const auto lateral = world::computeCrossProduct(right, outward);
    const auto [elevationCosine, elevationSine] = orbitCircle(view.elevationRadians);
    const auto toward =
        world::addVectors(world::scaleVector(lateral, elevationCosine), world::scaleVector(outward, elevationSine));
    return {right, toward};
}

world::Vector3Double meterCorner(world::Vector3Double positionMeters) {
    return {std::floor(positionMeters.coordinateX), std::floor(positionMeters.coordinateY),
            std::floor(positionMeters.coordinateZ)};
}
} // namespace

std::expected<View, std::string> makeView(const planetView::Source& source, const planetView::Selection& selection) {
    const auto surface = planetView::atDepth(source, selection, 0);
    if (!surface) {
        return std::unexpected(surface.error());
    }
    const auto radial = world::subtractVectors(surface->positionMeters, source.reference.centerOfMassMeters);
    return makeView(surface->positionMeters, radial == world::Vector3Double{} ? selection.centerDirection : radial);
}

std::expected<View, std::string> makeView(world::Vector3Double surfaceMeters, world::Vector3Double outwardDirection) {
    if (!world::finitePosition(surfaceMeters) || !world::finitePosition(outwardDirection)) {
        return std::unexpected("local view requires a finite surface and outward direction");
    }
    const double largestComponent =
        std::max({std::abs(outwardDirection.coordinateX), std::abs(outwardDirection.coordinateY),
                  std::abs(outwardDirection.coordinateZ)});
    if (largestComponent == 0) {
        return std::unexpected("local view requires a nonzero outward direction");
    }
    const auto outward = world::normalizeVector({outwardDirection.coordinateX / largestComponent,
                                                 outwardDirection.coordinateY / largestComponent,
                                                 outwardDirection.coordinateZ / largestComponent});
    return View{surfaceMeters, outward, {}};
}

std::expected<View, std::string> orbit(const View& view, double azimuthDeltaRadians, double elevationDeltaRadians) {
    if (!validView(view) || !std::isfinite(azimuthDeltaRadians) || !std::isfinite(elevationDeltaRadians)) {
        return std::unexpected("local orbit requires a valid view and finite angles");
    }
    auto moved = view;
    moved.azimuthRadians = std::remainder(std::remainder(view.azimuthRadians, fullTurnRadians) +
                                              std::remainder(azimuthDeltaRadians, fullTurnRadians),
                                          fullTurnRadians);
    moved.elevationRadians =
        std::clamp(view.elevationRadians + elevationDeltaRadians, -quarterTurnRadians, quarterTurnRadians);
    return moved;
}

std::expected<View, std::string> zoom(const View& view, double magnification) {
    if (!validView(view) || !std::isfinite(magnification) || !(magnification > 0)) {
        return std::unexpected("local zoom requires a valid view and a finite positive factor");
    }
    auto moved = view;
    moved.spanMeters = std::clamp(view.spanMeters / magnification, minimumSpanMeters, maximumSpanMeters);
    return moved;
}

std::expected<View, std::string> pan(const View& view, double rightMeters, double upMeters) {
    if (!validView(view) || !std::isfinite(rightMeters) || !std::isfinite(upMeters)) {
        return std::unexpected("local pan requires a valid view and finite offsets in metres");
    }
    const auto [right, towardCamera] = rightAndTowardCamera(view);
    const auto up = world::computeCrossProduct(towardCamera, right);
    const auto shift = world::addVectors(world::scaleVector(right, rightMeters), world::scaleVector(up, upMeters));
    auto moved = view;
    moved.focusOffsetMeters = world::addVectors(view.focusOffsetMeters, shift);
    if (!world::finitePosition(moved.focusOffsetMeters) ||
        !world::finitePosition(world::addVectors(view.surfaceMeters, moved.focusOffsetMeters))) {
        return std::unexpected("local pan exceeds representable coordinates");
    }
    return moved;
}

std::expected<Projection, std::string> project(const View& view, std::uint32_t widthPixels, std::uint32_t heightPixels,
                                               std::optional<world::Vector3Double> originMeters) {
    if (!validView(view) || widthPixels == 0 || heightPixels == 0) {
        return std::unexpected("local projection requires a valid view and a nonempty viewport");
    }
    const auto focusMeters = world::addVectors(view.surfaceMeters, view.focusOffsetMeters);
    const auto origin = originMeters.value_or(meterCorner(focusMeters));
    const auto center = world::addVectors(world::subtractVectors(view.surfaceMeters, origin), view.focusOffsetMeters);
    if (!world::finitePosition(focusMeters) || !world::finitePosition(center)) {
        return std::unexpected("local projection exceeds representable coordinates");
    }
    const auto [right, towardCamera] = rightAndTowardCamera(view);
    const auto up = world::computeCrossProduct(towardCamera, right);
    const double metersPerPixel = view.spanMeters / std::max(widthPixels, heightPixels);
    return Projection{origin,
                      center,
                      towardCamera,
                      right,
                      up,
                      widthPixels * metersPerPixel,
                      heightPixels * metersPerPixel,
                      depthMeters,
                      metersPerPixel,
                      widthPixels,
                      heightPixels};
}
} // namespace derivean::engine::voxelView
