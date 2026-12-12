#include "world-cut/fn/SphericalWindow.hpp"
#include "world-contact/fn/SurfaceIntegral.hpp"

namespace derivean::world::intersection {
namespace {

constexpr double unavailable = std::numeric_limits<double>::quiet_NaN();

bool constraints(const ContactWindow& window, std::vector<CarriedCut>& cuts) {
    cuts = window.cuts;
    const auto append = [&](const std::optional<RadialCut>& wall, bool inside) {
        if (!wall || !wall->sphereMeters) {
            return true;
        }
        // A blended panel join has a different implicit equation. Its intersection
        // with a carried sphere cannot be reduced to the radical plane below.
        if (wall->planeMeters != 0.) {
            return false;
        }
        cuts.push_back({wall->center, sphereResidual(*wall, {}), inside});
        return true;
    };
    return append(window.lower, false) && append(window.upper, true);
}

// A rotation followed by its inverse can change the planetary linear term
// by a few ulps. Compare constants at the scale of that error multiplied by
// the local probe span, never at the scale of the planetary radius squared.
bool coincident(const CarriedCut& first, const CarriedCut& second, double edgeMeters) {
    const double scale = std::max(computeVectorLength(first.center), computeVectorLength(second.center));
    const double tolerance = projectionRoundoff * scale;
    return std::abs(first.residual - second.residual) <= tolerance * edgeMeters &&
           computeVectorLengthSquared(subtractVectors(first.center, second.center)) <= tolerance * tolerance;
}

// On the active cap f=0 each other inside inequality g<=0 reduces to g-f<=0.
// The two squared terms cancel exactly. For a volume this same plane selects
// where f is the limiting bound. Compare polynomials in probe coordinates.
bool limitBy(ContactWindow& region, const CarriedCut& active, const CarriedCut& other, const CutPlane* wall,
             bool earlier) {
    const double sign = other.inside ? 1. : -1.;
    const auto difference = subtractVectors(other.center, active.center);
    const double length = computeVectorLength(difference);
    const double bound = 0.5 * sign * (active.residual - other.residual);
    if (!length) {
        return bound >= 0.;
    }
    const auto normal = scaleVector(difference, sign / length);
    const double distance = bound / length;
    if (wall && computeVectorLengthSquared(computeCrossProduct(normal, wall->normal)) <=
                    projectionRoundoff * projectionRoundoff) {
        const double fixed = computeDotProduct(wall->normal, normal) * wall->distanceMeters;
        // A planar probe can coincide with a whole tie face. Award that area
        // to the earlier representative on each side of the interval.
        if (fixed == distance) {
            return !earlier || active.inside != other.inside;
        }
        return fixed < distance;
    }
    restrictWindow(region, {normal, distance});
    return true;
}

double integrateRegion(const MetricCube& cube, const ContactWindow& region, const CarriedCut& active,
                       const CutPlane* wall, bool inside) {
    const auto radial = projection(active, cube.edgeMeters);
    if (!radial) {
        return unavailable;
    }
    if (const auto uniform = uniformSide(active, cube)) {
        if (*uniform != inside) {
            return 0.;
        }
        return wall ? planeArea(region, cube, *wall).area : windowVolume(region, cube);
    }
    const double side = inside ? -1. : 1.;
    if (wall) {
        return integrateCapSide(
                   section(region, cube, *wall), *radial, cube.edgeMeters,
                   [](Vector3Double) {
                       return SurfaceMeasure{1., {}};
                   },
                   side)
            .area;
    }
    double volume = 0.;
    for (const auto& boundary : region.planes) {
        const auto polygon = section(region, cube, boundary);
        const double distance = computeDotProduct(boundary.normal, active.center) + boundary.distanceMeters;
        const auto flux = [&](Vector3Double point) {
            const double level = levelValue(*radial, point);
            return SurfaceMeasure{distance * level * (1. - level + level * level / 3.), {}};
        };
        volume += integrateCapSide(polygon, *radial, cube.edgeMeters, flux, side).area;
    }
    return volume;
}

} // namespace

std::optional<RadialCut> projection(const CarriedCut& cut, double edgeMeters) {
    const double distance = computeVectorLength(cut.center);
    const double minimum = distance - std::sqrt(3.) * 0.5 * edgeMeters;
    const double radius = std::sqrt(computeVectorLengthSquared(cut.center) - cut.residual);
    if (!(edgeMeters > 0. && minimum > 0. && radius > 0. && std::isfinite(radius))) {
        return {};
    }
    return RadialCut{cut.center, distance, 0., 0., radius, 1, 0., 1., cut.residual};
}

// The extremal points of a sphere polynomial on an oriented cube are the
// closest point and farthest corner from the sphere origin. A tangency
// contributes neither a cap area nor a separate volume.
std::optional<bool> uniformSide(const CarriedCut& cut, const MetricCube& cube) {
    Vector3Double nearest{}, farthest{};
    const double half = cube.edgeMeters * 0.5;
    for (auto axis : cube.axes) {
        const double component = computeDotProduct(axis, cut.center);
        nearest = addVectors(nearest, scaleVector(axis, std::clamp(-component, -half, half)));
        farthest = addVectors(farthest, scaleVector(axis, std::copysign(half, component)));
    }
    if (evaluateSphere(cut.center, 0., nearest, cut.residual) >= 0.) {
        return false;
    }
    if (evaluateSphere(cut.center, 0., farthest, cut.residual) <= 0.) {
        return true;
    }
    return {};
}

// Multiple implicit constraints (Saye 2022, see credits). For equal leading
// quadratics, the switch between limiting constraints is a plane. Select
// maximum inside polynomial A and minimum outside polynomial B. Restrict
// each piece to A<=B, then count [A<=0] - [B<=0]. With no inside constraint
// integrate the exterior directly. No moving boundary is flattened.
double clippedMeasure(const ContactWindow& window, const MetricCube& cube, const CutPlane* wall) {
    std::vector<CarriedCut> cuts;
    if (!constraints(window, cuts)) {
        return unavailable;
    }
    const bool hasInside = std::ranges::any_of(cuts, &CarriedCut::inside);
    double sum = 0.;
    for (std::size_t index = 0; index < cuts.size(); ++index) {
        auto region = ContactWindow{window.planes, {}, {}};
        const auto& active = cuts[index];
        bool contributes = true;
        for (std::size_t other = 0; other < cuts.size(); ++other) {
            if (coincident(active, cuts[other], cube.edgeMeters)) {
                if (active.inside != cuts[other].inside) {
                    return 0.;
                }
                if (other < index) {
                    contributes = false;
                    break;
                }
            } else if (!limitBy(region, active, cuts[other], wall, other < index)) {
                contributes = false;
                break;
            }
        }
        if (contributes) {
            const double value = integrateRegion(cube, region, active, wall, hasInside);
            sum += hasInside && !active.inside ? -value : value;
        }
    }
    return sum;
}

SurfaceMeasure carriedArea(const ContactWindow& window, const MetricCube& cube, const CarriedCut& cut) {
    std::vector<CarriedCut> cuts;
    const auto radial = projection(cut, cube.edgeMeters);
    if (!radial || !constraints(window, cuts)) {
        return {unavailable, {}};
    }
    if (uniformSide(cut, cube)) {
        return {};
    }
    auto region = ContactWindow{window.planes, {}, {}};
    for (const auto& other : cuts) {
        if (!coincident(cut, other, cube.edgeMeters) && !limitBy(region, cut, other, nullptr, false)) {
            return {};
        }
    }
    auto frame = cube;
    frame.centerMeters = cut.center;
    auto value = capArea(region, frame, *radial);
    if (!cut.inside) {
        value.vector = scaleVector(value.vector, -1.);
    }
    return value;
}

} // namespace derivean::world::intersection
