#include "matter-range/fn/ReadRange.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/IntersectVolumeMomentsExact.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-field/fn/ExactMaterialField.hpp"
#include "matter-field/fn/MaterialField.hpp"
#include "matter-field/schema/ExactMaterialFieldGeometry.hpp"
#include "matter-range/fn/EvaluateRangeQuantity.hpp"
#include "matter-range/schema/RangeEndpoint.hpp"
#include "matter-range/schema/RangeQuantity.hpp"
#include "matter-range/schema/StrictExceedance.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>

namespace derivean::world {
namespace {
bool knownRangeQuantity(RangeQuantity quantity) {
    switch (quantity) {
    case RangeQuantity::density:
    case RangeQuantity::componentDensity:
    case RangeQuantity::componentMassFraction:
    case RangeQuantity::internalEnergyDensity:
    case RangeQuantity::momentumDensityX:
    case RangeQuantity::momentumDensityY:
    case RangeQuantity::momentumDensityZ:
    case RangeQuantity::velocityX:
    case RangeQuantity::velocityY:
    case RangeQuantity::velocityZ:
    case RangeQuantity::pressure:
    case RangeQuantity::temperature:
        return true;
    }
    return false;
}

struct ExactEndpoint {
    ExactMaterialFieldNumber value;
    ExactMaterialFieldVector position;
    std::uint32_t point;
};

std::optional<RangeEndpoint> encloseEndpoint(const ExactEndpoint& endpoint) {
    const double rounded = roundRationalToBinary64(endpoint.value);
    if (!std::isfinite(rounded)) {
        return std::nullopt;
    }
    const auto exactRounded = rationalCoordinate(rounded);
    constexpr double infinity = std::numeric_limits<double>::infinity();
    const double lower = exactRounded > endpoint.value ? std::nextafter(rounded, -infinity) : rounded;
    const double upper = exactRounded < endpoint.value ? std::nextafter(rounded, infinity) : rounded;
    if (!std::isfinite(lower) || !std::isfinite(upper)) {
        return std::nullopt;
    }
    return RangeEndpoint{lower,
                         upper,
                         endpoint.point,
                         {roundRationalToBinary64(endpoint.position[0]), roundRationalToBinary64(endpoint.position[1]),
                          roundRationalToBinary64(endpoint.position[2])}};
}

bool meetsAccuracy(const ExactEndpoint& exact, const RangeEndpoint& endpoint, double maximumAbsoluteError) {
    if (std::isinf(maximumAbsoluteError)) {
        return true;
    }
    const auto tolerance = rationalCoordinate(maximumAbsoluteError);
    return exact.value - rationalCoordinate(endpoint.lower) <= tolerance &&
           rationalCoordinate(endpoint.upper) - exact.value <= tolerance;
}

void finishRange(RangeReading& result, const std::optional<ExactEndpoint>& minimum,
                 const std::optional<ExactEndpoint>& maximum) {
    const bool complete = result.reason.empty();
    if (result.request.strictThreshold) {
        if (maximum && maximum->value > rationalCoordinate(*result.request.strictThreshold)) {
            result.strictExceedance = StrictExceedance::yes;
        } else {
            result.strictExceedance = complete ? StrictExceedance::no : StrictExceedance::undecided;
        }
    }
    if (!complete) {
        return;
    }
    if (minimum && maximum) {
        result.minimum = encloseEndpoint(*minimum);
        result.maximum = encloseEndpoint(*maximum);
        if (!result.minimum || !result.maximum) {
            result.reason = "range endpoints exceed finite numeric limits";
            return;
        }
        const auto error = result.request.maximumAbsoluteEndpointError;
        if (!meetsAccuracy(*minimum, *result.minimum, error) || !meetsAccuracy(*maximum, *result.maximum, error)) {
            result.reason = "binary64 enclosure exceeds the requested absolute endpoint error";
            return;
        }
    } else {
        result.reason = result.touchesMatter ? "quantity is undefined on the selected material traces"
                                             : "no material trace intersects the closed region";
    }
    result.quality = QueryNumericalQuality::certifiedEnclosure;
}

} // namespace

std::expected<RangeReading, std::string> readRange(const MatterView& view, SpaceBox box, RangeRequest request) {
    if (!view || !view->fields || !finitePosition(box.lowerMeters) || !finitePosition(box.upperMeters) ||
        !boxesOverlap(box, box, true)) {
        return std::unexpected("range query requires a committed state and finite ordered bounds");
    }
    if (!knownRangeQuantity(request.quantity)) {
        return std::unexpected("unknown range quantity");
    }
    if (!(request.maximumAbsoluteEndpointError >= 0) ||
        (request.strictThreshold && !std::isfinite(*request.strictThreshold))) {
        return std::unexpected("range query requires nonnegative accuracy and a finite threshold when supplied");
    }
    RangeReading result;
    result.fields = view->fields;
    result.box = box;
    result.request = request;
    std::optional<ExactEndpoint> minimum, maximum;
    const auto& fields = *view->fields;
    for (const auto point : closedCandidates(*view, box)) {
        const auto& extent = fields.extents[point];
        const auto origin = extent.cornersMeters.front();
        const auto intersection = intersectVolumeMomentsExact(extent, box, origin);
        if (!intersection) {
            return std::unexpected("cannot compute material intersection for range");
        }
        if (intersection->vertices.empty()) {
            continue;
        }
        result.touchesMatter = true;
        result.hasPositiveVolume = result.hasPositiveVolume || intersection->moments.volumeCubicMeters > 0;
        const auto geometry = exactMaterialFieldGeometry(extent);
        const auto absoluteOrigin = exactMaterialFieldPosition(origin);
        const auto gradients = pointFieldGradients(fields, point);
        for (auto position : intersection->vertices) {
            for (std::size_t axis = 0; axis < position.size(); ++axis) {
                position[axis] += absoluteOrigin[axis];
            }
            const auto quantity = evaluateRangeQuantity(fields, point, gradients, geometry, position, request);
            if (!quantity) {
                result.reason = quantity.error();
                continue;
            }
            if (!*quantity) {
                continue;
            }
            const auto& value = **quantity;
            if (!minimum || value < minimum->value || (value == minimum->value && position < minimum->position)) {
                minimum = ExactEndpoint{value, position, point};
            }
            if (!maximum || value > maximum->value || (value == maximum->value && position < maximum->position)) {
                maximum = ExactEndpoint{value, position, point};
            }
        }
    }
    finishRange(result, minimum, maximum);
    return result;
}
} // namespace derivean::world
