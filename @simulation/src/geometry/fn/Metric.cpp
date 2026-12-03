#include "geometry/fn/Metric.hpp"
#include "core/fn/Exact.hpp"

#include "geometry/constant/Sphere.hpp"

#include <cmath>

namespace derivean::geometry {

double centralAngle(Vec3 a, Vec3 b) { return core::exact::atan2(length(cross(a, b)), dot(a, b)); }

double distanceBetween(Vec3 a, Vec3 b) { return centralAngle(a, b) * PlanetRadius; }

double sphericalExcess(Vec3 a, Vec3 b, Vec3 c) {
    const Vec3 ua = normalized(a), ub = normalized(b), uc = normalized(c);
    const double triple = dot(ua, cross(ub - ua, uc - ua));
    return 2 * core::exact::atan2(std::abs(triple), 1 + dot(ua, ub) + dot(ub, uc) + dot(uc, ua));
}

} // namespace derivean::geometry
