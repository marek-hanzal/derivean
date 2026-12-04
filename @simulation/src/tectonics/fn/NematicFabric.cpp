#include "tectonics/fn/StructuralFabric.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {

NematicTensor nematicOuter(geometry::Vec3 unitAxis, double weight) {
    if (!(weight > 0.0)) return {};
    const double l2 = dot(unitAxis, unitAxis);
    if (!(l2 > 1.0e-12)) return {};
    const geometry::Vec3 n = unitAxis * (1.0 / std::sqrt(l2));
    return {
        weight * n.x * n.x, weight * n.y * n.y, weight * n.z * n.z,
        weight * n.x * n.y, weight * n.x * n.z, weight * n.y * n.z,
    };
}

void decomposeTangentNematic(const NematicTensor& q, geometry::Vec3 unitNormal,
                             double totalWeight, geometry::Vec3& outAxis, float& outAnisotropy) {
    if (!(totalWeight > 0.0)) {
        outAxis = {};
        outAnisotropy = 0.0f;
        return;
    }
    const geometry::Vec3 ref = std::abs(unitNormal.z) < 0.9
        ? geometry::Vec3{0.0, 0.0, 1.0} : geometry::Vec3{1.0, 0.0, 0.0};
    const geometry::Vec3 e1 = normalized(cross(ref, unitNormal));
    const geometry::Vec3 e2 = cross(unitNormal, e1);
    const auto mulQ = [&](geometry::Vec3 v) -> geometry::Vec3 {
        return {
            q.xx * v.x + q.xy * v.y + q.xz * v.z,
            q.xy * v.x + q.yy * v.y + q.yz * v.z,
            q.xz * v.x + q.yz * v.y + q.zz * v.z,
        };
    };
    const geometry::Vec3 qe1 = mulQ(e1);
    const geometry::Vec3 qe2 = mulQ(e2);
    double t11 = dot(e1, qe1);
    double t22 = dot(e2, qe2);
    double t12 = dot(e1, qe2);
    // Preserve 3D Frobenius trace norm when re-projecting onto the local tangent plane on S^2.
    const double tr3 = std::max(0.0, q.xx + q.yy + q.zz);
    const double tr2 = std::max(0.0, t11 + t22);
    if (tr2 > 1.0e-30 && tr3 > tr2) {
        const double scale = tr3 / tr2;
        t11 *= scale;
        t22 *= scale;
        t12 *= scale;
    }
    const double diff = 0.5 * (t11 - t22);
    const double radius = std::sqrt(diff * diff + t12 * t12);
    if (!(radius > 1.0e-30)) {
        outAxis = {};
        outAnisotropy = 0.0f;
        return;
    }
    const double vx = diff >= 0.0 ? (diff + radius) : t12;
    const double vy = diff >= 0.0 ? t12 : (radius - diff);
    const double vLen = std::sqrt(vx * vx + vy * vy);
    if (!(vLen > 1.0e-30)) {
        outAxis = {};
        outAnisotropy = 0.0f;
        return;
    }
    outAxis = (e1 * vx + e2 * vy) * (1.0 / vLen);
    outAnisotropy = float(std::clamp((2.0 * radius) / totalWeight, 0.0, 1.0));
}

} // namespace derivean::tectonics
