#include "hydrology/fn/RiverSection.hpp"

#include "core/fn/Exact.hpp"
#include "hydrology/constant/Fluvial.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::hydrology {

RiverSectionFlow riverSectionAtDepth(const RiverSection& section, double depthM) {
    if (!(depthM > 0.0 && section.leftRun >= 0.0 && section.rightRun >= 0.0 &&
          section.leftRise > 0.0 && section.rightRise > 0.0) ||
        !std::isfinite(section.leftRun) || !std::isfinite(section.rightRun) ||
        !std::isfinite(section.leftRise) || !std::isfinite(section.rightRise) ||
        !std::isfinite(section.slope)) return {};

    const double depth = std::min({depthM, section.leftRise, section.rightRise});
    const double left = section.leftRun * (depth / section.leftRise);
    const double right = section.rightRun * (depth / section.rightRise);
    const double area = depth * (0.5 * left + 0.5 * right);
    const double perimeter = core::exact::hypot(depth, left) + core::exact::hypot(depth, right);
    if (!(area > 0.0) || !std::isfinite(area) || !std::isfinite(perimeter)) return {};

    // Dalrymple & Benson (1967), USGS TWRI 3-A2, Eq. 1; Manning (1891), credits/hydrology.md.
    // Use SI units and the wetted bed perimeter of the two sloping banks.
    const double radiusRoot = core::exact::cbrt(area / perimeter);
    const double speed = radiusRoot * radiusRoot * std::sqrt(std::max(0.0, section.slope)) / BedRoughness;
    const double discharge = area * speed;
    if (!std::isfinite(discharge)) return {};
    return {depth, speed, discharge};
}

RiverSectionFlow solveRiverSection(const RiverSection& section, double dischargeM3ps) {
    if (!(dischargeM3ps > 0.0 && section.slope > 0.0)) return {};
    const auto full = riverSectionAtDepth(section, std::min(section.leftRise, section.rightRise));
    if (full.dischargeM3ps <= 0.0) return {};
    if (dischargeM3ps >= full.dischargeM3ps) return full;

    // Below both banks, area scales as depth² and hydraulic radius as depth.
    // Manning gives Q ∝ depth^(8/3). The speed share is (Q/Qfull)^(1/4).
    const double speedShare = std::sqrt(std::sqrt(dischargeM3ps) / std::sqrt(full.dischargeM3ps));
    const double depthShare = speedShare * std::sqrt(speedShare);
    return {full.depthM * depthShare, full.speedMps * speedShare, dischargeM3ps};
}

double riverBankVolume(double areaM2, double riseM, double depthM) {
    if (!(areaM2 > 0.0 && riseM > 0.0 && depthM > 0.0) ||
        !std::isfinite(areaM2) || !std::isfinite(riseM)) return 0.0;
    const double depth = std::min(depthM, riseM);
    const double fraction = depth / riseM;
    // Integrate depth - rise*w over 0 <= w <= depth/rise, with w the
    // weight of the opposite vertex and area density 2*area*(1-w).
    return areaM2 * (depth * fraction * (1.0 - fraction / 3.0));
}

} // namespace derivean::hydrology
