#include "petrology/fn/ArcWedge.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::petrology {
namespace {

struct CornerGeometry {
    double volumePerAperture{}, coreDepthShare{}, sinDip{}, criticalSpeedTimesDist{};
};

CornerGeometry computeCornerGeometry(double dip) {
    const double sinDip = core::exact::sin(dip), cosDip = core::exact::cos(dip);
    const double tanDip = sinDip / cosDip;
    // McKenzie (1969) and England & Wilkins (2004), Eq. 4,
    // credits/planet.md. For ψ = U r f(θ), the fixed roof has f=f'=0,
    // and the descending slab has f=0, f'=1. The integration constant
    // for the θ sin θ term is written as a multiple of the first.
    const double ratio = cosDip / sinDip - 1.0 / dip;
    const double scale = 1.0 / (dip * sinDip + ratio * (sinDip + dip * cosDip));
    const auto incoming = [&](double theta) {
        const double tangent = core::exact::sin(theta) / core::exact::cos(theta);
        return -scale * ((tangent - theta) + ratio * theta * tangent) / tanDip;
    };
    // Across the vertical section x = aperture / tan(dip), the largest
    // absolute streamfunction is the flux between the roof and the turn.
    double low = 0.0, high = dip;
    for (int i = 0; i < 40; ++i) {
        const double span = high - low;
        const double first = std::fma(1.0 / 3.0, span, low);
        const double second = std::fma(2.0 / 3.0, span, low);
        if (incoming(first) < incoming(second)) low = first;
        else high = second;
    }
    // The thermal maximum lies near θ = 2δ/3 in England & Wilkins (2004) Appendix A4.
    // Eq. A47 scales advection vs. diffusion by radial distance r from the mantle-wedge corner
    // (where the descending slab meets the base of the overriding plate): v_c = 400 κ / (δ² r).
    const double core = (2.0 / 3.0) * dip;
    const double coreCos = core::exact::cos(core);
    constexpr double Diffusivity = SilicateConductivity / (MantleDensity * SilicateHeatCapacity);
    return CornerGeometry{incoming(std::midpoint(low, high)), core::exact::sin(core) / (tanDip * coreCos),
                          sinDip, 400.0 * Diffusivity * astronomy::JulianYear / (dip * dip)};
}

const CornerGeometry& defaultCornerGeometry() {
    static const CornerGeometry geom = computeCornerGeometry(subArcWedgeDipRad(SlabDefaultDipRad));
    return geom;
}

} // namespace

double subArcWedgeDipRad(double chordDipRad) {
    const double chord = (chordDipRad > 0.0 && std::isfinite(chordDipRad))
        ? std::clamp(chordDipRad, SlabMinDipRad, SlabMaxDipRad)
        : SlabDefaultDipRad;
    return std::min(SlabMaxDipRad, 2.0 * chord);
}

ArcCornerFlow arcCornerFlow(double apertureM, double sweptAreaM2, double activeLengthMYears,
                            double dipRad, double wedgeDistanceM) {
    if (!(apertureM > 0.0 && sweptAreaM2 > 0.0 && activeLengthMYears > 0.0) ||
        !std::isfinite(apertureM) || !std::isfinite(sweptAreaM2) || !std::isfinite(activeLengthMYears)) return {};
    const CornerGeometry geom = (dipRad > 0.0 && std::isfinite(dipRad))
        ? computeCornerGeometry(std::clamp(dipRad, SlabMinDipRad, SlabMaxDipRad))
        : defaultCornerGeometry();
    const double cornerDistM = (wedgeDistanceM > 0.0 && std::isfinite(wedgeDistanceM))
        ? wedgeDistanceM
        : (apertureM / geom.sinDip);
    const double criticalSpeedMPerYr = geom.criticalSpeedTimesDist / cornerDistM;
    const double speedMPerYear = sweptAreaM2 / activeLengthMYears;
    // England & Wilkins (2004), §3.2 & Eq. A47, credits/planet.md: core thermal contrast
    // depends on advection vs. diffusion at distance r from the mantle-wedge corner (ratio = v_c / v).
    const double ratio = criticalSpeedMPerYr / speedMPerYear;
    // Above the critical slab speed the wedge core reaches the incoming adiabat.
    const double thermalShare = ratio > 1.0 ? core::exact::exp(0.5 * (1.0 - core::exact::cbrt(ratio))) : 1.0;
    return {geom.volumePerAperture * apertureM * sweptAreaM2, geom.coreDepthShare * apertureM, thermalShare};
}

} // namespace derivean::petrology
