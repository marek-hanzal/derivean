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

struct CornerShape {
    double volumePerAperture{}, coreDepthShare{}, criticalSpeedMPerYr{};
};

CornerShape computeCornerShape(double dip, double arcPathM) {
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
    // The thermal maximum lies near θ = 2δ/3 in Appendix A4. Along the descending
    // slab from the trench (arcPathM = H_arc / sin(dip), Syracuse & Abers 2006), the
    // advection-diffusion distance r in Eq. A47 is the full trench-to-arc path length.
    const double core = (2.0 / 3.0) * dip;
    const double coreCos = core::exact::cos(core);
    constexpr double Diffusivity = SilicateConductivity / (MantleDensity * SilicateHeatCapacity);
    return CornerShape{incoming(std::midpoint(low, high)), core::exact::sin(core) / (tanDip * coreCos),
                       400.0 * Diffusivity * astronomy::JulianYear / (dip * dip * arcPathM)};
}

const CornerShape& defaultCornerShape() {
    static const CornerShape shape = computeCornerShape(subArcWedgeDipRad(SlabDefaultDipRad), SlabArcPathM);
    return shape;
}

} // namespace

double subArcWedgeDipRad(double chordDipRad) {
    const double chord = (chordDipRad > 0.0 && std::isfinite(chordDipRad))
        ? std::clamp(chordDipRad, SlabMinDipRad, SlabMaxDipRad)
        : SlabDefaultDipRad;
    return std::min(SlabMaxDipRad, 2.0 * chord);
}

ArcCornerFlow arcCornerFlow(double apertureM, double sweptAreaM2, double activeLengthMYears,
                            double dipRad, double arcPathM) {
    if (!(apertureM > 0.0 && sweptAreaM2 > 0.0 && activeLengthMYears > 0.0) ||
        !std::isfinite(apertureM) || !std::isfinite(sweptAreaM2) || !std::isfinite(activeLengthMYears)) return {};
    const CornerShape shape = (dipRad > 0.0 && std::isfinite(dipRad))
        ? [&] {
            const double clampedDip = std::clamp(dipRad, SlabMinDipRad, SlabMaxDipRad);
            const double pathM = (arcPathM > 0.0 && std::isfinite(arcPathM))
                ? arcPathM
                : ((clampedDip == SlabDefaultDipRad)
                       ? SlabArcPathM
                       : (SlabArcDepthM / core::exact::sin(clampedDip)));
            return computeCornerShape(clampedDip, pathM);
        }()
        : defaultCornerShape();
    const double speedMPerYear = sweptAreaM2 / activeLengthMYears;
    // England & Wilkins (2004), Eq. A47, credits/planet.md: core thermal contrast
    // depends on advection vs. diffusion along the trench-to-arc slab length (ratio = v_c / v).
    const double ratio = shape.criticalSpeedMPerYr / speedMPerYear;
    // Above the critical slab speed the wedge core reaches the incoming adiabat.
    const double thermalShare = ratio > 1.0 ? core::exact::exp(0.5 * (1.0 - core::exact::cbrt(ratio))) : 1.0;
    return {shape.volumePerAperture * apertureM * sweptAreaM2, shape.coreDepthShare * apertureM, thermalShare};
}

} // namespace derivean::petrology
