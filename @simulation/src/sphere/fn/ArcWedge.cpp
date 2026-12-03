#include "sphere/fn/ArcWedge.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereSlabPath.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::sim {
namespace {

struct CornerShape {
    double volumePerAperture{}, coreDepthShare{}, criticalSpeedMPerYr{};
};

const CornerShape& cornerShape() {
    static const CornerShape shape = [] {
        // The circular slab bends from horizontal to this terminal tangent.
        const double dip = 2.0 * exact::atan2(ArcDepthM, SlabArcOffsetM);
        const double sinDip = exact::sin(dip), cosDip = exact::cos(dip);
        const double tanDip = sinDip / cosDip;
        // McKenzie (1969) and England & Wilkins (2004), Eq. 4,
        // credits/planet.md. For ψ = U r f(θ), the fixed roof has f=f'=0,
        // and the descending slab has f=0, f'=1. The integration constant
        // for the θ sin θ term is written as a multiple of the first.
        const double ratio = cosDip / sinDip - 1.0 / dip;
        const double scale = 1.0 / (dip * sinDip + ratio * (sinDip + dip * cosDip));
        const auto incoming = [&](double theta) {
            const double tangent = exact::sin(theta) / exact::cos(theta);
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
        // The thermal maximum lies near θ = 2δ/3 in Appendix A4. Along the curved
        // slab from the trench (SlabArcPathM = 248.5 km, Syracuse & Abers 2006), the
        // advection-diffusion distance r in Eq. A47 is the full trench-to-arc path
        // length projected onto the slab rather than the foreshortened terminal tangent.
        const double core = (2.0 / 3.0) * dip;
        const double coreCos = exact::cos(core);
        constexpr double Diffusivity = SilicateConductivity / (MantleDensity * SilicateHeatCapacity);
        return CornerShape{incoming(std::midpoint(low, high)), exact::sin(core) / (tanDip * coreCos),
                           400.0 * Diffusivity * JulianYear / (dip * dip * SlabArcPathM)};
    }();
    return shape;
}

} // namespace

ArcCornerFlow arcCornerFlow(double apertureM, double sweptAreaM2, double activeLengthMYears) {
    if (!(apertureM > 0.0 && sweptAreaM2 > 0.0 && activeLengthMYears > 0.0) ||
        !std::isfinite(apertureM) || !std::isfinite(sweptAreaM2) || !std::isfinite(activeLengthMYears)) return {};
    const auto& shape = cornerShape();
    const double speedMPerYear = sweptAreaM2 / activeLengthMYears;
    // England & Wilkins (2004), Eq. A47, credits/planet.md: core thermal contrast
    // depends on advection vs. diffusion along the trench-to-arc slab length (ratio = v_c / v).
    const double ratio = shape.criticalSpeedMPerYr / speedMPerYear;
    // Above the critical slab speed the wedge core reaches the incoming adiabat.
    const double thermalShare = ratio > 1.0 ? exact::exp(0.5 * (1.0 - exact::cbrt(ratio))) : 1.0;
    return {shape.volumePerAperture * apertureM * sweptAreaM2, shape.coreDepthShare * apertureM, thermalShare};
}

} // namespace derivean::sim
