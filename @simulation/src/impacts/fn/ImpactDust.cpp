#include "impacts/fn/ImpactTransport.hpp"
#include "impacts/fn/ImpactInternal.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::impacts {
namespace {

constexpr double kPlumeSigmaRad = 0.055;     // ~3.1 deg (~350 km) Gaussian aerosol injection radius on T42 grid
constexpr double kMaxAirDustKgM3 = 5.0e-4;   // matches GeoEvents physical grid-averaged aerosol cap
constexpr double kDustScaleHeightM = 3000.0; // matches WeatherSample dust scale height

void injectSingleEventDust(weather::SpectralAir& air, const ImpactEvent& ev, double effectiveDt) {
    if (ev.ejectaDustKg <= 1.0e3 || !(effectiveDt > 0.0)) return;
    const spectral::SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    const double invTwoSigmaSq = 1.0 / (2.0 * kPlumeSigmaRad * kPlumeSigmaRad);
    const double cosCutoff = core::exact::cos(kPlumeSigmaRad * 3.5);
    const double plumeAreaM2 = 2.0 * std::numbers::pi * (kPlumeSigmaRad * geometry::PlanetRadius) * (kPlumeSigmaRad * geometry::PlanetRadius);
    const double plumeVolM3 = plumeAreaM2 * kDustScaleHeightM;

    const double releaseSec = std::max(1800.0, ev.durationSec);
    const double peakRateKgM3S = (ev.ejectaDustKg / plumeVolM3) / releaseSec;
    if (peakRateKgM3S <= 1.0e-14) return;

    // Shift source slightly downrange along oblique entry trajectory.
    const geometry::Vec3 downrange = projectTangent(ev.entryDir * -1.0, ev.unitDir);
    const double shiftRad = (ev.angleDeg < 30.0 && length(downrange) > 0.5) ? (0.015 * smooth01(30.0, 8.0, ev.angleDeg)) : 0.0;
    const geometry::Vec3 center = shiftRad > 0.0 ? normalized(ev.unitDir + downrange * shiftRad) : ev.unitDir;
    const double centerZ = center.z;

    for (int j = 0; j < nLat; ++j) {
        const double sinL = b.mu[size_t(j)];
        if (std::abs(sinL - centerZ) > 0.35) continue;
        const double cosL = b.cosLat[size_t(j)];
        for (int i = 0; i < nLon; ++i) {
            const double lon = 2.0 * std::numbers::pi * double(i) / double(nLon);
            const double cosAng = cosL * core::exact::cos(lon) * center.x
                                + cosL * core::exact::sin(lon) * center.y
                                + sinL * centerZ;
            if (cosAng < cosCutoff) continue;
            const double ang = core::exact::acos(std::clamp(cosAng, -1.0, 1.0));
            const double w = core::exact::exp(-(ang * ang) * invTwoSigmaSq);
            const size_t idx = size_t(j) * size_t(nLon) + size_t(i);
            air.dust[idx] = std::min(kMaxAirDustKgM3, air.dust[idx] + peakRateKgM3S * w * effectiveDt);
        }
    }
}

} // namespace

void injectImpactEjectaDust(weather::SpectralAir& air, const planet::Planet& planet,
                            const std::vector<ImpactEvent>& events, double dt) {
    if (events.empty() || !(dt > 0.0) || !std::isfinite(dt) || air.dust.empty()) return;
    (void)planet;
    const spectral::SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    if (nLat <= 0 || nLon <= 0 || air.dust.size() != size_t(nLat) * size_t(nLon)
        || b.mu.size() != size_t(nLat) || b.cosLat.size() != size_t(nLat)) return;

    for (const ImpactEvent& ev : events) {
        injectSingleEventDust(air, ev, dt);
    }
}

void injectImpactEjectaDustForWindow(weather::SpectralAir& air, const planet::Planet& planet,
                                     double fromSeconds, double dt) {
    if (!(dt > 0.0) || !std::isfinite(dt) || !std::isfinite(fromSeconds) || air.dust.empty()) return;
    const spectral::SpectralBasis& b = air.basis;
    const int nLat = b.nLat, nLon = b.nLon;
    if (nLat <= 0 || nLon <= 0 || air.dust.size() != size_t(nLat) * size_t(nLon)
        || b.mu.size() != size_t(nLat) || b.cosLat.size() != size_t(nLat)) return;

    const double toSeconds = fromSeconds + dt;
    const std::vector<ImpactEvent> events = impactEventsInWindow(planet, fromSeconds, toSeconds);
    for (const ImpactEvent& ev : events) {
        const double overlap = std::max(0.0, std::min(toSeconds, ev.startSeconds + ev.durationSec)
                                           - std::max(fromSeconds, ev.startSeconds));
        if (overlap > 0.0) injectSingleEventDust(air, ev, overlap);
    }
}

} // namespace derivean::impacts
