#include "impacts/fn/ImpactTransport.hpp"

#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "impacts/fn/Impacts.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::impacts {
namespace {

constexpr double kLiveWindowSec = 4.0 * 3600.0; // 4-hour deterministic live bolide window
constexpr double kMaxEventDurationSec = 5400.0;

double unitHash(uint64_t h) {
    const uint64_t m = core::scramble(h);
    return (double(m >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

geometry::Vec3 randomSphereDir(uint64_t key) {
    const double z = 2.0 * unitHash(key ^ 0x101ULL) - 1.0;
    const double phi = 2.0 * std::numbers::pi * unitHash(key ^ 0x202ULL);
    const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
    return {r * core::exact::cos(phi), r * core::exact::sin(phi), z};
}

std::vector<ImpactEvent> collectImpactEvents(const planet::Planet& planet, double fromSeconds, double toSeconds) {
    std::vector<ImpactEvent> events;
    if (!planet.grid || planet.topography.elevation.size() != size_t(planet.grid->cells)
        || !std::isfinite(fromSeconds) || !std::isfinite(toSeconds)
        || toSeconds < fromSeconds
        || std::abs(fromSeconds) > 1.0e15 || std::abs(toSeconds) > 1.0e15) return events;

    const bool pointQuery = (toSeconds == fromSeconds);
    const grid::IcoGrid& grid = *planet.grid;
    const size_t n = size_t(grid.cells);
    const double flux = planetaryImpactFlux(planet.time);
    // Brown et al. (2002) terrestrial bolide cadence: ~30 meter-scale (>= 1.0 m, ~0.1 kt)
    // bolides per year globally at flux = 1.0 (~0.0137 per 4-hour window), scaling directly
    // with deep-time bombardment flux during Hadean/LHB.
    constexpr double PresentBolidesPerYear = 30.0;
    constexpr double WindowsPerYear = 365.25 * (86400.0 / kLiveWindowSec);
    constexpr double BrownSlope = 2.70; // Brown et al. (2002) N(>D) ~ D^-2.70
    const double lambda = flux * (PresentBolidesPerYear / WindowsPerYear);

    const int64_t firstWin = int64_t(std::floor((fromSeconds - kMaxEventDurationSec) / kLiveWindowSec));
    const int64_t lastWin = int64_t(std::floor(toSeconds / kLiveWindowSec));
    for (int64_t w = firstWin; w <= lastWin; ++w) {
        const uint64_t winKey = planet.seed ^ (uint64_t(w) * 0x517cc1b727220a95ULL) ^ 0x424f4c494445ULL;
        int count = 0;
        if (lambda <= 20.0) {
            const double expNegLambda = core::exact::exp(-lambda);
            double prod = 1.0;
            const int limit = int(lambda * 6.0) + 32;
            for (int draw = 0; draw < limit; ++draw) {
                prod *= std::max(1.0e-15, unitHash(winKey ^ (uint64_t(draw + 1) * 0x9e3779b97f4a7c15ULL)));
                if (prod <= expNegLambda) break;
                ++count;
            }
        } else {
            const double u1 = std::clamp(unitHash(winKey ^ 0x1111ULL), 1.0e-12, 1.0 - 1.0e-12);
            const double u2 = unitHash(winKey ^ 0x2222ULL);
            const double z = std::sqrt(-2.0 * core::exact::log(u1)) * core::exact::cos(2.0 * std::numbers::pi * u2);
            count = std::clamp(int(std::llround(lambda + std::sqrt(lambda) * z)), 0, 64);
        }
        for (int s = 0; s < count; ++s) {
            const uint64_t key = planet.seed
                               ^ (uint64_t(w) * 0x517cc1b727220a95ULL)
                               ^ (uint64_t(s) * 0x9e3779b97f4a7c15ULL)
                               ^ 0x424f4c494445ULL;

            const double startSec = double(w) * kLiveWindowSec + unitHash(key ^ 0x22ULL) * kLiveWindowSec;
            // Brown et al. (2002) power law N(>D) ~ D^-2.70: meter-scale bolides common, rare Tunguska tail.
            const double uE = std::clamp(unitHash(key ^ 0x33ULL), 1e-6, 1.0);
            const double diamM = std::clamp(1.0 * core::exact::pow(uE, -1.0 / BrownSlope), 1.0, 160.0);
            const double velKmS = 13.5 + 22.0 * unitHash(key ^ 0x44ULL);
            // Shoemaker (1962) sin^2(theta) uniform -> median 45 deg, ~7% shallow oblique (< 15 deg).
            const double sinSq = std::clamp(unitHash(key ^ 0x55ULL), 0.015, 1.0);
            const double angleDeg = core::exact::asin(std::sqrt(sinSq)) * (180.0 / std::numbers::pi);
            const double uKind = unitHash(key ^ 0x66ULL);
            const ImpactorKind kind = uKind < 0.78 ? ImpactorKind::Stony : (uKind < 0.90 ? ImpactorKind::Iron : ImpactorKind::Comet);

            if (pointQuery) {
                const double age = fromSeconds - startSec;
                if (age < 0.0 || age > kMaxEventDurationSec) continue;
            } else {
                if (startSec >= toSeconds || startSec + kMaxEventDurationSec <= fromSeconds) continue;
            }

            const geometry::Vec3 dir = randomSphereDir(key ^ 0x77ULL);
            const size_t cell = size_t(grid::locateCell(grid, dir));
            const auto environment = impactEnvironment(planet, cell);
            const auto sc = computeImpactScaling(diamM, velKmS, angleDeg, kind, environment);
            const double durSec = std::clamp(1800.0 + 900.0 * core::exact::log10(std::max(1.0, sc.tntKilotons + 1.0)),
                                             1800.0, kMaxEventDurationSec);
            if (pointQuery) {
                if (fromSeconds - startSec > durSec) continue;
            } else {
                if (startSec + durSec <= fromSeconds) continue;
            }
            const geometry::Vec3 ref = std::abs(dir.z) < 0.9 ? geometry::Vec3{0.0, 0.0, 1.0} : geometry::Vec3{1.0, 0.0, 0.0};
            const geometry::Vec3 t1 = normalized(cross(ref, dir));
            const geometry::Vec3 t2 = cross(dir, t1);
            const double az = 2.0 * std::numbers::pi * unitHash(key ^ 0x88ULL);
            const geometry::Vec3 horizRadiant = t1 * core::exact::cos(az) + t2 * core::exact::sin(az);
            const double thetaRad = angleDeg * (std::numbers::pi / 180.0);
            // Consistent 3D radiant direction matching `angleDeg` above the local horizon.
            const geometry::Vec3 entry = normalized(dir * core::exact::sin(thetaRad) + horizRadiant * core::exact::cos(thetaRad));

            const bool ocean = environment.waterDepthM > 0.0 && planet.ocean.oceanWet.size() == n && planet.ocean.oceanWet[cell] != 0;

            ImpactEvent ev{};
            ev.id = core::scramble(key);
            ev.unitDir = dir;
            ev.entryDir = entry;
            ev.startSeconds = startSec;
            ev.durationSec = durSec;
            ev.kind = kind;
            ev.diameterM = diamM;
            ev.velocityKmS = velKmS;
            ev.angleDeg = angleDeg;
            ev.rockVelocityMs = sc.rockVelocityMs;
            ev.impactorMassKg = sc.impactorMassKg;
            ev.energyJoules = sc.energyJoules;
            ev.tntKilotons = sc.tntKilotons;
            ev.surfaceAltitudeM = planet.topography.elevation[cell] + environment.waterDepthM;
            ev.airburstAltM = sc.airburst ? sc.airburstAltM : 0.0;
            ev.craterDiameterM = sc.airburst ? 0.0 : sc.finalDiameterM;
            ev.ellipticity = sc.ellipticity;
            ev.penetrationDepthM = sc.penetrationDepthM;
            ev.gougeLengthM = sc.gougeLengthM;
            ev.survivingMassKg = sc.survivingMassKg;
            // Water traps most rock ejecta from a surface hit in any basin.
            ev.ejectaDustKg = sc.ejectaDustKg * (sc.waterCavityM > 0.0 ? 0.15 : 1.0);
            ev.fireballRadiusM = sc.fireballRadiusM;
            ev.peakThermalJ = sc.peakThermalJ;
            ev.waterCavityM = sc.waterCavityM;
            ev.waterEnergyJoules = sc.waterEnergyJoules;
            ev.overOcean = ocean;
            events.push_back(ev);
        }
    }
    return events;
}

} // namespace

std::vector<ImpactEvent> activeImpactEvents(const planet::Planet& planet, double calendarSeconds) {
    return collectImpactEvents(planet, calendarSeconds, calendarSeconds);
}

std::vector<ImpactEvent> impactEventsInWindow(const planet::Planet& planet,
                                              double fromSeconds, double toSeconds) {
    return collectImpactEvents(planet, fromSeconds, toSeconds);
}

} // namespace derivean::impacts
