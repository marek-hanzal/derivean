#include "impacts/fn/Impacts.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::impacts {
namespace {

constexpr double WindowYears = 10.0 * chronology::Myr;
constexpr double HistoryYears = 20.0e9;

double unitHash(uint64_t h) {
    return (double(core::scramble(h) >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

geometry::Vec3 isotropicDirection(uint64_t key) {
    const double z = 2.0 * unitHash(key ^ 0x101ULL) - 1.0;
    const double phi = 2.0 * std::numbers::pi * unitHash(key ^ 0x202ULL);
    const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
    return {r * core::exact::cos(phi), r * core::exact::sin(phi), z};
}

geometry::Vec3 arrivalAzimuth(geometry::Vec3 u, uint64_t key) {
    const geometry::Vec3 ref = std::abs(u.z) < 0.9 ? geometry::Vec3{0.0, 0.0, 1.0} : geometry::Vec3{1.0, 0.0, 0.0};
    const geometry::Vec3 x = normalized(cross(ref, u));
    const double az = 2.0 * std::numbers::pi * unitHash(key ^ 0x303ULL);
    return x * core::exact::cos(az) + cross(u, x) * core::exact::sin(az);
}

// Deterministic exact Poisson draw: Knuth for lambda <= 25, Box-Muller normal for large Hadean lambda.
int samplePoisson(double lambda, uint64_t key) {
    if (!(lambda > 0.0)) return 0;
    if (lambda <= 25.0) {
        const double expNegLambda = core::exact::exp(-lambda);
        double prod = 1.0;
        int count = 0;
        const int limit = int(lambda * 6.0) + 64;
        for (int draw = 0; draw < limit; ++draw) {
            prod *= std::max(1.0e-15, unitHash(key ^ core::hash(uint64_t(draw), 0x7777ULL)));
            if (prod <= expNegLambda) break;
            ++count;
        }
        return count;
    }
    const double u1 = std::clamp(unitHash(key ^ 0x1111ULL), 1.0e-12, 1.0 - 1.0e-12);
    const double u2 = unitHash(key ^ 0x2222ULL);
    const double z = std::sqrt(-2.0 * core::exact::log(u1)) * core::exact::cos(2.0 * std::numbers::pi * u2);
    return std::max(0, int(std::llround(lambda + std::sqrt(lambda) * z)));
}

} // namespace

double planetaryImpactFlux(double planetAgeYears) {
    const double tGyr = std::clamp(planetAgeYears * 1.0e-9, 0.0, 20.0);
    // Neukum & Ivanov (1994) / Neukum et al. (2001) exponential cratering chronology
    // dN/dt / (dN/dt)_0 = 1 + 4.50e-10 * exp(6.93 * T_Ga), smoothly capped at the
    // Hadean Late Veneer accretion ceiling (~2500x; Marchi et al. 2014).
    const double ageBeforePresentGyr = std::max(0.0, astronomy::PresentAge * 1.0e-9 - tGyr);
    const double raw = 4.50e-10 * core::exact::exp(6.93 * ageBeforePresentGyr);
    constexpr double LateVeneerCap = 2500.0;
    return 1.0 + raw / (1.0 + raw / LateVeneerCap);
}

std::vector<PrimordialImpactor> seedPrimordialImpactors(uint64_t seed) {
    std::vector<PrimordialImpactor> bodies;
    // Direct Poisson sampling from the present-day terrestrial impactor SFD
    // N(>D) = 1e-8 yr^-1 * (D / 10 km)^-2.35 (Ivanov 2001; Stuart & Binzel 2004)
    // scaled linearly by planetaryImpactFlux(t) (no sqrt compression or 26 km cap).
    // Adapts catalog D_min(flux) only to keep catalog size compact while sampling
    // all Chicxulub-class (>= 10 km) and giant Late Veneer (<= 350 km) bodies exactly.
    constexpr double PresentChicxulubRatePerYr = 1.0e-8; // ~1 per 100 Myr for D >= 10 km
    constexpr double SfdSlope = 2.35;
    constexpr double ReferenceDiamM = 10'000.0;
    constexpr double MaxImpactorDiamM = 350'000.0;
    for (int w = 0; w < int(HistoryYears / WindowYears); ++w) {
        const double start = w * WindowYears;
        const double flux = planetaryImpactFlux(start + 0.5 * WindowYears);
        // Cap catalog D_min at 10 km so 100% of Chicxulub-class (>= 10 km) impactors are
        // sampled even during the Hadean/LHB peak (W4-C3).
        const double dMinM = std::clamp(1'600.0 * core::exact::pow(flux, 1.0 / SfdSlope), 1'600.0, 10'000.0);
        const double rateAboveMin = flux * PresentChicxulubRatePerYr
            * core::exact::pow(ReferenceDiamM / dMinM, SfdSlope);
        const double lambda = rateAboveMin * WindowYears;
        const uint64_t winKey = core::stream(seed, 0x494d5041435453ULL) ^ core::hash(uint64_t(w), 0x504f4953ULL);
        const int count = samplePoisson(lambda, winKey);
        const double minTerm = core::exact::pow(dMinM, -SfdSlope);
        const double maxTerm = core::exact::pow(MaxImpactorDiamM, -SfdSlope);
        for (int s = 0; s < count; ++s) {
            const uint64_t key = core::stream(seed, 0x494d5041435453ULL) ^ core::hash(uint64_t(w), uint64_t(s));
            const double arrival = start + unitHash(key ^ 0x02ULL) * WindowYears;
            const double u = std::clamp(unitHash(key ^ 0x03ULL), 1.0e-9, 1.0 - 1.0e-9);
            const double diameter = core::exact::pow(minTerm - u * (minTerm - maxTerm), -1.0 / SfdSlope);
            const double speed = 14.0 + 16.0 * unitHash(key ^ 0x04ULL);
            const double sinSq = std::clamp(unitHash(key ^ 0x05ULL), 0.011, 1.0);
            const double angle = core::exact::asin(std::sqrt(sinSq)) * (180.0 / std::numbers::pi);
            const double mixture = unitHash(key ^ 0x06ULL);
            const ImpactorKind kind = mixture < 0.80 ? ImpactorKind::Stony
                : (mixture < 0.92 ? ImpactorKind::Iron : ImpactorKind::Comet);
            const geometry::Vec3 direction = isotropicDirection(key ^ 0x07ULL);
            const geometry::Vec3 downrange = arrivalAzimuth(direction, key ^ 0x08ULL);
            bodies.push_back({core::scramble(key), arrival, direction, downrange, diameter, speed, angle, kind});
        }
    }
    std::sort(bodies.begin(), bodies.end(), [](const auto& a, const auto& b) { return a.arrivalYears < b.arrivalYears; });
    return bodies;
}

} // namespace derivean::impacts
