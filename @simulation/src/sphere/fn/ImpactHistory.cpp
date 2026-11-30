#include "sphere/fn/Impacts.hpp"

#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/fn/SphereTectonics.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double WindowYears = 10.0 * Myr;
constexpr double HistoryYears = 20.0e9;
constexpr size_t MaxPreservedCraters = 96;

double unitHash(uint64_t h) {
    return (double(scramble(h) >> 11) + 0.5) * (1.0 / 9007199254740992.0);
}

Vec3 isotropicDirection(uint64_t key) {
    const double z = 2.0 * unitHash(key ^ 0x101ULL) - 1.0;
    const double phi = 2.0 * std::numbers::pi * unitHash(key ^ 0x202ULL);
    const double r = std::sqrt(std::max(0.0, 1.0 - z * z));
    return {r * exact::cos(phi), r * exact::sin(phi), z};
}

Vec3 arrivalAzimuth(Vec3 u, uint64_t key) {
    const Vec3 ref = std::abs(u.z) < 0.9 ? Vec3{0.0, 0.0, 1.0} : Vec3{1.0, 0.0, 0.0};
    const Vec3 x = normalized(cross(ref, u));
    const double az = 2.0 * std::numbers::pi * unitHash(key ^ 0x303ULL);
    return x * exact::cos(az) + cross(u, x) * exact::sin(az);
}

Vec3 velocityAt(const SpherePlanet& planet, Vec3 at) {
    const TriangleSample tri = locateTriangle(*planet.grid, at);
    return planet.velocity[tri.v[0]] * tri.w[0] + planet.velocity[tri.v[1]] * tri.w[1]
         + planet.velocity[tri.v[2]] * tri.w[2];
}

} // namespace

double planetaryImpactFlux(double planetAgeYears) {
    const double tGyr = std::clamp(planetAgeYears * 1.0e-9, 0.0, 20.0);
    // Neukum & Ivanov (1994) / Hartmann (1970) exponential accretion decay + Late Heavy Bombardment (~0.65 Gyr).
    const double accretionTail = 420.0 * exact::exp(-4.6 * tGyr);
    const double lhbPulse = 110.0 * exact::exp(-exact::pow((tGyr - 0.65) / 0.14, 2.0));
    return 1.0 + accretionTail + lhbPulse;
}

std::vector<PrimordialImpactor> seedPrimordialImpactors(uint64_t seed) {
    std::vector<PrimordialImpactor> bodies;
    for (int w = 0; w < int(HistoryYears / WindowYears); ++w) {
        const double start = w * WindowYears;
        const double flux = planetaryImpactFlux(start + 0.5 * WindowYears);
        const int slots = std::clamp(int(std::ceil(0.45 * std::sqrt(flux))), 1, 8);
        const double sampleShare = std::clamp(0.32 * std::sqrt(flux) / slots, 0.05, 0.85);
        for (int s = 0; s < slots; ++s) {
            const uint64_t key = stream(seed, 0x494d5041435453ULL) ^ hash(uint64_t(w), uint64_t(s));
            if (unitHash(key ^ 0x01ULL) >= sampleShare) continue;
            const double arrival = start + unitHash(key ^ 0x02ULL) * WindowYears;
            const double size = std::max(1.0e-4, unitHash(key ^ 0x03ULL));
            const double early = 1.0 + 1.8 * exact::exp(-arrival / 1.1e9);
            const double diameter = std::clamp(180.0 * early * exact::pow(size, -0.44), 140.0, 26'000.0);
            const double speed = 14.0 + 16.0 * unitHash(key ^ 0x04ULL);
            const double sinSq = std::clamp(unitHash(key ^ 0x05ULL), 0.011, 1.0);
            const double angle = exact::asin(std::sqrt(sinSq)) * (180.0 / std::numbers::pi);
            const double mixture = unitHash(key ^ 0x06ULL);
            const ImpactorKind kind = mixture < 0.80 ? ImpactorKind::Stony
                : (mixture < 0.92 ? ImpactorKind::Iron : ImpactorKind::Comet);
            const Vec3 direction = isotropicDirection(key ^ 0x07ULL);
            const Vec3 downrange = arrivalAzimuth(direction, key ^ 0x08ULL);
            bodies.push_back({scramble(key), arrival, direction, downrange, diameter, speed, angle, kind});
        }
    }
    std::sort(bodies.begin(), bodies.end(), [](const auto& a, const auto& b) { return a.arrivalYears < b.arrivalYears; });
    return bodies;
}

bool stepPlanetaryImpacts(SpherePlanet& planet, double fromYears, double toYears, Workers* workers) {
    if (!planet.grid || toYears <= fromYears) return false;
    const IcoGrid& grid = *planet.grid;
    const double dt = toYears - fromYears;
    for (ImpactCrater& crater : planet.craters) {
        const Vec3 before = crater.unitDir;
        const double distance = dt / PlanetRadius;
        const Vec3 midpoint = normalized(before + velocityAt(planet, before) * (0.5 * distance));
        const Vec3 after = normalized(before + velocityAt(planet, midpoint) * distance);
        crater.unitDir = after;
        crater.impactDirTangent = crater.impactDirTangent - (before + after)
            * (dot(crater.impactDirTangent, after) / (1.0 + dot(before, after)));

        const int cell = locateCell(grid, after);
        const double melt = planet.magmaShare[cell];
        const double radiusKm = crater.radiusM / 1000.0;
        const double gardening = 1.0 / (1.8e9 * std::max(0.1, radiusKm));
        const double viscous = melt * melt / (8.0 * Myr);
        const double erased = slabVolumeAt(planet, cell) / (grid.area[cell] * 7100.0) / (28.0 * Myr);
        crater.freshness *= exact::exp(-dt * (gardening + viscous + erased));
    }
    std::erase_if(planet.craters, [](const ImpactCrater& crater) { return crater.freshness < 0.06; });

    if (!planet.impactors) return false;
    const auto& bodies = *planet.impactors;
    const auto first = std::upper_bound(bodies.begin(), bodies.end(), fromYears,
        [](double time, const PrimordialImpactor& body) { return time < body.arrivalYears; });
    if (first == bodies.end() || first->arrivalYears > toYears) return false;
    updateSphereAtmosphericDatum(planet, workers);
    for (auto it = first; it != bodies.end() && it->arrivalYears <= toYears; ++it) {
        const auto& body = *it;
        const size_t cell = size_t(locateCell(grid, body.direction));
        const auto environment = sphereImpactEnvironment(planet, cell);
        const auto sc = computeImpactScaling(body.diameterM, body.velocityKmS, body.angleDeg, body.kind, environment);
        if (sc.airburst || sc.finalDiameterM < 2000.0) continue;
        const double melt = planet.magmaShare[cell];
        if (melt >= 1.0 || (melt > 0.78 && sc.finalDiameterM < 60'000.0)) continue;
        planet.craters.push_back(ImpactCrater{
            .id = body.id,
            .unitDir = body.direction,
            .impactDirTangent = body.downrange,
            .kind = body.kind,
            .formedAtYears = body.arrivalYears,
            .impactAngleDeg = body.angleDeg,
            .ellipticity = sc.ellipticity,
            .radiusM = 0.5 * sc.finalDiameterM,
            .depthM = sc.depthM,
            .rimHeightM = sc.rimHeightM,
            .centralPeakM = sc.centralPeakM,
            .peakRingM = sc.peakRingM,
            .ejectaRadiusM = sc.ejectaRadiusM,
            .meltThicknessM = sc.meltThicknessM,
            .survivingMassKg = sc.survivingMassKg,
            .cosReach = exact::cos(std::min(std::numbers::pi, sc.ejectaRadiusM / PlanetRadius)),
            .energyJoules = sc.energyJoules,
        });
        if (sc.finalDiameterM >= 20'000.0 || sc.energyJoules >= 1.0e20) {
            planet.eventLedger.record(PlanetaryEventKind::LargeImpact, body.arrivalYears, body.direction,
                                      sc.energyJoules, sc.impactorMassKg + sc.ejectaDustKg,
                                      sc.finalDiameterM * 0.001);
        }
    }

    // The inspection limit applies only after each arrival has had its
    // one chance to excavate the committed rock surface.
    const bool excavated = applyCratersToPlanet(planet);
    if (planet.craters.size() > MaxPreservedCraters) {
        std::sort(planet.craters.begin(), planet.craters.end(), [](const auto& a, const auto& b) {
            const double scoreA = a.radiusM * a.freshness;
            const double scoreB = b.radiusM * b.freshness;
            return scoreA != scoreB ? scoreA > scoreB : a.id < b.id;
        });
        planet.craters.resize(MaxPreservedCraters);
    }
    return excavated;
}

} // namespace derivean::sim
