#include "mantle/fn/SilicateThermal.hpp"
#include "sphere/fn/Impacts.hpp"

#include "astronomy/constant/DeepTime.hpp"
#include "core/fn/Exact.hpp"
#include "core/fn/Hash.hpp"
#include "geometry/constant/Sphere.hpp"
#include "chronology/constant/Timeline.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereSurface.hpp"
#include "sphere/fn/SphereTectonics.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::sim {
namespace {

constexpr double WindowYears = 10.0 * chronology::Myr;
constexpr double HistoryYears = 20.0e9;
constexpr size_t MaxPreservedCraters = 96;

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

geometry::Vec3 velocityAt(const planet::Planet& planet, geometry::Vec3 at) {
    const grid::TriangleSample tri = grid::locateTriangle(*planet.grid, at);
    return planet.lid.velocity[tri.v[0]] * tri.w[0] + planet.lid.velocity[tri.v[1]] * tri.w[1]
         + planet.lid.velocity[tri.v[2]] * tri.w[2];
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

void advanceCrater(const planet::Planet& planet, impacts::ImpactCrater& crater, double dt) {
    if (!(dt > 0.0)) return;
    const grid::IcoGrid& grid = *planet.grid;
    const geometry::Vec3 before = crater.unitDir;
    const double distance = dt / geometry::PlanetRadius;
    const geometry::Vec3 midpoint = normalized(before + velocityAt(planet, before) * (0.5 * distance));
    const geometry::Vec3 after = normalized(before + velocityAt(planet, midpoint) * distance);
    crater.unitDir = after;
    crater.impactDirTangent = crater.impactDirTangent - (before + after)
        * (dot(crater.impactDirTangent, after) / (1.0 + dot(before, after)));

    const int cell = grid::locateCell(grid, after);
    const size_t ci = size_t(cell);
    const double melt = planet.crust.magmaShare[ci];
    const double radiusKm = std::max(0.2, crater.radiusM / 1000.0);
    const double depthM = std::max(50.0, crater.depthM);
    // Couple crater erasure to subaerial fluvial runoff (gated by !submerged so abyssal
    // seafloor craters are not eroded by rain, using committed riverDischarge rather than
    // publishSurface-only precipitation for bit-exact seek determinism), tectonic strain
    // rate, subduction recycling, and warm/molten viscous relaxation (W4-C3).
    const bool submerged = sphereExposedSurfaceAt(planet, ci) > planet.topography.elevation[ci];
    const double runoffMPerYr = (!submerged && planet.ocean.surfaceWater > 0.0 && planet.hydrology.riverDischarge.size() == size_t(grid.cells))
        ? std::min(5.0, std::max(0.0, double(planet.hydrology.riverDischarge[ci]) / grid.area[ci])) : 0.0;
    const double slope = planet.topography.macroGrad.size() == size_t(grid.cells) ? length(planet.topography.macroGrad[ci]) : 0.0;
    const double erosiveRateMPerYr = 5.0e-6 * runoffMPerYr * (1.0 + 15.0 * slope);
    const double erosion = erosiveRateMPerYr / depthM;
    const double tectonicShear = planet.lid.strainRate.size() == size_t(grid.cells)
        ? 0.25 * std::max(0.0, double(planet.lid.strainRate[ci])) : 0.0;
    const double lidKm = planet.lid.solidLid.size() == size_t(grid.cells) ? double(planet.lid.solidLid[ci]) * 0.001 : 60.0;
    const double thermalRelax = lidKm < 25.0 ? ((25.0 - lidKm) / 25.0) / (45.0 * chronology::Myr) : 0.0;
    const double gardening = 1.0 / (2.5e9 * radiusKm);
    const double viscous = melt * melt / (8.0 * chronology::Myr) + thermalRelax;
    const double erased = slabVolumeAt(planet, ci) / (grid.area[ci] * 7100.0) / (28.0 * chronology::Myr);
    crater.freshness *= core::exact::exp(-dt * (gardening + erosion + tectonicShear + viscous + erased));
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

std::vector<impacts::PrimordialImpactor> seedPrimordialImpactors(uint64_t seed) {
    std::vector<impacts::PrimordialImpactor> bodies;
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
            const impacts::ImpactorKind kind = mixture < 0.80 ? impacts::ImpactorKind::Stony
                : (mixture < 0.92 ? impacts::ImpactorKind::Iron : impacts::ImpactorKind::Comet);
            const geometry::Vec3 direction = isotropicDirection(key ^ 0x07ULL);
            const geometry::Vec3 downrange = arrivalAzimuth(direction, key ^ 0x08ULL);
            bodies.push_back({core::scramble(key), arrival, direction, downrange, diameter, speed, angle, kind});
        }
    }
    std::sort(bodies.begin(), bodies.end(), [](const auto& a, const auto& b) { return a.arrivalYears < b.arrivalYears; });
    return bodies;
}

bool stepPlanetaryImpacts(planet::Planet& planet, double fromYears, double toYears, core::Workers* workers) {
    if (!planet.grid || toYears <= fromYears) return false;
    const grid::IcoGrid& grid = *planet.grid;
    const double dt = toYears - fromYears;
    for (impacts::ImpactCrater& crater : planet.impacts.craters) {
        advanceCrater(planet, crater, dt);
    }
    std::erase_if(planet.impacts.craters, [](const impacts::ImpactCrater& crater) { return crater.freshness < 0.06; });

    if (!planet.impacts.impactors) return false;
    const auto& bodies = *planet.impacts.impactors;
    const auto first = std::upper_bound(bodies.begin(), bodies.end(), fromYears,
        [](double time, const impacts::PrimordialImpactor& body) { return time < body.arrivalYears; });
    if (first == bodies.end() || first->arrivalYears > toYears) return false;
    bool datumUpdated = false;
    const size_t newStart = planet.impacts.craters.size();
    constexpr double SphereAreaM2 = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    // Senshu et al. (2002) Eq. 11 / Marchi et al. (2014) shock-heating retention into
    // magma ocean / mantle (~30% of kinetic energy on molten targets; 15% deep mantle
    // share on solid giant impacts where melt sheets & ocean vaporization are separate).
    constexpr double MoltenImpactHeatFraction = 0.30;
    constexpr double SolidGiantMantleHeatFraction = 0.15;
    for (auto it = first; it != bodies.end() && it->arrivalYears <= toYears; ++it) {
        const auto& body = *it;
        const size_t cell = size_t(grid::locateCell(grid, body.direction));
        const double melt = planet.crust.magmaShare[cell];
        if (!datumUpdated) {
            updateSphereAtmosphericDatum(planet, workers);
            datumUpdated = true;
        }
        const auto environment = sphereImpactEnvironment(planet, cell);
        const auto sc = computeImpactScaling(body.diameterM, body.velocityKmS, body.angleDeg, body.kind, environment);
        if (sc.airburst) continue;

        // Inject conserved shock-heating enthalpy into mantle/magma ocean even when the
        // target surface is fully molten (Marchi et al. 2014, Nature 511, 578-582).
        const double strikeEnergyJ = 0.5 * sc.impactorMassKg * sc.surfaceVelocityMs * sc.surfaceVelocityMs;
        if (strikeEnergyJ > 0.0 && (melt >= 1.0 || strikeEnergyJ >= 1.0e22)) {
            const double heatShare = (melt >= 1.0) ? MoltenImpactHeatFraction : SolidGiantMantleHeatFraction;
            const double dEnthalpyJm2 = (heatShare * strikeEnergyJ) / SphereAreaM2;
            const double beforeH = mantle::mantleEnthalpyJm2(planet.state.mantlePotentialKelvin);
            planet.state.mantlePotentialKelvin = mantle::mantlePotentialFromEnthalpy(beforeH + dEnthalpyJm2);
        }
        if (sc.finalDiameterM >= 20'000.0 || sc.energyJoules >= 1.0e20) {
            planet.events.record(planet::PlanetaryEventKind::LargeImpact, body.arrivalYears, body.direction,
                                      sc.energyJoules, sc.impactorMassKg + sc.ejectaDustKg,
                                      sc.finalDiameterM * 0.001);
        }
        if (melt >= 1.0 || sc.finalDiameterM < 2000.0) continue;
        if (melt > 0.78 && sc.finalDiameterM < 60'000.0) continue;
        planet.impacts.craters.push_back(impacts::ImpactCrater{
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
            .cosReach = core::exact::cos(std::min(std::numbers::pi, sc.ejectaRadiusM / geometry::PlanetRadius)),
            .energyJoules = sc.energyJoules,
        });
    }

    // Excavate freshly arrived craters at arrival freshness (1.0), then advance them over
    // the exact remaining interval (toYears - formedAtYears) so crater freshness and drift
    // are strictly invariant to geological step batching.
    const bool excavated = applyCratersToPlanet(planet);
    for (size_t i = newStart; i < planet.impacts.craters.size(); ++i) {
        const double elapsed = toYears - planet.impacts.craters[i].formedAtYears;
        if (elapsed > 0.0) advanceCrater(planet, planet.impacts.craters[i], elapsed);
    }
    std::erase_if(planet.impacts.craters, [](const impacts::ImpactCrater& crater) { return crater.freshness < 0.06; });
    if (planet.impacts.craters.size() > MaxPreservedCraters) {
        std::sort(planet.impacts.craters.begin(), planet.impacts.craters.end(), [](const auto& a, const auto& b) {
            const double scoreA = a.radiusM * a.freshness;
            const double scoreB = b.radiusM * b.freshness;
            return scoreA != scoreB ? scoreA > scoreB : a.id < b.id;
        });
        planet.impacts.craters.resize(MaxPreservedCraters);
    }
    return excavated;
}

} // namespace derivean::sim
