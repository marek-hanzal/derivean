#include "sphere/fn/SphereSurface.hpp"
#include "core/fn/Exact.hpp"

#include "core/fn/Noise.hpp"
#include "core/service/Workers.hpp"
#include "geometry/constant/Sphere.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/fn/IcoGrid.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::sim {
namespace {

constexpr double BasaltDensity = 2990.0;      // kg/m³ oceanic basalt/gabbro
constexpr double FelsicDensity = 2835.0;      // kg/m³ whole-crust continental average (Christensen & Mooney 1995)
constexpr double SedimentDensity = 2550.0;    // kg/m³
constexpr double ReferenceDatum = -5800.0;    // m baseline reference depth

} // namespace

double sedimentVolume(double felsic, double basalt) {
    return (felsic * FelsicDensity + basalt * BasaltDensity) / SedimentDensity;
}

double sedimentVolume(const SpherePlanet& planet, size_t cell) {
    return sedimentVolume(planet.sediment[cell], planet.basaltSediment.empty() ? 0.0 : planet.basaltSediment[cell]);
}

void updateSphereElevation(SpherePlanet& planet, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const int32_t n = grid.cells;

    // Cache static seed/geometry-only intracratonic rift & endorheic basin factor once per planet.
    if (planet.cratonBasinFactor.size() != size_t(n)) {
        planet.cratonBasinFactor.resize(size_t(n));
        const auto buildBasin = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                const Vec3 u = grid.centre[i];
                Vec3 ur = u;
                rotateNoise3(ur.x, ur.y, ur.z);
                // Warp rift trace organically across the continent.
                const double wx = gradientNoise3(planet.seed ^ 0x6a11ULL, u.x * 3.4, u.y * 3.4, u.z * 3.4);
                const double wy = gradientNoise3(planet.seed ^ 0x6a22ULL, ur.x * 3.4 + 2.1, ur.y * 3.4 - 1.3, ur.z * 3.4 + 0.9);
                const double wz = gradientNoise3(planet.seed ^ 0x6a33ULL, u.x * 3.4 - 1.7, u.y * 3.4 + 2.5, u.z * 3.4 - 1.1);
                const Vec3 uw = normalized(u + Vec3{wx, wy, wz} * 0.085);

                // A. Continental rift graben trough (~150-240 km wide) with raised +240 m rift-shoulder flanks.
                const double riftProv = std::clamp((gradientNoise3(planet.seed ^ 0x6b01ULL, u.x * 2.4, u.y * 2.4, u.z * 2.4) + 0.12) / 0.58, 0.0, 1.0);
                const double rVal = std::abs(gradientNoise3(planet.seed ^ 0x6b11ULL, uw.x * 7.2, uw.y * 7.2, uw.z * 7.2));
                const double trough = std::clamp((0.15 - rVal) / 0.15, 0.0, 1.0);
                const double troughS = trough * trough * (3.0 - 2.0 * trough);
                const double shoulder = exact::exp(-exact::pow((rVal - 0.21) / 0.085, 2.0));
                double factor = (240.0 * shoulder - 1150.0 * troughS) * riftProv;

                // B. Closed endorheic tectonic depression basins (~160-280 km across, dropping -600..-1050 m).
                const double bNoise = gradientNoise3(planet.seed ^ 0x6c11ULL, ur.x * 8.6, ur.y * 8.6, ur.z * 8.6);
                if (bNoise > 0.24) {
                    const double bq = std::clamp((bNoise - 0.24) / 0.44, 0.0, 1.0);
                    const double bSmooth = bq * bq * (3.0 - 2.0 * bq);
                    factor -= 1020.0 * bSmooth;
                }
                planet.cratonBasinFactor[i] = factor;
            }
        };
        if (workers && n >= 4096) workers->parallelFor(n, buildBasin, 2048);
        else buildBasin(0, n);
    }

    const auto evalElev = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const double invA = 1.0 / grid.area[i];
            const double hf = planet.felsic[i] * invA;
            const double hb = planet.basalt[i] * invA;
            const double hs = sedimentVolume(planet, i) * invA;
            const double total = hf + hb + hs;
            planet.crust[i] = float(total);

            // Airy isostasy: buoyant felsic/sediment float high; dense ageing basalt subsides thermally.
            const double buoyF = hf * (MantleDensity - FelsicDensity) / MantleDensity;
            const double buoyB = hb * (MantleDensity - BasaltDensity) / MantleDensity;
            const double buoyS = hs * (MantleDensity - SedimentDensity) / MantleDensity;
            const double oceanShare = std::clamp(1.0 - hf / 14000.0, 0.0, 1.0);
            // Tuned square-root subsidence and hard cap, inspired by Parsons–Sclater. See the
            // calibration and its limits in docs/simulation/sphere-surface.md.
            const double ageMyr = std::clamp(double(planet.crustAge[i]) / Myr, 0.0, 180.0);
            const double subsidence = 2400.0 * std::sqrt(ageMyr / 180.0) * oceanShare;
            // Subduction slab flexure bends convergent lithosphere down into deep trenches (-2.0..-3.6 km).
            const double conv = std::max(0.0, -double(planet.divergence[i]));
            const double trench = 3400.0 * std::clamp(conv * 2.4e7, 0.0, 1.0) * (0.35 + 0.65 * oceanShare);
            // Extensional lithospheric necking drops continental rift grabens (-400..-1450 m, including sub-sea rifts!).
            const double divPos = std::max(0.0, double(planet.divergence[i]));
            const double riftFlex = 1450.0 * std::clamp(divPos * 2.2e7, 0.0, 1.0) * (1.0 - 0.75 * oceanShare);
            // Dynamic topography from mantle thermal buoyancy (~1.8 m/K on rigid lithosphere,
            // collapsing to gentle ~0.12 m/K thermal expansion swells on a liquid magma ocean).
            const double magma = i < planet.magmaShare.size() ? std::clamp(double(planet.magmaShare[i]), 0.0, 1.0) : 0.0;
            const double dynScale = std::lerp(1.8, 0.12, magma);
            const double dynTopo = dynScale * double(planet.mantleTemp[i]);

            // Intracratonic failed rifts & endorheic collapse basins grow with craton felsic maturity without altering mass.
            const double basinMaturity = std::clamp((planet.state.felsicMaturity - 0.25) / 0.75, 0.0, 1.0);
            const double contInterior = std::clamp((hf - 10500.0) / 8500.0, 0.0, 1.0) * (1.0 - oceanShare) * basinMaturity;
            const double cratonBasin = contInterior > 0.02 ? planet.cratonBasinFactor[i] * contInterior : 0.0;

            planet.elevation[i] = float(ReferenceDatum + buoyF + buoyB + buoyS - subsidence - trench - riftFlex + dynTopo + cratonBasin);
        }
    };
    if (workers && n >= 4096) workers->parallelFor(n, evalElev, 4096);
    else evalElev(0, n);

    // Precompute smooth area-weighted per-vertex tangent elevation gradients so continuous SphereQuery
    // never suffers C⁰ slope discontinuities across 111 km icosahedral triangle edges.
    planet.macroGrad.assign(size_t(n), Vec3{});
    std::vector<double> wSum(size_t(n), 0.0);
    for (const IcoTriangle& t : grid.triangles) {
        const size_t i0 = size_t(t.v[0]), i1 = size_t(t.v[1]), i2 = size_t(t.v[2]);
        const Vec3 p0 = grid.centre[i0], p1 = grid.centre[i1], p2 = grid.centre[i2];
        const Vec3 e0 = p1 - p0, e1 = p2 - p0;
        const Vec3 cr = cross(e0, e1);
        const double area2 = dot(cr, cr);
        if (area2 < 1e-18) continue;
        const double area = std::sqrt(area2);
        const double h0 = double(planet.elevation[i0]);
        const double dh1 = double(planet.elevation[i1]) - h0;
        const double dh2 = double(planet.elevation[i2]) - h0;
        const Vec3 g = (cross(e1, cr) * dh1 + cross(cr, e0) * dh2) * (1.0 / (area2 * PlanetRadius));
        planet.macroGrad[i0] = planet.macroGrad[i0] + g * area; wSum[i0] += area;
        planet.macroGrad[i1] = planet.macroGrad[i1] + g * area; wSum[i1] += area;
        planet.macroGrad[i2] = planet.macroGrad[i2] + g * area; wSum[i2] += area;
    }
    for (int32_t c = 0; c < n; ++c) {
        const size_t i = size_t(c);
        if (wSum[i] > 0.0) {
            const Vec3 u = grid.centre[i];
            const Vec3 g = planet.macroGrad[i] * (1.0 / wSum[i]);
            planet.macroGrad[i] = g - u * dot(g, u);
        }
    }
}

double budgetError(const SpherePlanet& planet) {
    double felsic = planet.ledger.interiorFelsic;
    double basalt = planet.ledger.interiorBasalt;
    for (size_t i = 0; i < planet.felsic.size(); ++i) {
        felsic += planet.felsic[i] + planet.sediment[i];
        basalt += planet.basalt[i] + (planet.basaltSediment.empty() ? 0.0 : planet.basaltSediment[i]);
    }
    const double ef = planet.ledger.initialFelsic > 0 ? std::abs(felsic - planet.ledger.initialFelsic) / planet.ledger.initialFelsic : 0;
    const double eb = planet.ledger.initialBasalt > 0 ? std::abs(basalt - planet.ledger.initialBasalt) / planet.ledger.initialBasalt : 0;
    return std::max(ef, eb);
}

} // namespace derivean::sim
