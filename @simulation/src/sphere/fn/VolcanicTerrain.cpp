#include "sphere/fn/VolcanicTerrain.hpp"

#include "core/fn/Exact.hpp"
#include "geometry/fn/Frame.hpp"
#include "sphere/fn/GeoEvents.hpp"
#include "sphere/fn/SphereQuery.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::sim {
namespace {

double smooth(double x) { return x * x * (3.0 - 2.0 * x); }

// A compact summit and tapering flank, with a crater cut into the summit. Steep near
// the rim, gentle toward the apron. See the stratovolcano and shield credit.
VolcanicRelief profile(const VolcanicVent& vent, double distance) {
    const double crater = distance / vent.craterRadiusM;
    const double flank = distance / vent.baseRadiusM;
    const double fringe = 1.0 - flank;
    const double flankHeight = vent.heightM * fringe * fringe * fringe * (1.0 + 3.0 * flank);
    const double flankSlope = -12.0 * vent.heightM * flank * fringe * fringe / vent.baseRadiusM;
    const double rimBlend = std::clamp(crater, 0.0, 1.0);
    const double cut = vent.craterDepthM * (1.0 - smooth(rimBlend));
    const double slope = flankSlope + vent.craterDepthM * 6.0 * rimBlend * (1.0 - rimBlend) / vent.craterRadiusM;
    return {flankHeight - cut, std::abs(slope), vent.site.silicic};
}

} // namespace

void locateVolcanicVents(SpherePlanet& planet) {
    // On a molten world there are no persistent subaerial cones. Active vents can emerge once
    // its crust has solidified. Established conduits are fixed through later erosion steps.
    if (!planet.tectonics.nucleated || !planet.grid) return;
    if (planet.volcanicVents.empty()) {
        const auto candidates = extractGeoSites(planet);
        std::vector<VolcanicVent> built;
        constexpr std::array<std::array<double, 2>, 13> Offsets{{
            {0, 0}, {0.5, 0}, {-0.5, 0}, {0, 0.5}, {0, -0.5},
            {1, 0}, {-1, 0}, {0, 1}, {0, -1}, {0.7, 0.7}, {-0.7, 0.7}, {0.7, -0.7}, {-0.7, -0.7},
        }};
        for (GeoSite candidate : candidates) {
            if (candidate.kind != GeoEventKind::Eruption) continue;
            const SurfaceFrame frame = geographicFrame(candidate.unitDir);
            const double search = std::min(20'000.0, 0.20 * planet.grid->meanSpacing) / PlanetRadius;
            double best = -1e30;
            Vec3 location = candidate.unitDir;
            double sourceGround = planet.elevation[size_t(candidate.cell)];
            for (const auto& offset : Offsets) {
                const Vec3 u = normalized(candidate.unitDir + (frame.first * offset[0] + frame.second * offset[1]) * search);
                const auto terrain = sampleSphereTerrain(planet, u, nullptr, 300.0);
                const bool wet = sphereWaterSurface(terrain) > terrain.ground;
                const double score = terrain.ground - 750.0 * terrain.slope - 1200.0 * terrain.valley
                                   - (wet != candidate.submarine ? 8000.0 : 0.0);
                if (score > best) best = score, location = u, sourceGround = terrain.ground;
            }
            candidate.unitDir = location;
            if (!candidate.silicic) {
                // Local overburden of a mafic plumbing system varies with the actual terrain.
                // Two equally active ridge provinces can therefore store different melt volumes.
                const double reliefM = sourceGround - planet.elevation[size_t(candidate.cell)];
                candidate.chamberM3 *= 1.0 + 0.40 * exact::tanh(reliefM / 450.0);
            }
            const double relativeChamber = std::clamp(exact::log10(candidate.chamberM3 / 2e8) / 2.6, 0.0, 1.0);
            const double height = candidate.silicic ? 950.0 + 1050.0 * relativeChamber : 340.0 + 430.0 * relativeChamber;
            const double radius = candidate.silicic ? 5800.0 + 3800.0 * relativeChamber : 7900.0 + 5600.0 * relativeChamber;
            // An ordinary shield vent has a pit of hundreds of metres, rather than the
            // kilometer-scale caldera of an emptied large chamber (Pu‘u ‘Ō‘ō, credits/volcanism.md).
            const double craterRadius = (candidate.silicic ? 0.064 : 0.018 + 0.015 * relativeChamber) * radius;
            const double craterDepth = (candidate.silicic ? 0.20 : 0.042) * height;
            built.push_back({candidate, radius, height, craterRadius, craterDepth});
        }
        planet.volcanicVents = std::move(built);
        if (planet.volcanicVents.empty()) return;
        const IcoGrid& grid = *planet.grid;
        planet.volcanicVentByCell.assign(size_t(grid.cells), int16_t{-1});
        // Preserve the source indices first, even when two coarse cells share a lookup neighbor.
        for (size_t i = 0; i < planet.volcanicVents.size(); ++i) {
            const size_t cell = size_t(planet.volcanicVents[i].site.cell);
            planet.volcanicVentByCell[cell] = int16_t(i);
        }
        for (size_t i = 0; i < planet.volcanicVents.size(); ++i) {
            const size_t cell = size_t(planet.volcanicVents[i].site.cell);
            for (const int32_t neighbor : grid.neighbors[cell]) {
                if (neighbor >= 0 && planet.volcanicVentByCell[size_t(neighbor)] < 0)
                    planet.volcanicVentByCell[size_t(neighbor)] = int16_t(i);
            }
        }
    }
    for (VolcanicVent& vent : planet.volcanicVents) {
        auto& site = vent.site;
        const auto terrain = sampleSphereTerrain(planet, site.unitDir);
        const auto& deposit = terrain.volcanicDeposit;
        site.ventElevationM = terrain.ground - deposit.lavaM - deposit.pyroclastM + deposit.iceMeltM;
        site.submarine = sphereWaterSurface(terrain) > terrain.ground;
    }
}

VolcanicRelief volcanicReliefAt(const SpherePlanet& planet, const TriangleSample& tri, Vec3 unitDir, double filterMeters) {
    if (planet.volcanicVentByCell.empty() || filterMeters >= 12'200.0) return {};
    int16_t tested = -1;
    for (const int32_t cell : tri.v) {
        const int16_t index = planet.volcanicVentByCell[size_t(cell)];
        if (index < 0 || index == tested) continue;
        tested = index;
        const VolcanicVent& vent = planet.volcanicVents[size_t(index)];
        const Vec3 chord = (unitDir - vent.site.unitDir) * PlanetRadius;
        const double distSq = dot(chord, chord);
        if (distSq >= vent.baseRadiusM * vent.baseRadiusM || filterMeters >= vent.baseRadiusM * 0.9) continue;
        const double distance = std::sqrt(distSq);
        const double footprint = 1.0 - smooth(std::clamp(filterMeters / (vent.baseRadiusM * 0.9), 0.0, 1.0));
        VolcanicRelief relief = profile(vent, distance);
        // The sub-cell crater dissipates gradually at coarser LODs.
        const double craterWeight = smooth(std::clamp(filterMeters / vent.craterRadiusM, 0.0, 1.0));
        if (distance < vent.craterRadiusM) {
            relief.riseM += (vent.heightM - relief.riseM) * craterWeight;
            relief.slope *= 1.0 - craterWeight;
        }
        relief.riseM *= footprint;
        relief.slope *= footprint;
        return relief;
    }
    return {};
}

} // namespace derivean::sim
