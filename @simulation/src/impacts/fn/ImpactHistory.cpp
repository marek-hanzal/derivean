#include "impacts/fn/Impacts.hpp"

#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "weather/fn/Climate.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::impacts {
namespace {

constexpr size_t MaxPreservedCraters = 96;
// Internal crater advection/decay cadence: <= 0.05 Myr and <= 10 km SI displacement per substep,
// with 10-level Voronoi boundary-crossing bisection (~49 yr crossing resolution), ensuring
// batched vs split evolution on moving heterogeneous terrain agrees within < 1e-3 relative error.
constexpr double kMaxCraterSubstepYears = 0.05 * chronology::Myr;
constexpr double kMaxCraterStepMeters = 10'000.0;
constexpr int kBoundaryBisectDepth = 10;

geometry::Vec3 velocityAt(const ImpactContext& ctx, geometry::Vec3 unitDir, int32_t& triHint, int32_t& lastFace) {
    const grid::TriangleSample tri = grid::locateTriangleUnit(*ctx.grid, unitDir, triHint, &lastFace, lastFace);
    triHint = tri.v[0];
    return ctx.lid.velocity[tri.v[0]] * tri.w[0] + ctx.lid.velocity[tri.v[1]] * tri.w[1]
         + ctx.lid.velocity[tri.v[2]] * tri.w[2];
}

double craterDecayRate(const ImpactContext& ctx, const ImpactCrater& crater, size_t ci) {
    const grid::IcoGrid& grid = *ctx.grid;
    const double melt = ctx.crust.magmaShare[ci];
    const double radiusKm = std::max(0.2, crater.radiusM / 1000.0);
    const double depthM = std::max(50.0, crater.depthM);
    // Couple crater erasure to subaerial fluvial runoff (gated by !submerged so abyssal
    // seafloor craters are not eroded by rain, using committed riverDischarge rather than
    // publishSurface-only precipitation for bit-exact seek determinism), tectonic strain
    // rate, subduction recycling, and warm/molten viscous relaxation (W4-C3).
    const bool submerged = ocean::exposedSurfaceAt(ctx.ocean, ctx.topography.elevation, ctx.hydrology.freshwaterLevel, ci) > ctx.topography.elevation[ci];
    const double runoffMPerYr = (!submerged && ctx.ocean.surfaceWater > 0.0 && ctx.hydrology.riverDischarge.size() == size_t(grid.cells))
        ? std::min(5.0, std::max(0.0, double(ctx.hydrology.riverDischarge[ci]) / grid.area[ci])) : 0.0;
    const double slope = ctx.topography.macroGrad.size() == size_t(grid.cells) ? length(ctx.topography.macroGrad[ci]) : 0.0;
    const double erosiveRateMPerYr = 5.0e-6 * runoffMPerYr * (1.0 + 15.0 * slope);
    const double erosion = erosiveRateMPerYr / depthM;
    const double tectonicShear = ctx.lid.strainRate.size() == size_t(grid.cells)
        ? 0.25 * std::max(0.0, double(ctx.lid.strainRate[ci])) : 0.0;
    const double lidKm = ctx.lid.solidLid.size() == size_t(grid.cells) ? double(ctx.lid.solidLid[ci]) * 0.001 : 60.0;
    const double thermalRelax = lidKm < 25.0 ? ((25.0 - lidKm) / 25.0) / (45.0 * chronology::Myr) : 0.0;
    const double gardening = 1.0 / (2.5e9 * radiusKm);
    const double viscous = melt * melt / (8.0 * chronology::Myr) + thermalRelax;
    const double erased = tectonics::slabVolumeAt(ctx.tectonics, ci) / (grid.area[ci] * 7100.0) / (28.0 * chronology::Myr);
    return gardening + erosion + tectonicShear + viscous + erased;
}

// Spherical Voronoi cells are geodesically convex: when both endpoints lie in the same cell,
// the entire great-circle segment stays inside that cell; otherwise bisect to resolve crossing time.
double integrateDecaySegment(const ImpactContext& ctx, const ImpactCrater& crater,
                             geometry::Vec3 a, int32_t cellA, geometry::Vec3 b, int32_t cellB,
                             double segDt, int depth) {
    if (cellA == cellB) return segDt * craterDecayRate(ctx, crater, size_t(cellA));
    if (depth <= 0) {
        return 0.5 * segDt * (craterDecayRate(ctx, crater, size_t(cellA))
                            + craterDecayRate(ctx, crater, size_t(cellB)));
    }
    const geometry::Vec3 mid = normalized(a + b);
    const int32_t cellMid = grid::locateCellUnit(*ctx.grid, mid, cellA);
    return integrateDecaySegment(ctx, crater, a, cellA, mid, cellMid, 0.5 * segDt, depth - 1)
         + integrateDecaySegment(ctx, crater, mid, cellMid, b, cellB, 0.5 * segDt, depth - 1);
}

void advanceCrater(const ImpactContext& ctx, ImpactCrater& crater, double dt) {
    if (!(dt > 0.0)) return;
    const grid::IcoGrid& grid = *ctx.grid;
    crater.unitDir = normalized(crater.unitDir);
    int32_t cell = grid::locateCellUnit(grid, crater.unitDir);
    int32_t triHint = cell;
    int32_t lastFace = -1;

    double remaining = dt;
    double totalDecay = 0.0;
    while (remaining > 0.0) {
        const geometry::Vec3 before = crater.unitDir;
        const geometry::Vec3 vBefore = velocityAt(ctx, before, triHint, lastFace);
        const double speedSq = dot(vBefore, vBefore);
        if (speedSq == 0.0) {
            totalDecay += remaining * craterDecayRate(ctx, crater, size_t(cell));
            break;
        }
        double stepDt = std::min(remaining, kMaxCraterSubstepYears);
        const double spatialDt = std::max(1.0, kMaxCraterStepMeters / std::sqrt(speedSq));
        stepDt = std::min(stepDt, spatialDt);
        if (remaining - stepDt <= 1e-9 * kMaxCraterSubstepYears) stepDt = remaining;

        const double distance = stepDt / geometry::PlanetRadius;
        const geometry::Vec3 midpoint = normalized(before + vBefore * (0.5 * distance));
        const geometry::Vec3 vMid = velocityAt(ctx, midpoint, triHint, lastFace);
        const geometry::Vec3 after = normalized(before + vMid * distance);
        crater.unitDir = after;
        const double denom = 1.0 + dot(before, after);
        if (denom > 1e-12) {
            crater.impactDirTangent = crater.impactDirTangent - (before + after)
                * (dot(crater.impactDirTangent, after) / denom);
        }

        const int32_t cellAfter = grid::locateCellUnit(grid, after, cell);
        totalDecay += integrateDecaySegment(ctx, crater, before, cell, after, cellAfter, stepDt, kBoundaryBisectDepth);
        cell = cellAfter;
        remaining -= stepDt;
    }
    crater.freshness *= core::exact::exp(-totalDecay);
}

} // namespace

bool stepPlanetaryImpacts(ImpactContext& ctx, double fromYears, double toYears, core::Workers* workers,
                          std::vector<ImpactShock>* outShocks) {
    if (!ctx.grid || toYears <= fromYears) return false;
    const grid::IcoGrid& grid = *ctx.grid;
    const double dt = toYears - fromYears;
    for (ImpactCrater& crater : ctx.impacts.craters) {
        advanceCrater(ctx, crater, dt);
    }
    std::erase_if(ctx.impacts.craters, [](const ImpactCrater& crater) { return crater.freshness < 0.06; });

    if (!ctx.impacts.impactors) return false;
    const auto& bodies = *ctx.impacts.impactors;
    const auto first = std::upper_bound(bodies.begin(), bodies.end(), fromYears,
        [](double time, const PrimordialImpactor& body) { return time < body.arrivalYears; });
    if (first == bodies.end() || first->arrivalYears > toYears) return false;
    bool datumUpdated = false;
    const size_t newStart = ctx.impacts.craters.size();
    constexpr double PlanetAreaM2 = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    // Senshu et al. (2002) Eq. 11 / Marchi et al. (2014) shock-heating retention into
    // magma ocean / mantle (~30% of kinetic energy on molten targets; 15% deep mantle
    // share on solid giant impacts where melt sheets & ocean vaporization are separate).
    constexpr double MoltenImpactHeatFraction = 0.30;
    constexpr double SolidGiantMantleHeatFraction = 0.15;
    for (auto it = first; it != bodies.end() && it->arrivalYears <= toYears; ++it) {
        const auto& body = *it;
        const size_t cell = size_t(grid::locateCell(grid, body.direction));
        const double melt = ctx.crust.magmaShare[cell];
        if (!datumUpdated) {
            auto climateCtx = ctx.climateContext();
            weather::updateAtmosphericDatum(climateCtx, workers);
            datumUpdated = true;
        }
        const auto environment = impactEnvironment(ctx.view(), cell);
        const auto sc = computeImpactScaling(body.diameterM, body.velocityKmS, body.angleDeg, body.kind, environment);
        if (sc.airburst) continue;

        // Inject conserved shock-heating enthalpy into mantle/magma ocean even when the
        // target surface is fully molten (Marchi et al. 2014, Nature 511, 578-582).
        const double strikeEnergyJ = 0.5 * sc.impactorMassKg * sc.surfaceVelocityMs * sc.surfaceVelocityMs;
        if (strikeEnergyJ > 0.0 && (melt >= 1.0 || strikeEnergyJ >= 1.0e22)) {
            const double heatShare = (melt >= 1.0) ? MoltenImpactHeatFraction : SolidGiantMantleHeatFraction;
            const double dEnthalpyJm2 = (heatShare * strikeEnergyJ) / PlanetAreaM2;
            const double beforeH = mantle::mantleEnthalpyJm2(ctx.mantlePotentialKelvin);
            ctx.mantlePotentialKelvin = mantle::mantlePotentialFromEnthalpy(beforeH + dEnthalpyJm2);
        }
        if (outShocks && (sc.finalDiameterM >= 20'000.0 || sc.energyJoules >= 1.0e20)) {
            outShocks->push_back(ImpactShock{
                .ageYears = body.arrivalYears,
                .unitDir = body.direction,
                .kineticEnergyJ = sc.energyJoules,
                .ejectaMassKg = sc.impactorMassKg + sc.ejectaDustKg,
                .craterDiameterKm = sc.finalDiameterM * 0.001,
            });
        }
        if (melt >= 1.0 || sc.finalDiameterM < 2000.0) continue;
        if (melt > 0.78 && sc.finalDiameterM < 60'000.0) continue;
        ctx.impacts.craters.push_back(ImpactCrater{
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
    const bool excavated = applyCratersToPlanet(ctx);
    for (size_t i = newStart; i < ctx.impacts.craters.size(); ++i) {
        const double elapsed = toYears - ctx.impacts.craters[i].formedAtYears;
        if (elapsed > 0.0) advanceCrater(ctx, ctx.impacts.craters[i], elapsed);
    }
    std::erase_if(ctx.impacts.craters, [](const ImpactCrater& crater) { return crater.freshness < 0.06; });
    if (ctx.impacts.craters.size() > MaxPreservedCraters) {
        std::sort(ctx.impacts.craters.begin(), ctx.impacts.craters.end(), [](const auto& a, const auto& b) {
            const double scoreA = a.radiusM * a.freshness;
            const double scoreB = b.radiusM * b.freshness;
            return scoreA != scoreB ? scoreA > scoreB : a.id < b.id;
        });
        ctx.impacts.craters.resize(MaxPreservedCraters);
    }
    return excavated;
}

} // namespace derivean::impacts
