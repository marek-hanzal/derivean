#include "weather/fn/ClimateInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/RootFind.hpp"
#include "core/service/Workers.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Ocean.hpp"
#include "radiation/fn/AirThermodynamics.hpp"
#include "weather/fn/Climate.hpp"
#include "weather/fn/DirectionalOrography.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::weather {
namespace {

struct DryWarmCell {
    float precip;
    float demand;
    double area;
};

struct MoistureWorkspace {
    std::vector<DryWarmCell> dryWarm;
};

} // namespace

UpwindFetch traceUpwindFetch(const ClimateContext& ctx, size_t cellIndex, double datum,
                             bool hasFreshwater, bool useStaticUpwind,
                             const StaticClimateTable* staticTable,
                             std::span<const geometry::Vec3> cellWindDir,
                             std::span<const double> cellMarineHead,
                             std::span<const double> cellRefSst,
                             const std::vector<float>* oceanTemperature,
                             std::span<const DirectionalOrographyCell> orography) {
    // Exponential moisture-survival kernel exp(-s / L_q) along the upwind trajectory of total
    // length L_q = U_q * τ_q (Trenberth 1998, 1999).
    static const auto stepWeights = [] {
        std::array<double, UpwindSteps> w{};
        for (int s = 0; s < UpwindSteps; ++s)
            w[size_t(s)] = core::approx::exp(-(double(s) + 0.5) / double(UpwindSteps));
        return w;
    }();
    static const double wTotalConst = [] {
        double s = 0.0;
        for (double w : stepWeights) s += w;
        return s;
    }();

    const grid::IcoGrid& grid = *ctx.grid;
    UpwindFetch out{};
    out.maxUpwindGround = -std::numeric_limits<double>::infinity();
    out.sourceHead = datum;
    double sstAnomSum = 0.0;
    geometry::Vec3 pos = grid.centre[cellIndex];
    int32_t hint = int32_t(cellIndex);
    bool hitOcean = false;
    for (int step = 0; step < UpwindSteps; ++step) {
        UpwindSample sample;
        if (useStaticUpwind) {
            sample = staticTable->upwindSamples[cellIndex * size_t(UpwindSteps) + size_t(step)];
        } else {
            const geometry::Vec3 wDir = cellWindDir[size_t(hint)];
            pos = normalized(pos - wDir * UpwindStepRad);
            const grid::TriangleSample tri = grid::locateTriangleUnit(grid, pos, hint);
            hint = tri.v[0];
            sample = {tri.v, {float(tri.w[0]), float(tri.w[1]), float(tri.w[2])}};
        }
        const double upwindGround =
            double(sample.w[0]) * ctx.topography.elevation[size_t(sample.v[0])]
            + double(sample.w[1]) * ctx.topography.elevation[size_t(sample.v[1])]
            + double(sample.w[2]) * ctx.topography.elevation[size_t(sample.v[2])];
        double marineShare = 0.0, headSum = 0.0, sstAnomaly = 0.0, freshwaterRise = 0.0;
        for (size_t k = 0; k < 3; ++k) {
            const size_t cell = size_t(sample.v[k]);
            const double wk = double(sample.w[k]);
            if (hasFreshwater)
                freshwaterRise += wk * std::max(0.0, double(ctx.hydrology.freshwaterLevel[cell]) - ctx.topography.elevation[cell]);
            const double head = cellMarineHead[cell];
            if (head == ocean::DryWaterLevel) continue;
            marineShare += wk;
            headSum += wk * head;
            if (oceanTemperature) sstAnomaly += wk * ((*oceanTemperature)[cell] - cellRefSst[cell]);
        }
        if (marineShare > 0.5) {
            const double head = headSum / marineShare;
            if (head > upwindGround + freshwaterRise) {
                if (!hitOcean) out.sourceHead = head;
                out.oceanFetch += stepWeights[size_t(step)];
                if (oceanTemperature) sstAnomSum += stepWeights[size_t(step)] * sstAnomaly / marineShare;
                hitOcean = true;
                continue;
            }
        }
        if (!hitOcean) {
            ++out.landSteps;
            double effGround = upwindGround;
            if (orography.size() == size_t(grid.cells) && upwindGround > datum) {
                const geometry::Vec3 wStep = useStaticUpwind ? staticTable->tradeWind[size_t(sample.v[0])]
                                                             : cellWindDir[size_t(hint)];
                double block = 0.0, subBarrier = 0.0;
                for (size_t k = 0; k < 3; ++k) {
                    const size_t cell = size_t(sample.v[k]);
                    const double wk = double(sample.w[k]);
                    block += wk * directionalRidgeBlocking(orography[cell], wStep);
                    subBarrier += wk * directionalSubgridBarrierM(orography[cell], grid.centre[cell], wStep);
                }
                effGround = datum + (upwindGround - datum) * block + subBarrier;
            }
            out.maxUpwindGround = std::max(out.maxUpwindGround, effGround);
        }
    }
    out.oceanFetch /= wTotalConst;
    if (oceanTemperature && out.oceanFetch > 1e-4)
        out.upwindSstAnom = std::clamp(sstAnomSum / (out.oceanFetch * wTotalConst), -10.0, 10.0);
    return out;
}

void diffuseAndClosePrecipitation(ClimateContext& ctx, std::span<const double> cellMarineHead,
                                  double omega, double tMarineFreeze, core::Workers* workers,
                                  std::span<const SynopticWaterCover> synopticCover,
                                  std::span<const double> datumTemp,
                                  double datum, double envLapse, double tropopauseK) {
    const grid::IcoGrid& grid = *ctx.grid;
    const size_t nCells = size_t(grid.cells);
    static thread_local MoistureWorkspace tlsWs;
    auto& ws = tlsWs;

    // Unconditionally stable Backward-Euler synoptic diffusion over frontal scale
    // sigma = L_R / (2 pi) from the first baroclinic Rossby deformation radius L_R = N H / f_45
    // (Eady 1949; Holton & Hakim 2012 §2.7.2 & §6.4). Zero CFL cap at arbitrary resolution.
    const double fMid = std::numbers::sqrt2 * omega; // 2 * omega * sin(45°)
    const double rossbyRadiusM = (BruntVaisalaFreqS * TroposphereDepthM) / std::max(1.0e-7, fMid);
    const double frontalSigmaM = std::min(rossbyRadiusM / (2.0 * std::numbers::pi), 0.04 * geometry::PlanetRadius);
    const double tauTotal = 0.5 * frontalSigmaM * frontalSigmaM;
    diffuseMoistureImplicit(grid, ctx.climate.precipitation, tauTotal, workers);
    // Global hydrological closure (Budyko 1974; Peixoto & Oort 1992): steady annual
    // land runoff cannot exceed available open-water potential evaporation across
    // unfrozen marine and freshwater surfaces. On ocean-rich planets this is slack
    // (scale = 1); on arid or single-basin planets it prevents unphysical runoff creation.
    const bool hasFresh = ctx.hydrology.freshwaterLevel.size() == nCells;
    const bool hasSynCover = synopticCover.size() == nCells;
    double openEvapM3Yr = 0.0;
    double landRunoffM3Yr = 0.0;
    ws.dryWarm.clear();
    const auto runoffFromDemand = [](float rain, float demand) -> float {
        if (rain <= 1e-4f) return 0.0f;
        return rain * (hydrology::StormShare + (1.0f - hydrology::StormShare) * float(core::approx::exp(-double(demand) / double(rain))));
    };
    for (size_t i = 0; i < nCells; ++i) {
        const float tK = ctx.climate.temperature[i];
        const double area = grid.area[i];
        if (hasSynCover) {
            const auto& cov = synopticCover[i];
            const double mFrac = std::clamp(double(cov.marineShare), 0.0, 1.0);
            const double fFrac = std::clamp(double(cov.freshShare), 0.0, 1.0 - mFrac);
            const double lFrac = std::max(0.0, 1.0 - mFrac - fFrac);
            if (mFrac > 0.0) {
                double tMar = double(cov.marineSstK);
                if (!(tMar > 0.0)) {
                    const double cosLat = std::sqrt(std::max(0.0, 1.0 - grid.centre[i].z * grid.centre[i].z));
                    tMar = ocean::equilibriumOceanSst(cosLat, ctx.climate.surfaceKelvin, ctx.boilingKelvin, ctx.ocean.salinity);
                }
                if (tMar > tMarineFreeze)
                    openEvapM3Yr += double(hydrology::evaporativeDemand(float(tMar) - 273.15f)) * (area * mFrac);
            }
            if (fFrac > 0.0) {
                const double tFresh = datumTemp.size() == nCells
                    ? radiation::airTemperatureAtHeight(datumTemp[i], envLapse, double(cov.freshElevM) - datum, tropopauseK)
                    : double(tK);
                if (tFresh > 273.15)
                    openEvapM3Yr += double(hydrology::evaporativeDemand(float(tFresh) - 273.15f)) * (area * fFrac);
            }
            if (lFrac > 0.0 && tK > 273.15f) {
                const float p = ctx.climate.precipitation[i];
                const float demand = hydrology::evaporativeDemand(tK - 273.15f);
                const double aLand = area * lFrac;
                landRunoffM3Yr += double(runoffFromDemand(p, demand)) * aLand;
                if (p > 0.0f) ws.dryWarm.push_back({p, demand, aLand});
            }
            continue;
        }
        const double fresh = hasFresh ? ctx.hydrology.freshwaterLevel[i] : ocean::DryWaterLevel;
        const bool wetMarine = cellMarineHead[i] != ocean::DryWaterLevel;
        const bool wetFresh = !wetMarine && fresh > double(ctx.topography.elevation[i]);
        if (wetMarine) {
            if (double(tK) > tMarineFreeze) openEvapM3Yr += double(hydrology::evaporativeDemand(tK - 273.15f)) * area;
        } else if (wetFresh) {
            if (tK > 273.15f) openEvapM3Yr += double(hydrology::evaporativeDemand(tK - 273.15f)) * area;
        } else if (tK > 273.15f) {
            const float p = ctx.climate.precipitation[i];
            const float demand = hydrology::evaporativeDemand(tK - 273.15f);
            landRunoffM3Yr += double(runoffFromDemand(p, demand)) * area;
            if (p > 0.0f) ws.dryWarm.push_back({p, demand, area});
        }
    }
    if (openEvapM3Yr <= 0.0) {
        std::fill(ctx.climate.precipitation.begin(), ctx.climate.precipitation.end(), 0.0f);
    } else if (landRunoffM3Yr > openEvapM3Yr) {
        double safeLo = 0.0;
        const auto residual = [&](double s) {
            const float midScale = float(s);
            double scaledRunoff = 0.0;
            for (const auto& cell : ws.dryWarm)
                scaledRunoff += double(runoffFromDemand(cell.precip * midScale, cell.demand)) * cell.area;
            const double diff = openEvapM3Yr - scaledRunoff;
            if (diff >= 0.0 && s > safeLo) safeLo = s;
            return diff;
        };
        const double root = core::illinoisRoot(0.0, 1.0, openEvapM3Yr, openEvapM3Yr - landRunoffM3Yr,
                                               residual, 48, 1.0e-7);
        float scale = float(root);
        if (residual(double(scale)) < 0.0) scale = float(safeLo);
        for (float& p : ctx.climate.precipitation) p *= scale;
    }
}

} // namespace derivean::weather
