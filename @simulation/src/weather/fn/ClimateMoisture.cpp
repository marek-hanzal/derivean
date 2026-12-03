#include "weather/fn/ClimateInternal.hpp"

#include "core/fn/Approx.hpp"
#include "core/fn/RootFind.hpp"
#include "core/service/Workers.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "hydrology/fn/Evaporation.hpp"
#include "ocean/constant/SeaLevel.hpp"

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
    std::vector<float> smoothTmp;
    std::vector<DryWarmCell> dryWarm;
};

} // namespace

UpwindFetch traceUpwindFetch(const planet::Planet& planet, size_t cellIndex, double datum,
                             bool hasFreshwater, bool useStaticUpwind,
                             const StaticClimateTable* staticTable,
                             std::span<const geometry::Vec3> cellWindDir,
                             std::span<const double> cellMarineHead,
                             std::span<const double> cellRefSst,
                             const std::vector<float>* oceanTemperature) {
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

    const grid::IcoGrid& grid = *planet.grid;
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
            double(sample.w[0]) * planet.topography.elevation[size_t(sample.v[0])]
            + double(sample.w[1]) * planet.topography.elevation[size_t(sample.v[1])]
            + double(sample.w[2]) * planet.topography.elevation[size_t(sample.v[2])];
        double marineShare = 0.0, headSum = 0.0, sstAnomaly = 0.0, freshwaterRise = 0.0;
        for (size_t k = 0; k < 3; ++k) {
            const size_t cell = size_t(sample.v[k]);
            const double wk = double(sample.w[k]);
            if (hasFreshwater)
                freshwaterRise += wk * std::max(0.0, double(planet.hydrology.freshwaterLevel[cell]) - planet.topography.elevation[cell]);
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
            out.maxUpwindGround = std::max(out.maxUpwindGround, upwindGround);
        }
    }
    out.oceanFetch /= wTotalConst;
    if (oceanTemperature && out.oceanFetch > 1e-4)
        out.upwindSstAnom = std::clamp(sstAnomSum / (out.oceanFetch * wTotalConst), -10.0, 10.0);
    return out;
}

void diffuseAndClosePrecipitation(planet::Planet& planet, std::span<const double> cellMarineHead,
                                  double omega, double tMarineFreeze, core::Workers* workers) {
    const grid::IcoGrid& grid = *planet.grid;
    const size_t nCells = size_t(grid.cells);
    static thread_local MoistureWorkspace tlsWs;
    auto& ws = tlsWs;

    // Mesh-independent area-conservative finite-volume synoptic diffusion over frontal scale
    // sigma = L_R / (2 pi) from the first baroclinic Rossby deformation radius L_R = N H / f_45
    // (Eady 1949; Holton & Hakim 2012 §2.7.2 & §6.4). Substepped by exact CFL (dtau * diag <= 0.40)
    // so L4/L5/L6 integrate identical diffusion time tau = 0.5 sigma^2 without hitting any stencil clamp.
    const double fMid = std::numbers::sqrt2 * omega; // 2 * omega * sin(45°)
    const double rossbyRadiusM = (BruntVaisalaFreqS * TroposphereDepthM) / std::max(1.0e-7, fMid);
    const double frontalSigmaM = std::min(rossbyRadiusM / (2.0 * std::numbers::pi), 0.04 * geometry::PlanetRadius);
    const double tauTotal = 0.5 * frontalSigmaM * frontalSigmaM;
    double maxDiag = 0.0;
    for (int c = 0; c < grid.cells; ++c) {
        const size_t i = size_t(c);
        double wSum = 0.0;
        for (uint8_t k = 0; k < grid.degree[i]; ++k)
            wSum += grid.edges[size_t(grid.cellEdges[i][k])].weight;
        maxDiag = std::max(maxDiag, wSum / std::max(grid.area[i], 1.0));
    }
    const int nPasses = maxDiag > 0.0 ? std::clamp(int(std::ceil(2.5 * tauTotal * maxDiag)), 1, 16) : 1;
    const double dtau = maxDiag > 0.0 ? std::min(tauTotal / double(nPasses), 0.45 / maxDiag) : 0.0;
    ws.smoothTmp.resize(nCells);
    for (int pass = 0; pass < nPasses; ++pass) {
        const auto smoothPass = [&](int begin, int end) {
            for (int c = begin; c < end; ++c) {
                const size_t i = size_t(c);
                const double pSelf = double(planet.climate.precipitation[i]);
                double fluxSum = 0.0;
                for (uint8_t k = 0; k < grid.degree[i]; ++k) {
                    const size_t nb = size_t(grid.neighbors[i][k]);
                    const double w = grid.edges[size_t(grid.cellEdges[i][k])].weight;
                    fluxSum += w * (double(planet.climate.precipitation[nb]) - pSelf);
                }
                ws.smoothTmp[i] = float(std::max(0.0, pSelf + (dtau / std::max(grid.area[i], 1.0)) * fluxSum));
            }
        };
        if (workers && grid.cells >= 1024) workers->parallelFor(grid.cells, smoothPass, 512);
        else smoothPass(0, grid.cells);
        planet.climate.precipitation.swap(ws.smoothTmp);
    }
    // Global hydrological closure (Budyko 1974; Peixoto & Oort 1992): steady annual
    // land runoff cannot exceed available open-water potential evaporation across
    // unfrozen marine and freshwater surfaces. On ocean-rich planets this is slack
    // (scale = 1); on arid or single-basin planets it prevents unphysical runoff creation.
    const bool hasFresh = planet.hydrology.freshwaterLevel.size() == nCells;
    double openEvapM3Yr = 0.0;
    double landRunoffM3Yr = 0.0;
    ws.dryWarm.clear();
    const auto runoffFromDemand = [](float rain, float demand) -> float {
        if (rain <= 1e-4f) return 0.0f;
        return rain * (hydrology::StormShare + (1.0f - hydrology::StormShare) * float(core::approx::exp(-double(demand) / double(rain))));
    };
    for (size_t i = 0; i < nCells; ++i) {
        const double fresh = hasFresh ? planet.hydrology.freshwaterLevel[i] : ocean::DryWaterLevel;
        const float tK = planet.climate.temperature[i];
        const bool wetMarine = cellMarineHead[i] != ocean::DryWaterLevel;
        const bool wetFresh = !wetMarine && fresh > double(planet.topography.elevation[i]);
        if (wetMarine) {
            if (double(tK) > tMarineFreeze) openEvapM3Yr += double(hydrology::evaporativeDemand(tK - 273.15f)) * grid.area[i];
        } else if (wetFresh) {
            if (tK > 273.15f) openEvapM3Yr += double(hydrology::evaporativeDemand(tK - 273.15f)) * grid.area[i];
        } else if (tK > 273.15f) {
            const float p = planet.climate.precipitation[i];
            const float demand = hydrology::evaporativeDemand(tK - 273.15f);
            const double a = grid.area[i];
            landRunoffM3Yr += double(runoffFromDemand(p, demand)) * a;
            if (p > 0.0f) ws.dryWarm.push_back({p, demand, a});
        }
    }
    if (openEvapM3Yr <= 0.0) {
        std::fill(planet.climate.precipitation.begin(), planet.climate.precipitation.end(), 0.0f);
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
        for (float& p : planet.climate.precipitation) p *= scale;
    }
}

} // namespace derivean::weather
