#include "glaciology/fn/ShallowIceFlow.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/service/Workers.hpp"
#include "glaciology/constant/Ice.hpp"
#include "glaciology/fn/GlacialBasalHeat.hpp"
#include "grid/type/IcoGrid.hpp"
#include "physics/constant/Earth.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::glaciology {

ShallowIceStepResult stepShallowIceFlow(const grid::IcoGrid& grid,
                                        std::span<const float> bedElevationM,
                                        std::span<const uint8_t> oceanWet,
                                        double seaLevelM,
                                        std::span<const double> iceSurfTempK,
                                        std::span<const double> geothermalWm2,
                                        std::span<double> hIceM,
                                        std::span<float> fluxIntegralM2,
                                        double dtYears,
                                        ShallowIceScratch& scratch,
                                        core::Workers* workers) {
    const size_t n = size_t(grid.cells);
    const size_t nEdges = grid.edges.size();
    if (!(dtYears > 0.0) || n == 0 || nEdges == 0) return {};

    scratch.edgeVolM3.assign(nEdges, 0.0);
    scratch.cellScale.assign(n, 1.0);
    scratch.calvedByCell.assign(n, 0.0);

    const bool hasWet = oceanWet.size() == n;
    constexpr double RhoG = IceDensityKgM3 * physics::Gravity;
    constexpr double RhoG3 = RhoG * RhoG * RhoG;
    constexpr double CreepCoeff = 2.0 / (GlenExponentN + 2.0); // 2/(n+2) = 2/5 for n = 3 (Glen 1955)

    // Pass 1: Compute conservative SIA + temperate-sliding edge volume transfers (positive: left -> right).
    const auto evalEdges = [&](int begin, int end) {
        for (int idx = begin; idx < end; ++idx) {
            const size_t eIdx = size_t(idx);
            const grid::IcoEdge& e = grid.edges[eIdx];
            const size_t a = size_t(e.left);
            const size_t b = size_t(e.right);
            const bool wetA = hasWet && oceanWet[a] != 0;
            const bool wetB = hasWet && oceanWet[b] != 0;
            if (wetA && wetB) continue;

            const double hA = wetA ? 0.0 : hIceM[a];
            const double hB = wetB ? 0.0 : hIceM[b];
            if (!(hA > 0.0) && !(hB > 0.0)) continue;

            const double sA = wetA ? std::max(double(bedElevationM[a]), seaLevelM) : (double(bedElevationM[a]) + hA);
            const double sB = wetB ? std::max(double(bedElevationM[b]), seaLevelM) : (double(bedElevationM[b]) + hB);
            const double dS = sA - sB;
            if (dS == 0.0) continue;

            const bool leftToRight = dS > 0.0;
            const size_t donor = leftToRight ? a : b;
            const bool donorWet = leftToRight ? wetA : wetB;
            const bool recvWet = leftToRight ? wetB : wetA;
            const double hDonor = leftToRight ? hA : hB;
            if (donorWet || !(hDonor > 0.0)) continue;

            // Staggered-edge thickness: mean across dry margins, full donor cliff at marine calving fronts.
            const double hEdge = recvWet ? hDonor : 0.5 * (hA + hB);
            const double dist = std::max(1.0, e.distance);
            const double absSlope = std::abs(dS) / dist;
            const double tEdge = recvWet ? iceSurfTempK[donor] : 0.5 * (iceSurfTempK[a] + iceSurfTempK[b]);

            // Glen (1955) / Cuffey & Paterson (2010 Eq. 8.35) SIA creep diffusivity D = (2A/(n+2))(rho g)^3 H^5 |grad S|^2.
            const double aGlenYr = glenRateFactorPa3S(tEdge) * astronomy::JulianYear;
            const double h2 = hEdge * hEdge;
            const double h5 = h2 * h2 * hEdge;
            const double dCreep = CreepCoeff * aGlenYr * RhoG3 * h5 * absSlope * absSlope;

            // Closed basal thermal check: temperate beds unlock Weertman (1957) basal sliding.
            const double tauBPa = std::min(IceBasalYieldStressPa, RhoG * hEdge * absSlope);
            const double uDefMYr = CreepCoeff * aGlenYr * (tauBPa * tauBPa * tauBPa) * hEdge;
            const double qDefWm2 = tauBPa * (uDefMYr / astronomy::JulianYear);
            const BasalThermalState basal = evaluateBasalThermalState({
                .iceThicknessM = hEdge,
                .surfaceKelvin = iceSurfTempK[donor],
                .geothermalFluxWm2 = geothermalWm2[donor],
                .frictionalFluxWm2 = qDefWm2,
            });
            double dSlide = 0.0;
            if (basal.warmBedFactor > 0.0 && absSlope > 0.0) {
                const double uSlideMYr = WeertmanSlidingCoeff * tauBPa * tauBPa * basal.warmBedFactor;
                dSlide = (hEdge * uSlideMYr) / absSlope;
            }

            const double qM3Yr = (dCreep + dSlide) * e.weight * std::abs(dS);
            // Overshoot-free equilibrium transfer bound prevents checkerboard oscillation at any dt.
            const double vEq = recvWet
                ? (hDonor * grid.area[donor])
                : (std::abs(dS) / (1.0 / grid.area[a] + 1.0 / grid.area[b]));
            const double vol = std::min(qM3Yr * dtYears, 0.45 * vEq);
            scratch.edgeVolM3[eIdx] = leftToRight ? vol : -vol;
        }
    };
    if (workers && nEdges >= 2048) workers->parallelFor(int(nEdges), evalEdges, 512);
    else evalEdges(0, int(nEdges));

    // Pass 2: Positivity-preserving per-cell donor limiter (deterministic fixed neighbor order).
    const auto evalScales = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            if (hasWet && oceanWet[i] != 0) continue;
            const double avail = hIceM[i] * grid.area[i];
            if (!(avail > 0.0)) {
                scratch.cellScale[i] = 0.0;
                continue;
            }
            double outVol = 0.0;
            const uint8_t deg = grid.degree[i];
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t eIdx = grid.cellEdges[i][k];
                const double v = scratch.edgeVolM3[size_t(eIdx)];
                const bool isLeft = (grid.edges[size_t(eIdx)].left == c);
                const double signedOut = isLeft ? v : -v;
                if (signedOut > 0.0) outVol += signedOut;
            }
            scratch.cellScale[i] = outVol > avail ? (avail / outVol) : 1.0;
        }
    };
    if (workers && n >= 2048) workers->parallelFor(int(n), evalScales, 512);
    else evalScales(0, int(n));

    // Pass 3: Apply scaled conservative fluxes per cell and record marine calving & unit-flux integral.
    const auto applyCells = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const bool wetI = hasWet && oceanWet[i] != 0;
            double netVol = 0.0;
            double unitFluxM2 = 0.0;
            const uint8_t deg = grid.degree[i];
            for (uint8_t k = 0; k < deg; ++k) {
                const int32_t eIdx = grid.cellEdges[i][k];
                const grid::IcoEdge& e = grid.edges[size_t(eIdx)];
                const double raw = scratch.edgeVolM3[size_t(eIdx)];
                if (raw == 0.0) continue;
                const size_t donor = raw > 0.0 ? size_t(e.left) : size_t(e.right);
                const double scaled = raw * scratch.cellScale[donor];
                const bool isLeft = (e.left == c);
                const double signedIn = isLeft ? -scaled : scaled;
                netVol += signedIn;
                unitFluxM2 += std::abs(scaled) / std::max(1.0, e.length);
            }
            if (wetI) {
                scratch.calvedByCell[i] = std::max(0.0, netVol);
            } else {
                hIceM[i] = std::max(0.0, hIceM[i] + netVol / grid.area[i]);
                if (fluxIntegralM2.size() == n && unitFluxM2 > 0.0)
                    fluxIntegralM2[i] += float(0.5 * unitFluxM2);
            }
        }
    };
    if (workers && n >= 2048) workers->parallelFor(int(n), applyCells, 512);
    else applyCells(0, int(n));

    // Fixed-order deterministic sum of calved marine ice volume.
    double calvedTotal = 0.0;
    for (size_t i = 0; i < n; ++i) calvedTotal += scratch.calvedByCell[i];
    return {calvedTotal};
}

} // namespace derivean::glaciology
