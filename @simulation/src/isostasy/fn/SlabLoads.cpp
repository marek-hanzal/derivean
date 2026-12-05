#include "isostasy/fn/SurfaceElevation.hpp"

#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "isostasy/fn/FlexuralSolver.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/ElasticThickness.hpp"
#include "tectonics/fn/SlabGeometry.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/Tectonics.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::isostasy::detail {

bool gatherSlabLoads(const SurfaceElevationContext& ctx, const tectonics::ElasticThicknessInput& teIn,
                     FlexWorkspace& ws, core::Workers* workers) {
    const grid::IcoGrid& grid = ctx.grid;
    const int32_t n = grid.cells;
    const bool hasUnderthrust = !ctx.tectonics.underthrust.empty();
    const bool hasPullMass = ctx.tectonics.slabPullMass.size() == std::size_t(n);
    const bool useBasaltFallback = !hasUnderthrust && ctx.tectonics.slabPullMass.empty()
        && ctx.tectonics.slabBasalt.size() == std::size_t(n);
    ws.slabForceN.assign(std::size_t(n), 0.0);
    ws.brokenEdge.assign(grid.edges.size(), 0);
    if (!hasUnderthrust && !hasPullMass && !useBasaltFallback) return false;
    if (hasUnderthrust) {
        ws.slabEdgeMassKg.assign(std::size_t(n), {});
        ws.slabEdgeSinDip.assign(std::size_t(n), {});
        for (const auto& contact : ctx.tectonics.underthrust) {
            if (contact.donor < 0 || contact.donor >= n || contact.edge < 0 || std::size_t(contact.edge) >= grid.edges.size()) continue;
            const uint8_t deg = grid.degree[std::size_t(contact.donor)];
            for (uint8_t k = 0; k < deg; ++k) {
                if (grid.cellEdges[std::size_t(contact.donor)][k] != contact.edge) continue;
                ws.slabEdgeMassKg[std::size_t(contact.donor)][k] += contact.path.signedAttachedKg;
                ws.slabEdgeSinDip[std::size_t(contact.donor)][k] = tectonics::slabDescent(contact.path.dipRad);
                break;
            }
        }
    }
    ws.cellBrokenMask.assign(std::size_t(n), 0);
    // Project trench vertical load by sin(dip) (Zhong & Gurnis 1994; Watts 2001) and bound
    // multi-edge cell junctions by effective trench diameter 2*sqrt(A/pi) for LOD invariance.
    constexpr double ForcePerMass = tectonics::SlabStressGuideEfficiency * physics::Gravity;
    const auto evalCell = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const uint8_t deg = grid.degree[std::size_t(i)];
            double cellBreakKgPerM = -1.0, cellForceN = 0.0, maxSinDip = 0.0;
            uint8_t bMask = 0;
            for (uint8_t k = 0; k < deg; ++k) {
                double m = hasUnderthrust ? ws.slabEdgeMassKg[std::size_t(i)][k] : 0.0;
                if (hasPullMass) m += ctx.tectonics.slabPullMass[std::size_t(i)][k];
                else if (useBasaltFallback && ctx.tectonics.slabBasalt[std::size_t(i)][k] > 0.0)
                    m += ctx.tectonics.slabBasalt[std::size_t(i)][k]
                        * (petrology::BasaltDensity / petrology::ResidualDensity) * (petrology::ResidualDensity - petrology::MantleDensity);
                if (m == 0.0) continue;
                const int e = grid.cellEdges[std::size_t(i)][k];
                const double edgeLen = grid.edges[std::size_t(e)].length;
                const double sinDip = (hasUnderthrust && ws.slabEdgeSinDip[std::size_t(i)][k] > 0.0)
                    ? ws.slabEdgeSinDip[std::size_t(i)][k] : petrology::SlabDescent;
                maxSinDip = std::max(maxSinDip, sinDip);
                const double maxForceN = tectonics::MaxNetSlabPullNPerM * edgeLen * sinDip;
                cellForceN += std::clamp(m * ForcePerMass * sinDip, -maxForceN, maxForceN);
                if (m > 0.0) {
                    if (cellBreakKgPerM < 0.0) {
                        const double lid = ctx.lid.solidLid.empty() ? ctx.lithosphereM : double(ctx.lid.solidLid[std::size_t(i)]);
                        cellBreakKgPerM = tectonics::activeSlabPullThresholdKgPerM(tectonics::effectiveElasticThicknessM(teIn, std::size_t(i), false), lid);
                    }
                    if (m > cellBreakKgPerM * edgeLen) bMask |= uint8_t(1u << k);
                }
            }
            ws.cellBrokenMask[std::size_t(i)] = bMask;
            if (cellForceN != 0.0) {
                const double cellCapN = tectonics::MaxNetSlabPullNPerM * maxSinDip * (2.0 * std::sqrt(grid.area[std::size_t(i)] / std::numbers::pi));
                ws.slabForceN[std::size_t(i)] = std::clamp(cellForceN, -cellCapN, cellCapN);
            }
        }
    };
    if (workers && n >= 2048) workers->parallelFor(n, evalCell, 256); else evalCell(0, n);
    bool anyBroken = false;
    for (int i = 0; i < n; ++i) {
        const uint8_t mask = ws.cellBrokenMask[std::size_t(i)];
        if (!mask) continue;
        anyBroken = true;
        const uint8_t deg = grid.degree[std::size_t(i)];
        for (uint8_t k = 0; k < deg; ++k)
            if (mask & uint8_t(1u << k)) ws.brokenEdge[std::size_t(grid.cellEdges[std::size_t(i)][k])] = 1;
    }
    return anyBroken;
}

} // namespace derivean::isostasy::detail
