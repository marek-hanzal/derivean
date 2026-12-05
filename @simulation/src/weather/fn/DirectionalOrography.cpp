#include "weather/fn/DirectionalOrography.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "geometry/fn/Frame.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace derivean::weather {
namespace {

geometry::Vec3 elevationGradientAt(const grid::IcoGrid& grid, std::span<const float> elev, int32_t c) {
    const size_t i = size_t(c);
    const geometry::Vec3 u = grid.centre[i];
    const double h0 = double(elev[i]);
    geometry::Vec3 grad{};
    double wSum = 0.0;
    for (uint8_t k = 0; k < grid.degree[i]; ++k) {
        const grid::IcoEdge& e = grid.edges[size_t(grid.cellEdges[i][k])];
        const int32_t nb = grid.neighbors[i][k];
        const double sign = e.left == c ? 1.0 : -1.0;
        const double dh = (double(elev[size_t(nb)]) - h0) / std::max(e.distance, 1.0);
        grad = grad + e.normal * (sign * dh * e.length);
        wSum += e.length;
    }
    if (wSum > 0.0) grad = grad * (2.0 / wSum);
    return grad - u * dot(grad, u);
}

DirectionalOrographyCell finalizeCell(geometry::Vec3 u, double jEE, double jEN, double jNN,
                                      double subgridReliefM, double passOpenness, double windwardDistM,
                                      const std::array<double, 4>& sectorRaw) {
    DirectionalOrographyCell out{};
    const auto frame = geometry::geographicFrame(u);
    const geometry::Vec3 east = frame.first, north = frame.second;
    const double tr = jEE + jNN;
    if (tr > 1.0e-18) {
        const double diff = jEE - jNN;
        const double disc = std::sqrt(diff * diff + 4.0 * jEN * jEN);
        out.ridgeAnisotropy = float(std::clamp(disc / tr, 0.0, 1.0));
        // Major eigenvector v1 of gradient tensor J is steepest slope normal; strike = r_hat x v1.
        // Two-branch form adds non-negative terms (|diff| + disc >= disc), avoiding cancellation on E-W ridges.
        double vx = 0.0, vy = 0.0;
        if (diff >= 0.0) {
            vx = 0.5 * (diff + disc);
            vy = jEN;
        } else {
            vx = jEN;
            vy = 0.5 * (-diff + disc);
        }
        const double vLen = core::exact::hypot(vx, vy);
        if (vLen > 0.0) {
            vx /= vLen;
            vy /= vLen;
            // Strike is perpendicular to steepest gradient: (-vy, +vx) in (east, north).
            geometry::Vec3 s = east * (-vy) + north * vx;
            s = s - u * dot(s, u);
            const double sLen = length(s);
            if (sLen > 1.0e-12) out.ridgeStrike = s * (1.0 / sLen);
        }
    }
    out.subgridReliefM = float(std::max(0.0, subgridReliefM));
    out.passOpenness = float(std::clamp(passOpenness, 0.0, 1.0));
    out.windwardDistanceM = float(std::max(1.0, windwardDistM));
    const double effSubgrid = double(out.subgridReliefM) * (1.0 - 0.5 * double(out.passOpenness));
    const std::array<geometry::Vec3, 4> axes{east, north, east * -1.0, north * -1.0};
    for (size_t q = 0; q < 4; ++q) {
        const double sinAxis = length(cross(axes[q], out.ridgeStrike));
        const double dirPart = effSubgrid * ((1.0 - double(out.ridgeAnisotropy)) * 0.35 + double(out.ridgeAnisotropy) * sinAxis);
        out.sectorBarrierM[q] = float(std::max(sectorRaw[q], dirPart));
    }
    return out;
}

} // namespace

std::vector<DirectionalOrographyCell> buildDirectionalOrography(
    const grid::IcoGrid& tectonicGrid, std::span<const float> tectonicElevationM,
    const grid::IcoGrid& targetGrid, const grid::RemapOverlapCsr* tectonicToTarget,
    const tectonics::StructuralFabric* fabric, double datumM, core::Workers* workers) {
    const size_t nTec = size_t(tectonicGrid.cells);
    const size_t nDst = size_t(targetGrid.cells);
    std::vector<DirectionalOrographyCell> out(nDst);
    if (tectonicElevationM.size() != nTec || nTec == 0 || nDst == 0) return out;
    const bool hasFabric = fabric && fabric->cells.size() == nTec;
    const bool useRemap = tectonicToTarget && tectonicToTarget->srcCells == tectonicGrid.cells &&
                          tectonicToTarget->dstCells == targetGrid.cells &&
                          tectonicToTarget->rowOffsets.size() == nDst + 1;

    // Precompute fine-grid elevation gradients once (O(N_tec)).
    std::vector<geometry::Vec3> grads(nTec);
    auto evalGrads = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) grads[size_t(c)] = elevationGradientAt(tectonicGrid, tectonicElevationM, c);
    };
    if (workers && tectonicGrid.cells >= 1024) workers->parallelFor(tectonicGrid.cells, evalGrads, 256);
    else evalGrads(0, tectonicGrid.cells);

    auto accumulateMember = [&](geometry::Vec3 uDst, geometry::Vec3 east, geometry::Vec3 north,
                                int32_t f, double w, double& jEE, double& jEN, double& jNN) {
        const size_t fi = size_t(f);
        const geometry::Vec3 g = grads[fi] - uDst * dot(grads[fi], uDst);
        const double ge = dot(g, east), gn = dot(g, north);
        jEE += w * ge * ge;
        jEN += w * ge * gn;
        jNN += w * gn * gn;
        if (hasFabric) {
            const auto& cf = fabric->cells[fi];
            const double aniso = double(cf.anisotropy);
            const double sLen = length(cf.principalAxis);
            if (aniso > 0.05 && sLen > 0.5) {
                const geometry::Vec3 nFab = cross(uDst, cf.principalAxis * (1.0 / sLen));
                const double fe = dot(nFab, east), fn = dot(nFab, north);
                const double slopeScale = std::max(1.0e-5, 0.25 * (ge * ge + gn * gn));
                const double fw = w * aniso * slopeScale;
                jEE += fw * fe * fe;
                jEN += fw * fe * fn;
                jNN += fw * fn * fn;
            }
        }
    };

    auto evalDst = [&](int begin, int end) {
        for (int c = begin; c < end; ++c) {
            const size_t i = size_t(c);
            const geometry::Vec3 u = targetGrid.centre[i];
            const auto frame = geometry::geographicFrame(u);
            const geometry::Vec3 east = frame.first, north = frame.second;
            double wSum = 0.0, hSum = 0.0, hMax = -std::numeric_limits<double>::infinity();
            double hMin = std::numeric_limits<double>::infinity();
            double jEE = 0.0, jEN = 0.0, jNN = 0.0;
            std::array<double, 4> sectorRaw{};
            double landShare = 0.0;

            auto visitSample = [&](int32_t f, double w) {
                const double hf = double(tectonicElevationM[size_t(f)]);
                wSum += w;
                hSum += w * hf;
                hMax = std::max(hMax, hf);
                hMin = std::min(hMin, hf);
                if (hf > datumM) landShare += w;
                accumulateMember(u, east, north, f, w, jEE, jEN, jNN);
            };

            if (useRemap) {
                const int32_t r0 = tectonicToTarget->rowOffsets[i], r1 = tectonicToTarget->rowOffsets[i + 1];
                for (int32_t k = r0; k < r1; ++k)
                    visitSample(tectonicToTarget->srcCols[size_t(k)], tectonicToTarget->overlapAreaM2[size_t(k)]);
                const double hMean = wSum > 0.0 ? (hSum / wSum) : datumM;
                for (int32_t k = r0; k < r1; ++k) {
                    const int32_t f = tectonicToTarget->srcCols[size_t(k)];
                    const double excess = std::max(0.0, double(tectonicElevationM[size_t(f)]) - std::max(hMean, datumM));
                    if (excess <= 0.0) continue;
                    const geometry::Vec3 rel = tectonicGrid.centre[size_t(f)] - u;
                    const double re = dot(rel, east), rn = dot(rel, north);
                    if (re > 0.0) sectorRaw[0] = std::max(sectorRaw[0], excess);
                    if (rn > 0.0) sectorRaw[1] = std::max(sectorRaw[1], excess);
                    if (re < 0.0) sectorRaw[2] = std::max(sectorRaw[2], excess);
                    if (rn < 0.0) sectorRaw[3] = std::max(sectorRaw[3], excess);
                }
                const double relief = (landShare > 0.0 && hMax > datumM) ? std::max(0.0, hMax - std::max(hMean, datumM)) : 0.0;
                const double span = std::max(1.0, hMax - hMin);
                const double passOpen = relief <= 1.0 ? 1.0 : std::clamp(1.0 - (hMean - hMin) / span, 0.0, 1.0);
                out[i] = finalizeCell(u, jEE, jEN, jNN, relief, passOpen, 0.5 * targetGrid.meanSpacing, sectorRaw);
            } else if (nTec == nDst) {
                visitSample(int32_t(c), tectonicGrid.area[i]);
                for (uint8_t k = 0; k < tectonicGrid.degree[i]; ++k) {
                    const int32_t nb = tectonicGrid.neighbors[i][k];
                    visitSample(nb, tectonicGrid.area[size_t(nb)]);
                }
                const double hMean = wSum > 0.0 ? (hSum / wSum) : datumM;
                const double hSelf = double(tectonicElevationM[i]);
                for (uint8_t k = 0; k < tectonicGrid.degree[i]; ++k) {
                    const int32_t nb = tectonicGrid.neighbors[i][k];
                    const double excess = std::max(0.0, double(tectonicElevationM[size_t(nb)]) - std::max(hMean, datumM));
                    if (excess <= 0.0) continue;
                    const geometry::Vec3 rel = tectonicGrid.centre[size_t(nb)] - u;
                    const double re = dot(rel, east), rn = dot(rel, north);
                    if (re > 0.0) sectorRaw[0] = std::max(sectorRaw[0], excess);
                    if (rn > 0.0) sectorRaw[1] = std::max(sectorRaw[1], excess);
                    if (re < 0.0) sectorRaw[2] = std::max(sectorRaw[2], excess);
                    if (rn < 0.0) sectorRaw[3] = std::max(sectorRaw[3], excess);
                }
                const double relief = hSelf > datumM ? std::max(0.0, hMax - std::max(hMean, datumM)) : 0.0;
                const double span = std::max(1.0, hMax - hMin);
                const double passOpen = relief <= 1.0 ? 1.0 : std::clamp(1.0 - (hSelf - hMin) / span, 0.0, 1.0);
                out[i] = finalizeCell(u, jEE, jEN, jNN, relief, passOpen, tectonicGrid.meanSpacing, sectorRaw);
            }
        }
    };
    if (workers && targetGrid.cells >= 1024) workers->parallelFor(targetGrid.cells, evalDst, 256);
    else evalDst(0, targetGrid.cells);
    return out;
}

double directionalCrossRidgeSin(const DirectionalOrographyCell& oro, geometry::Vec3 windDir) {
    const double sLen = length(oro.ridgeStrike);
    const double wLen = length(windDir);
    if (sLen <= 1.0e-9 || wLen <= 1.0e-9) return 0.5;
    return std::clamp(length(cross(windDir * (1.0 / wLen), oro.ridgeStrike * (1.0 / sLen))), 0.0, 1.0);
}

double directionalRidgeBlocking(const DirectionalOrographyCell& oro, geometry::Vec3 windDir) {
    const double aniso = std::clamp(double(oro.ridgeAnisotropy), 0.0, 1.0);
    if (aniso <= 1.0e-4) return 1.0;
    const double sinTheta = directionalCrossRidgeSin(oro, windDir);
    // Leung & Ghan (1998): flow perpendicular to ridge experiences full barrier (1.0);
    // ridge-parallel flow channels along strike with strongly reduced cross-ridge blocking (~0.25).
    return 1.0 - 0.75 * aniso * (1.0 - sinTheta);
}

double directionalSubgridBarrierM(const DirectionalOrographyCell& oro, geometry::Vec3 unitPos, geometry::Vec3 windDir) {
    const double relief = std::max(0.0, double(oro.subgridReliefM));
    if (relief <= 0.0) return 0.0;
    const double aniso = std::clamp(double(oro.ridgeAnisotropy), 0.0, 1.0);
    const double sinTheta = directionalCrossRidgeSin(oro, windDir);
    const double crossFactor = (1.0 - aniso) * 0.35 + aniso * sinTheta;
    const double crestBarrier = relief * (1.0 - 0.5 * std::clamp(double(oro.passOpenness), 0.0, 1.0)) * crossFactor;
    const auto frame = geometry::geographicFrame(unitPos);
    const geometry::Vec3 east = frame.first, north = frame.second;
    const double we = dot(windDir, east), wn = dot(windDir, north);
    // Upwind direction is -windDir; project onto cardinal sector barriers {+E, +N, -E, -N}.
    const double eUp = std::max(0.0, -we), wUp = std::max(0.0, we);
    const double nUp = std::max(0.0, -wn), sUp = std::max(0.0, wn);
    const double secSum = eUp + wUp + nUp + sUp;
    double sectorBarrier = 0.0;
    if (secSum > 1.0e-9) {
        sectorBarrier = (eUp * double(oro.sectorBarrierM[0]) + nUp * double(oro.sectorBarrierM[1]) +
                         wUp * double(oro.sectorBarrierM[2]) + sUp * double(oro.sectorBarrierM[3])) / secSum;
    }
    return 0.5 * (crestBarrier + sectorBarrier * crossFactor);
}

} // namespace derivean::weather
