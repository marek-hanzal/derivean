// Cohesive Reuss strain/shear recovery and SoA dual-edge contact compression & localization diagnostics (409 lines).
#include "sphere/fn/LidMomentumInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "geometry/constant/Sphere.hpp"
#include "petrology/constant/Crust.hpp"
#include "profile/fn/StepProfile.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace derivean::sim {

void recoverLidMomentumStrain(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                              std::span<const TriangleStress> triangles,
                              std::span<const TangentVector> velocity, std::span<LidStrain> strain,
                              std::vector<PlanarStrain>& triStrain, std::vector<LidStrain>& squared,
                              std::vector<TangentVector>& squaredNoShear,
                              core::Workers* workers, std::span<const double> invLengthSquared,
                              bool computeShear) {
    const size_t triCount = triangles.size();
    triStrain.resize(triCount);
    core::Workers* workPool = grid.cells >= 2048 ? workers : nullptr;
    const bool useReuss = invLengthSquared.size() == size_t(grid.cells);
    if (computeShear) {
        squared.resize(triCount);
        forLidBlocks(int(triCount), workPool, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                if (triangles[size_t(i)].weight == 0.0) {
                    triStrain[size_t(i)] = {};
                    squared[size_t(i)] = {};
                    continue;
                }
                const auto local = computeFaceStrain(geometry.triVerts[size_t(i)], geometry.triBasis[size_t(i)], velocity);
                triStrain[size_t(i)] = local;
                const double shear = 0.5 * (local.xx - local.yy);
                const double div = local.xx + local.yy;
                const double vertical = -div;
                squared[size_t(i)] = {
                    0.5 * (local.xx * local.xx + local.yy * local.yy + vertical * vertical) + local.xy * local.xy,
                    shear * shear + local.xy * local.xy,
                    div
                };
            }
        });
        forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                double area = 0.0, totalStrain = 0.0, totalShear = 0.0, totalDiv = 0.0;
                const double invNodeLenSq = useReuss ? invLengthSquared[size_t(i)] : 0.0;
                const auto& faces = geometry.cellFaceIdx[size_t(i)];
                const auto& halfAreas = geometry.cellTriHalfArea[size_t(i)];
                const uint8_t deg = grid.degree[size_t(i)];
                for (int side = 0; side < deg; ++side) {
                    const int face = faces[side];
                    const TriangleStress ts = triangles[size_t(face)];
                    if (ts.weight <= 0.0) continue;
                    const double weight = halfAreas[side];
                    area += weight;
                    // Reuss stress-consistent nodal strain partitioning (Reuss 1929):
                    // sigma_T = 2 c_T H_T eps_T => eps_k = (c_T H_T / lambda_k^2) eps_T.
                    const double share = invNodeLenSq > 0.0 ? (ts.scaledLen * invNodeLenSq) : 1.0;
                    const double shareSq = share * share;
                    const LidStrain& sq = squared[size_t(face)];
                    totalStrain += weight * shareSq * sq.strain;
                    totalShear += weight * shareSq * sq.shear;
                    totalDiv += weight * share * sq.divergence;
                }
                strain[size_t(i)] = area > 0.0
                    ? LidStrain{std::sqrt(totalStrain / area), std::sqrt(totalShear / area), totalDiv / area}
                    : LidStrain{};
            }
        });
    } else {
        // Inner Picard fast-path: skip unused shear invariant and its nodal sqrt (recovered once at exit).
        squaredNoShear.resize(triCount);
        forLidBlocks(int(triCount), workPool, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                if (triangles[size_t(i)].weight == 0.0) {
                    triStrain[size_t(i)] = {};
                    squaredNoShear[size_t(i)] = {};
                    continue;
                }
                const auto local = computeFaceStrain(geometry.triVerts[size_t(i)], geometry.triBasis[size_t(i)], velocity);
                triStrain[size_t(i)] = local;
                const double div = local.xx + local.yy;
                const double vertical = -div;
                squaredNoShear[size_t(i)] = {
                    0.5 * (local.xx * local.xx + local.yy * local.yy + vertical * vertical) + local.xy * local.xy,
                    div
                };
            }
        });
        forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                double area = 0.0, totalStrain = 0.0, totalDiv = 0.0;
                const double invNodeLenSq = useReuss ? invLengthSquared[size_t(i)] : 0.0;
                const auto& faces = geometry.cellFaceIdx[size_t(i)];
                const auto& halfAreas = geometry.cellTriHalfArea[size_t(i)];
                const uint8_t deg = grid.degree[size_t(i)];
                for (int side = 0; side < deg; ++side) {
                    const int face = faces[side];
                    const TriangleStress ts = triangles[size_t(face)];
                    if (ts.weight <= 0.0) continue;
                    const double weight = halfAreas[side];
                    area += weight;
                    const double share = invNodeLenSq > 0.0 ? (ts.scaledLen * invNodeLenSq) : 1.0;
                    const TangentVector sq = squaredNoShear[size_t(face)];
                    totalStrain += weight * (share * share) * sq.x;
                    totalDiv += weight * share * sq.y;
                }
                strain[size_t(i)] = area > 0.0
                    ? LidStrain{std::sqrt(totalStrain / area), 0.0, totalDiv / area}
                    : LidStrain{};
            }
        });
    }
}

void recoverLidShearRates(const grid::IcoGrid& grid, const LidMomentumGeometry& geometry,
                          const LidMomentumForcing& forcing, LidMomentumWorkspace& ws,
                          std::span<const double> lengthSquared, std::span<LidStrain> strain,
                          bool reuseCachedState, core::Workers* workers) {
    const size_t triCount = grid.triangles.size();
    core::Workers* workPool = grid.cells >= 2048 ? workers : nullptr;
    const bool haveCached = reuseCachedState
        && ws.triStrain.size() == triCount
        && ws.triangles.size() == triCount
        && ws.invLengthSquared.size() == size_t(grid.cells);
    if (!haveCached) {
        ws.assembledGrid = nullptr;
        ws.triStrain.resize(triCount);
        ws.triangles.resize(triCount);
        ws.invLengthSquared.resize(size_t(grid.cells));
        forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
            for (int i = first; i < last; ++i)
                ws.invLengthSquared[size_t(i)] = lengthSquared[size_t(i)] > 0.0 ? 1.0 / lengthSquared[size_t(i)] : 0.0;
        });
        forLidBlocks(int(triCount), workPool, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                if (!forcing.triActive[size_t(i)]) {
                    ws.triangles[size_t(i)] = {};
                    ws.triStrain[size_t(i)] = {};
                    continue;
                }
                const auto [a, b, c] = geometry.triVerts[size_t(i)];
                const double scaledLen = harmonicTriLengthFromInv(
                    ws.invLengthSquared[size_t(a)], ws.invLengthSquared[size_t(b)], ws.invLengthSquared[size_t(c)])
                    * forcing.triCompliance[size_t(i)];
                ws.triangles[size_t(i)] = {geometry.triTwiceArea[size_t(i)] * scaledLen, scaledLen};
                ws.triStrain[size_t(i)] = computeFaceStrain(geometry.triVerts[size_t(i)], geometry.triBasis[size_t(i)], ws.tangentVelocity);
            }
        });
    }
    ws.triPlastic.resize(triCount);
    forLidBlocks(int(triCount), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            if (ws.triangles[size_t(i)].weight == 0.0) {
                ws.triPlastic[size_t(i)] = 0.0;
                continue;
            }
            const PlanarStrain& local = ws.triStrain[size_t(i)];
            const double shear = 0.5 * (local.xx - local.yy);
            ws.triPlastic[size_t(i)] = shear * shear + local.xy * local.xy;
        }
    });
    forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            double area = 0.0, totalShear = 0.0;
            const double invNodeLenSq = ws.invLengthSquared[size_t(i)];
            const auto& faces = geometry.cellFaceIdx[size_t(i)];
            const auto& halfAreas = geometry.cellTriHalfArea[size_t(i)];
            const uint8_t deg = grid.degree[size_t(i)];
            for (int side = 0; side < deg; ++side) {
                const int face = faces[side];
                const TriangleStress ts = ws.triangles[size_t(face)];
                if (ts.weight <= 0.0) continue;
                const double weight = halfAreas[side];
                area += weight;
                const double share = invNodeLenSq > 0.0 ? (ts.scaledLen * invNodeLenSq) : 1.0;
                totalShear += weight * (share * share) * ws.triPlastic[size_t(face)];
            }
            strain[size_t(i)].shear = area > 0.0 ? std::sqrt(totalShear / area) : 0.0;
        }
    });
}

void lidContactCompression(const grid::IcoGrid& grid, std::span<const double> lengthSquared,
                           std::span<const geometry::Vec3> velocity, std::span<double> compression,
                           const LidMomentumGeometry& geometry, core::Workers* workers,
                           std::span<const double> nodalPlasticFraction,
                           std::span<double> localizedClosing,
                           LidMomentumWorkspace* externalWs,
                           bool reuseCachedState,
                           std::span<double> localizedOpening) {
    if (compression.size() != grid.edges.size() || velocity.size() != size_t(grid.cells)
        || lengthSquared.size() != size_t(grid.cells) || geometry.grid != &grid)
        throw std::invalid_argument("lid contact fields do not match the grid");
    profile::StepProfile* prof = profile::activeProfile();
    profile::ScopedTimer contactTimer(prof ? &prof->lidContactUs : nullptr);
    const bool wantClosing = !localizedClosing.empty();
    const bool wantOpening = !localizedOpening.empty();
    const bool wantLocalized = wantClosing || wantOpening;
    if (wantLocalized && ((wantClosing && localizedClosing.size() != grid.edges.size())
                          || (wantOpening && localizedOpening.size() != grid.edges.size())
                          || nodalPlasticFraction.size() != size_t(grid.cells)))
        throw std::invalid_argument("lid localization fields do not match the grid");
    for (double length : lengthSquared)
        if (!(length >= 0.0) || !std::isfinite(length)) throw std::invalid_argument("invalid squared lid screening length");

    std::optional<LidMomentumWorkspace> localWs;
    if (!externalWs) localWs.emplace();
    LidMomentumWorkspace& ws = externalWs ? *externalWs : *localWs;
    core::Workers* workPool = grid.cells >= 2048 ? workers : nullptr;
    const bool canReuse = externalWs && reuseCachedState
        && ws.tangentVelocity.size() == size_t(grid.cells)
        && ws.triStrain.size() == grid.triangles.size();
    if (!canReuse) {
        ws.tangentVelocity.resize(size_t(grid.cells));
        forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
            for (int i = first; i < last; ++i)
                ws.tangentVelocity[size_t(i)] = geometry.frame[size_t(i)].coordinates(velocity[size_t(i)]);
        });
        ws.triStrain.assign(grid.triangles.size(), PlanarStrain{});
    }
    auto& traction = ws.traction;
    traction.assign(grid.triangles.size(), PlanarStrain{});
    if (wantLocalized) ws.triPlastic.assign(grid.triangles.size(), -1.0);

    // Use the uncomplied harmonicTriLength (without MegathrustCompliance = 0.001): triCompliance
    // decouples continuous P1 nodes so plates can slip across an active megathrust, whereas
    // contact compression measures the intact plate-convergence load driving trench closure and
    // opposing shallow buoyant slab retraction (applying triCompliance here drops normal load 1000x
    // and prematurely ejects newly subducting basalt before eclogite transformation).
    // Precompute 1/lengthSquared once per cell (N divisions instead of 3*2N = 6N in harmonicTriLength).
    ws.evalInvLenSq.resize(size_t(grid.cells));
    double* __restrict invLenPtr = ws.evalInvLenSq.data();
    forLidBlocks(grid.cells, workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i)
            invLenPtr[i] = lengthSquared[size_t(i)] > 0.0 ? 1.0 / lengthSquared[size_t(i)] : 0.0;
    });
    const auto* __restrict triVertsPtr = geometry.triVerts.data();
    constexpr double CoeffScale = 2.0 * petrology::BasalDrag / astronomy::JulianYear;
    forLidBlocks(int(traction.size()), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto [a, b, c] = triVertsPtr[i];
            const double length = harmonicTriLengthFromInv(invLenPtr[a], invLenPtr[b], invLenPtr[c]);
            if (length == 0.0) continue;
            const double coefficient = CoeffScale * length;
            const PlanarStrain strain = canReuse
                ? ws.triStrain[size_t(i)]
                : computeFaceStrain(triVertsPtr[i], geometry.triBasis[size_t(i)], ws.tangentVelocity);
            if (!canReuse && wantLocalized) ws.triStrain[size_t(i)] = strain;
            traction[size_t(i)] = {coefficient * (2.0 * strain.xx + strain.yy),
                                   coefficient * (strain.xx + 2.0 * strain.yy),
                                   coefficient * strain.xy};
            if (wantLocalized) {
                ws.triPlastic[size_t(i)] = std::clamp(
                    (nodalPlasticFraction[size_t(a)] + nodalPlasticFraction[size_t(b)] + nodalPlasticFraction[size_t(c)]) * (1.0 / 3.0),
                    0.0, 1.0);
            }
        }
    });

    const auto* __restrict planes = geometry.triPlane.data();
    const auto* __restrict tractions = traction.data();
    const auto* __restrict cellFaceIdxPtr = geometry.cellFaceIdx.data();
    forLidBlocks(int(grid.edges.size()), workPool, [&](int, int first, int last) {
        for (int i = first; i < last; ++i) {
            const auto& edge = grid.edges[size_t(i)];
            const auto projectNormal = [&](int face) {
                const auto [x, y] = planes[size_t(face)].coordinates(edge.normal);
                const double invSq = 1.0 / (x * x + y * y);
                return std::array{x * x * invSq, 2.0 * x * y * invSq, y * y * invSq};
            };
            const auto projA = projectNormal(edge.triA);
            const auto projB = projectNormal(edge.triB);
            const auto applyProj = [](const std::array<double, 3>& p, const PlanarStrain& t) {
                return t.xx * p[0] + t.xy * p[1] + t.yy * p[2];
            };
            const double bridgeLoad = 0.5 * (applyProj(projA, tractions[size_t(edge.triA)])
                                           + applyProj(projB, tractions[size_t(edge.triB)]));
            double comp = std::max(0.0, -bridgeLoad);
            // Force continuity across a shear-weakened fault: sample intact 1st- and precomputed
            // deduplicated 2nd-ring plate triangles behind the converging edge (SoA triPlane only).
            if (bridgeLoad < 0.0) {
                const auto normalStressOn = [&](int face) {
                    const auto [x, y] = planes[size_t(face)].coordinates(edge.normal);
                    const auto [xx, yy, xy] = tractions[size_t(face)];
                    return (xx * x * x + 2.0 * xy * x * y + yy * y * y) / (x * x + y * y);
                };
                const std::array endpoints{edge.left, edge.right};
                const auto& secondRing = geometry.contactSecondRing[size_t(i)];
                double flankSide[2] = {0.0, 0.0};
                for (int side = 0; side < 2; ++side) {
                    const int cell = endpoints[side];
                    const uint8_t mask = geometry.contactFlanks[size_t(i)][size_t(side)];
                    const auto& cFaces = cellFaceIdxPtr[cell];
                    for (int bit = 0; bit < grid.degree[size_t(cell)]; ++bit) {
                        if (!(mask & (1u << bit))) continue;
                        flankSide[side] = std::max(flankSide[side], std::max(0.0, -normalStressOn(cFaces[bit])));
                    }
                    const uint8_t n2 = secondRing.count[size_t(side)];
                    const auto& ring2 = secondRing.tris[size_t(side)];
                    for (uint8_t s = 0; s < n2; ++s)
                        flankSide[side] = std::max(flankSide[side], std::max(0.0, -normalStressOn(ring2[s])));
                }
                comp = std::max(comp, 0.5 * (flankSide[0] + flankSide[1]));
            }
            compression[size_t(i)] = comp;
            if (!wantLocalized) continue;
            if (wantClosing) localizedClosing[size_t(i)] = 0.0;
            if (wantOpening) localizedOpening[size_t(i)] = 0.0;
            const double pFracA = ws.triPlastic[size_t(edge.triA)];
            const double pFracB = ws.triPlastic[size_t(edge.triB)];
            // Exact early-exit: if neither bridge triangle has positive plastic fraction,
            // bridgeClosePlastic and bridgeOpenPlastic are guaranteed zero (~85% of edges).
            if (pFracA <= 0.0 && pFracB <= 0.0) continue;
            double bridgeArea = 0.0;
            double bridgeCloseTotal = 0.0, bridgeClosePlastic = 0.0;
            double bridgeOpenTotal = 0.0, bridgeOpenPlastic = 0.0;
            const std::array<int, 2> bFaces{edge.triA, edge.triB};
            const std::array<double, 2> bPlastics{pFracA, pFracB};
            const std::array<std::array<double, 3>, 2> bProjs{projA, projB};
            for (int b = 0; b < 2; ++b) {
                const int face = bFaces[size_t(b)];
                const double area = 0.5 * geometry.triTwiceArea[size_t(face)];
                bridgeArea += area;
                const double pFrac = bPlastics[size_t(b)];
                if (pFrac < 0.0) continue;
                const double norm = applyProj(bProjs[size_t(b)], ws.triStrain[size_t(face)]);
                if (wantClosing && norm < 0.0) {
                    const double total = -norm;
                    bridgeCloseTotal += area * total;
                    bridgeClosePlastic += area * (pFrac * total);
                }
                if (wantOpening && norm > 0.0) {
                    bridgeOpenTotal += area * norm;
                    bridgeOpenPlastic += area * (pFrac * norm);
                }
            }
            if (!(bridgeClosePlastic > 0.0 || bridgeOpenPlastic > 0.0)) continue;
            auto faceNormalStrain = [&](int face) {
                const auto [x, y] = planes[size_t(face)].coordinates(edge.normal);
                const auto [xx, yy, xy] = ws.triStrain[size_t(face)];
                const double norm = (xx * x * x + 2.0 * xy * x * y + yy * y * y) / (x * x + y * y);
                return std::array{norm, ws.triPlastic[size_t(face)]};
            };
            double flankCloseTotal = 0.0, flankClosePlastic = 0.0;
            double flankOpenTotal = 0.0, flankOpenPlastic = 0.0;
            bool bothFlanksSupported = true;
            const std::array endpoints{edge.left, edge.right};
            for (int side = 0; side < 2; ++side) {
                const int cell = endpoints[side];
                const uint8_t mask = geometry.contactFlanks[size_t(i)][size_t(side)];
                const auto& cFaces = cellFaceIdxPtr[cell];
                double sideCloseTotal = 0.0, sideClosePlastic = 0.0;
                double sideOpenTotal = 0.0, sideOpenPlastic = 0.0;
                bool supported = false;
                for (int bit = 0; bit < grid.degree[size_t(cell)]; ++bit) {
                    if (!(mask & (1u << bit))) continue;
                    const int face = cFaces[bit];
                    if (ws.triPlastic[size_t(face)] < 0.0) continue;
                    supported = true;
                    const auto [norm, pFrac] = faceNormalStrain(face);
                    if (wantClosing && norm < 0.0) {
                        const double total = -norm;
                        sideCloseTotal = std::max(sideCloseTotal, total);
                        sideClosePlastic = std::max(sideClosePlastic, pFrac * total);
                    }
                    if (wantOpening && norm > 0.0) {
                        sideOpenTotal = std::max(sideOpenTotal, norm);
                        sideOpenPlastic = std::max(sideOpenPlastic, pFrac * norm);
                    }
                }
                flankCloseTotal += sideCloseTotal;
                flankClosePlastic += sideClosePlastic;
                flankOpenTotal += sideOpenTotal;
                flankOpenPlastic += sideOpenPlastic;
                bothFlanksSupported &= supported;
            }
            if (!bothFlanksSupported) continue;
            const double chordM = geometry::PlanetRadius * length(grid.centre[size_t(edge.right)] - grid.centre[size_t(edge.left)]);
            if (wantClosing && bridgeClosePlastic > 0.0) {
                // Symmetric central-versus-flanking localization contrast (Li & Gurnis 2024;
                // Buck et al. 2005, credits/planet.md).
                const double excessTotal = bridgeCloseTotal / bridgeArea - flankCloseTotal;
                const double excessPlastic = bridgeClosePlastic / bridgeArea - flankClosePlastic;
                if (excessTotal > 1e-12 && excessPlastic > 1e-12) {
                    const double rate = chordM * std::min(excessTotal, excessPlastic);
                    if (std::isfinite(rate)) localizedClosing[size_t(i)] = rate;
                }
            }
            if (wantOpening && bridgeOpenPlastic > 0.0) {
                // Buck et al. (2005), credits/planet.md: localized axial plastic extension
                // bounded by actual chord extension so rigid rotations contribute zero opening.
                const double excessTotal = bridgeOpenTotal / bridgeArea - flankOpenTotal;
                const double excessPlastic = bridgeOpenPlastic / bridgeArea - flankOpenPlastic;
                if (excessTotal > 1e-12 && excessPlastic > 1e-12) {
                    const double chordExt = std::max(0.0, dot(velocity[size_t(edge.right)] - velocity[size_t(edge.left)], edge.normal));
                    const double rate = std::min(chordExt, chordM * std::min(excessTotal, excessPlastic));
                    if (std::isfinite(rate) && rate > 0.0) localizedOpening[size_t(i)] = rate;
                }
            }
        }
    });
}

} // namespace derivean::sim
