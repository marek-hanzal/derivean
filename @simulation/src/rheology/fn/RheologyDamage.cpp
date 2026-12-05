#include "rheology/fn/RheologyInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"
#include "rheology/type/LidMomentumState.hpp"

#include <algorithm>

namespace derivean::rheology {

void updateFabricYieldScale(const RheologyContext& ctx, const LidMomentumGeometry& geometry,
                            core::Workers* workers, RheologyWorkspace& ws) {
    const grid::IcoGrid& grid = ctx.grid;
    const int n = grid.cells;
    const std::size_t nSize = std::size_t(n);
    const bool hasFabric = ctx.fabricAxis.size() == nSize && ctx.fabricAnisotropy.size() == nSize;
    if (!hasFabric) {
        ws.fabricYieldScale.clear();
        return;
    }
    ws.fabricYieldScale.assign(nSize, 1.0);
    if (!ws.lidWs || ws.lidWs->triStrain.size() != grid.triangles.size()) return;
    // Directional suture/fabric reactivation (Vauchez et al. 1998; Tommasi & Vauchez 2001):
    // inherited mechanical anisotropy reduces effective yield stress by up to ~3x (65% reduction)
    // when local principal deformation or shear aligns with the fossil fabric strike, while
    // leaving orthogonal loading near intact lithospheric strength.
    constexpr double MaxFabricSoftening = 0.65;
    const auto& triStrain = ws.lidWs->triStrain;
    forRheologyCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const std::size_t idx = std::size_t(i);
            const double aniso = std::clamp(double(ctx.fabricAnisotropy[idx]), 0.0, 1.0);
            if (!(aniso > 0.0) || ws.cachedLid[idx] <= 0.0) continue;
            const geometry::Vec3 u = grid.centre[idx];
            const geometry::Vec3 rawAxis = ctx.fabricAxis[idx];
            const geometry::Vec3 tanAxis = rawAxis - u * dot(rawAxis, u);
            const double axisLenSq = dot(tanAxis, tanAxis);
            if (!(axisLenSq > 1.0e-12)) continue;
            const geometry::Vec3 f = tanAxis * (1.0 / std::sqrt(axisLenSq));
            double alignedNum = 0.0, totalDen = 0.0;
            const auto& faces = geometry.cellFaceIdx[idx];
            const auto& halfAreas = geometry.cellTriHalfArea[idx];
            const uint8_t deg = grid.degree[idx];
            for (int side = 0; side < deg; ++side) {
                const std::size_t face = std::size_t(faces[side]);
                const PlanarStrain& e = triStrain[face];
                const double w = halfAreas[side];
                const TangentFrame& plane = geometry.triPlane[face];
                double fx = dot(f, plane.x);
                double fy = dot(f, plane.y);
                const double f2 = fx * fx + fy * fy;
                if (!(f2 > 1.0e-12)) continue;
                const double invF = 1.0 / std::sqrt(f2);
                fx *= invF;
                fy *= invF;
                const double nx = -fy, ny = fx;
                const double eff = e.xx * fx * fx + 2.0 * e.xy * fx * fy + e.yy * fy * fy;
                const double enn = e.xx * nx * nx + 2.0 * e.xy * nx * ny + e.yy * ny * ny;
                const double efn = e.xx * fx * nx + e.xy * (fx * ny + fy * nx) + e.yy * fy * ny;
                const double shearTerm = 2.0 * efn * efn;
                // Tommasi & Vauchez (2001): dip-slip reactivation (rifting or thrusting parallel to a
                // fossil belt striking along f) acts on the fault-normal component enn, and strike-slip
                // reactivation acts on efn; stretching/shortening parallel to strike (eff) stays intact.
                alignedNum += w * (enn * enn + shearTerm);
                totalDen += w * (eff * eff + enn * enn + shearTerm);
            }
            if (!(totalDen > 1.0e-36)) continue;
            const double alignment = std::clamp(alignedNum / totalDen, 0.0, 1.0);
            ws.fabricYieldScale[idx] = 1.0 - MaxFabricSoftening * aniso * alignment;
        }
    });
}

void updateDamageAndRates(const RheologyContext& ctx, double dtYears, core::Workers* workers, RheologyWorkspace& ws) {
    const grid::IcoGrid& grid = ctx.grid;
    const int n = grid.cells;
    const bool hasDamage = ctx.damage.size() == std::size_t(n);
    ws.plasticFrac.assign(std::size_t(n), 0.0);
    if (hasDamage) {
        ws.damageScratch.assign(std::size_t(n), 0.0f);
        ws.damageActive.assign(std::size_t(n), 0);
    }
    // Continuum nonlocal strain regularization over local lithospheric thickness H using exact
    // metric edge distances r_ij (Bazant & Jirasek 2002 §2.1 Eq. 5, alpha(r) = exp(-(2 r / H)^2);
    // Bercovici & Ricard 2014, credits/planet.md), suppressing sub-sheet k*H > 1 localization.
    forRheologyCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const std::size_t idx = std::size_t(i);
            const double thickness = ws.cachedLid[idx];
            if (thickness <= 0.0) continue;
            const auto& r = ws.rates[idx];
            ctx.lid.strainRate[idx] = float(r.strain);
            ctx.lid.shearRate[idx] = float(r.shear);
            ctx.lid.divergence[idx] = float(r.divergence);
            ctx.lid.viscosity[idx] = float(ws.lengthSquared[idx] * petrology::BasalDrag / (thickness * petrology::LithosphereViscosity));
            const double invH2 = 1.0 / (thickness * thickness);
            double nbrStrainWeighted = 0.0;
            double nbrWeightSum = 0.0;
            const uint8_t deg = grid.degree[idx];
            for (uint8_t k = 0; k < deg; ++k) {
                const int nb = grid.neighbors[idx][k];
                if (ws.cachedLid[std::size_t(nb)] <= 0.0) continue;
                const double dist = grid.edges[std::size_t(grid.cellEdges[idx][k])].distance;
                const double w = core::approx::exp(-4.0 * dist * dist * invH2);
                nbrStrainWeighted += w * ws.rates[std::size_t(nb)].strain;
                nbrWeightSum += w;
            }
            const double effStrain = nbrWeightSum > 0.0
                ? (r.strain + nbrStrainWeighted) / (1.0 + nbrWeightSum)
                : r.strain;
            const double extShare = extensionShareFor(r);
            const double old = hasDamage ? std::clamp(double(ctx.damage[idx]), 0.0, 1.0) : 0.0;
            const double fScale = ws.fabricYieldScale.size() == std::size_t(n) ? ws.fabricYieldScale[idx] : 1.0;
            const auto evo = lidDamageEvolution(ws.strengthMeta[idx], ws.strengthLayers[idx],
                                                effStrain / astronomy::JulianYear, extShare,
                                                ws.surfaceKelvin[idx], ws.localMantleK[idx],
                                                old, dtYears, ctx.columns[idx].magmaShare, fScale);
            ws.plasticFrac[idx] = r.strain > 0.0 ? std::clamp(evo.plasticStrainPerSecond * astronomy::JulianYear / r.strain, 0.0, 1.0) : 0.0;
            if (hasDamage) {
                ws.damageScratch[idx] = float(evo.nextDamage);
                ws.damageActive[idx] = (evo.plasticStrainPerSecond > 0.0) ? 1 : 0;
            }
        }
    });
    ws.anyContinentalRiftCandidate = false;
    {
        const int blocks = lidBlockCount(n);
        ws.deltaSqBlocks.assign(std::size_t(blocks), 0.0);
        forLidBlocks(n, n >= 2048 ? workers : nullptr, [&](int block, int first, int last) {
            for (int i = first; i < last; ++i) {
                if (ctx.columns[std::size_t(i)].felsicM > 0.0) {
                    ws.deltaSqBlocks[std::size_t(block)] = 1.0;
                    break;
                }
            }
        });
        for (double flag : ws.deltaSqBlocks) {
            if (flag > 0.0) { ws.anyContinentalRiftCandidate = true; break; }
        }
    }
    if (hasDamage && dtYears > 0.0) {
        // Metric Voronoi finite-volume nonlocal damage diffusion over local lithospheric thickness H
        // at its Bercovici & Ricard (2014) healing rate, bounded by exact explicit parabolic CFL.
        forRheologyCells(n, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const std::size_t idx = std::size_t(i);
                const double thickness = ws.cachedLid[idx];
                if (thickness <= 0.0) continue;
                double d = double(ws.damageScratch[idx]);
                if (ws.damageActive[idx]) {
                    const uint8_t deg = grid.degree[idx];
                    const double recRate = lidDamageRecoveryPerYear(ws.surfaceKelvin[idx], ws.localMantleK[idx]);
                    const double diffusivity = (thickness * thickness) * recRate;
                    double wSum = 0.0, flux = 0.0;
                    for (uint8_t k = 0; k < deg; ++k) {
                        const int nb = grid.neighbors[idx][k];
                        if (ws.cachedLid[std::size_t(nb)] <= 0.0 || !ws.damageActive[std::size_t(nb)]) continue;
                        const double w = grid.edges[std::size_t(grid.cellEdges[idx][k])].weight;
                        wSum += w;
                        flux += w * (double(ws.damageScratch[std::size_t(nb)]) - d);
                    }
                    if (wSum > 0.0 && diffusivity > 0.0) {
                        const double stepScale = std::min(0.5 / wSum, diffusivity * dtYears / grid.area[idx]);
                        d += stepScale * flux;
                    }
                }
                ctx.damage[idx] = float(std::clamp(d, 0.0, 1.0));
            }
        });
    }
}

void projectEdgeFluxAndContact(const RheologyContext& ctx, const LidMomentumGeometry& geometry,
                               core::Workers* workers, RheologyWorkspace& ws, LidFlow& flow,
                               bool reuseCachedState) {
    const grid::IcoGrid& grid = ctx.grid;
    const int edgeCount = int(grid.edges.size());
    const auto projectFlux = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const grid::IcoEdge& edge = grid.edges[std::size_t(e)];
            if (ws.cachedLid[std::size_t(edge.left)] <= 0.0 || ws.cachedLid[std::size_t(edge.right)] <= 0.0) {
                flow.flux[std::size_t(e)] = 0.0;
                continue;
            }
            const geometry::Vec3 mid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
            const geometry::Vec3 left = parallelTransport(ctx.lid.velocity[std::size_t(edge.left)], grid.centre[std::size_t(edge.left)], mid);
            const geometry::Vec3 right = parallelTransport(ctx.lid.velocity[std::size_t(edge.right)], grid.centre[std::size_t(edge.right)], mid);
            flow.flux[std::size_t(e)] = 0.5 * dot(left + right, edge.normal) * edge.length;
        }
    };
    if (workers && edgeCount >= 12288) workers->parallelFor(edgeCount, projectFlux, 4096);
    else projectFlux(0, edgeCount);

    flow.compression.resize(std::size_t(edgeCount));
    flow.localizedClosing.resize(std::size_t(edgeCount));
    if (ws.anyContinentalRiftCandidate) flow.localizedOpening.resize(std::size_t(edgeCount));
    else flow.localizedOpening.clear();
    // Evaluate rock-on-rock normal contact compression using the intact (damage = 0)
    // lithospheric viscosity profile at the solved strain rate (Gurnis et al. 2004;
    // Gao & Wang 2014).
    const int nCells = grid.cells;
    ws.updated.resize(std::size_t(nCells));
    const bool hasDamage = ctx.damage.size() == std::size_t(nCells);
    const bool hasFaultSlip = ctx.faultPlasticSlipM.size() == std::size_t(nCells);
    const double refMantleViscRatio = std::max(1.0e-6, mantle::mantleSolidViscosityRatio(ctx.mantlePotentialKelvin));
    const double minLidMaxVisc = 100.0 * (mantle::BulkMantleRefViscosity * refMantleViscRatio);
    constexpr double InvJulianYear = 1.0 / astronomy::JulianYear;
    constexpr double InvBasalDrag = 1.0 / petrology::BasalDrag;
    forRheologyCells(nCells, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const std::size_t idx = std::size_t(i);
            const double thickness = ws.cachedLid[idx];
            if (thickness <= 0.0) {
                ws.updated[idx] = 0.0;
                continue;
            }
            const bool weakened = (hasDamage && ctx.damage[idx] > 0.0f)
                || (hasFaultSlip && ctx.faultPlasticSlipM[idx] > 0.0f)
                || (!ws.fabricYieldScale.empty() && ws.fabricYieldScale[idx] < 1.0);
            if (!weakened) {
                ws.updated[idx] = ws.lengthSquared[idx];
                continue;
            }
            const ColumnMechanics& col = ctx.columns[idx];
            const auto intact = prepareLidStrengthProfile(
                ws.surfaceKelvin[idx], thickness, col.effectiveFriction,
                col.cratonShare, 0.0, ws.localMantleK[idx], col.felsicM, minLidMaxVisc, 1.0, 0.0);
            const auto& r = ws.rates[idx];
            const double extShare = extensionShareFor(r);
            const double intactVisc = lidViscosityForStrain(intact.meta, intact.layers,
                                                            r.strain * InvJulianYear, extShare);
            ws.updated[idx] = std::max(ws.lengthSquared[idx], thickness * intactVisc * InvBasalDrag);
        }
    });
    lidContactCompression(grid, ws.updated, ctx.lid.velocity, flow.compression, geometry, workers,
                          ws.plasticFrac, flow.localizedClosing, ws.lidWs.get(), reuseCachedState,
                          flow.localizedOpening);
}

} // namespace derivean::rheology
