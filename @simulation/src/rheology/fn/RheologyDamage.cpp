#include "rheology/fn/RheologyInternal.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "mantle/constant/Mantle.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "petrology/constant/Crust.hpp"
#include "planet/type/Planet.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"
#include "tectonics/fn/ColumnLoad.hpp"

#include <algorithm>

namespace derivean::rheology {

void updateDamageAndRates(planet::Planet& planet, double dtYears, core::Workers* workers, RheologyWorkspace& ws) {
    const grid::IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    const bool hasDamage = planet.tectonics.damage.size() == std::size_t(n);
    ws.plasticFrac.assign(std::size_t(n), 0.0);
    if (hasDamage) {
        ws.damageScratch.assign(std::size_t(n), 0.0f);
        ws.damageActive.assign(std::size_t(n), 0);
    }
    // Continuum nonlocal strain regularization over local lithospheric thickness H
    // (Bazant & Jirasek 2002 §2.1 Eq. 5, Gaussian weight alpha(r) = exp(-(2 r / H)^2);
    // Bercovici & Ricard 2014, credits/planet.md), without arbitrary mesh or strain cutoffs.
    const double hSpacing = std::max(1.0, grid.meanSpacing);
    const double h2 = hSpacing * hSpacing;
    const double invH2 = 1.0 / h2;
    forRheologyCells(n, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double thickness = ws.cachedLid[std::size_t(i)];
            if (thickness <= 0.0) continue;
            const auto& r = ws.rates[std::size_t(i)];
            planet.lid.strainRate[std::size_t(i)] = float(r.strain);
            planet.lid.shearRate[std::size_t(i)] = float(r.shear);
            planet.lid.divergence[std::size_t(i)] = float(r.divergence);
            planet.lid.viscosity[std::size_t(i)] = float(ws.lengthSquared[std::size_t(i)] * petrology::BasalDrag / (thickness * petrology::LithosphereViscosity));
            double nbrStrainSum = 0.0;
            int nbrSolid = 0;
            const uint8_t deg = grid.degree[std::size_t(i)];
            for (uint8_t k = 0; k < deg; ++k) {
                const int nb = grid.neighbors[std::size_t(i)][k];
                if (ws.cachedLid[std::size_t(nb)] <= 0.0) continue;
                nbrStrainSum += ws.rates[std::size_t(nb)].strain;
                ++nbrSolid;
            }
            const double gaussWeight = core::approx::exp(-4.0 * h2 / (thickness * thickness));
            const double effStrain = nbrSolid > 0
                ? (r.strain + gaussWeight * nbrStrainSum) / (1.0 + double(nbrSolid) * gaussWeight)
                : r.strain;
            const double extShare = extensionShareFor(r);
            const double old = hasDamage ? std::clamp(double(planet.tectonics.damage[std::size_t(i)]), 0.0, 1.0) : 0.0;
            const auto evo = lidDamageEvolution(ws.strengthMeta[std::size_t(i)], ws.strengthLayers[std::size_t(i)],
                                                effStrain / astronomy::JulianYear, extShare,
                                                ws.surfaceKelvin[std::size_t(i)], ws.localMantleK[std::size_t(i)],
                                                old, dtYears, double(planet.crust.magmaShare[std::size_t(i)]));
            ws.plasticFrac[std::size_t(i)] = r.strain > 0.0 ? std::clamp(evo.plasticStrainPerSecond * astronomy::JulianYear / r.strain, 0.0, 1.0) : 0.0;
            if (hasDamage) {
                ws.damageScratch[std::size_t(i)] = float(evo.nextDamage);
                ws.damageActive[std::size_t(i)] = (evo.plasticStrainPerSecond > 0.0) ? 1 : 0;
            }
        }
    });
    ws.anyContinentalRiftCandidate = false;
    {
        const int blocks = lidBlockCount(n);
        ws.deltaSqBlocks.assign(std::size_t(blocks), 0.0);
        forLidBlocks(n, n >= 2048 ? workers : nullptr, [&](int block, int first, int last) {
            for (int i = first; i < last; ++i) {
                if (planet.crust.felsic[std::size_t(i)] > 0.0) {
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
        // Nonlocal damage diffusion over local lithospheric thickness H at its own Bercovici & Ricard (2014)
        // healing rate, bounded strictly by the exact explicit graph-Laplacian CFL stability limit 1 / deg.
        forRheologyCells(n, workers, [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const double thickness = ws.cachedLid[std::size_t(i)];
                if (thickness <= 0.0) continue;
                double d = double(ws.damageScratch[std::size_t(i)]);
                if (ws.damageActive[std::size_t(i)]) {
                    const uint8_t deg = grid.degree[std::size_t(i)];
                    const double recRate = lidDamageRecoveryPerYear(ws.surfaceKelvin[std::size_t(i)], ws.localMantleK[std::size_t(i)]);
                    const double regWeight = std::min(1.0 / double(deg), (thickness * thickness) * invH2 * recRate * dtYears);
                    if (regWeight > 0.0) {
                        double nbrSum = 0.0;
                        int nbrCount = 0;
                        for (uint8_t k = 0; k < deg; ++k) {
                            const int nb = grid.neighbors[std::size_t(i)][k];
                            if (ws.cachedLid[std::size_t(nb)] <= 0.0 || !ws.damageActive[std::size_t(nb)]) continue;
                            nbrSum += double(ws.damageScratch[std::size_t(nb)]);
                            ++nbrCount;
                        }
                        if (nbrCount > 0) d = flerp(d, nbrSum / double(nbrCount), regWeight);
                    }
                }
                planet.tectonics.damage[std::size_t(i)] = float(std::clamp(d, 0.0, 1.0));
            }
        });
    }
}

void projectEdgeFluxAndContact(const planet::Planet& planet, const LidMomentumGeometry& geometry,
                               core::Workers* workers, RheologyWorkspace& ws, LidFlow& flow,
                               bool reuseCachedState) {
    const grid::IcoGrid& grid = *planet.grid;
    const int edgeCount = int(grid.edges.size());
    const auto projectFlux = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const grid::IcoEdge& edge = grid.edges[std::size_t(e)];
            if (ws.cachedLid[std::size_t(edge.left)] <= 0.0 || ws.cachedLid[std::size_t(edge.right)] <= 0.0) {
                flow.flux[std::size_t(e)] = 0.0;
                continue;
            }
            const geometry::Vec3 mid = normalized(grid.centre[std::size_t(edge.left)] + grid.centre[std::size_t(edge.right)]);
            const geometry::Vec3 left = parallelTransport(planet.lid.velocity[std::size_t(edge.left)], grid.centre[std::size_t(edge.left)], mid);
            const geometry::Vec3 right = parallelTransport(planet.lid.velocity[std::size_t(edge.right)], grid.centre[std::size_t(edge.right)], mid);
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
    const bool hasDamage = planet.tectonics.damage.size() == std::size_t(nCells);
    const bool hasFaultSlip = planet.tectonics.faultPlasticSlipM.size() == std::size_t(nCells);
    const bool hasElevation = !planet.topography.elevation.empty();
    const bool hasAltered = !planet.crust.alteredCrust.empty();
    const bool planetHasOcean = planet.ocean.surfaceWater > 0.0;
    const double refMantleViscRatio = std::max(1.0e-6, mantle::mantleSolidViscosityRatio(planet.state.mantlePotentialKelvin));
    const double minLidMaxVisc = 100.0 * (mantle::BulkMantleRefViscosity * refMantleViscRatio);
    constexpr double InvJulianYear = 1.0 / astronomy::JulianYear;
    constexpr double InvBasalDrag = 1.0 / petrology::BasalDrag;
    forRheologyCells(nCells, workers, [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double thickness = ws.cachedLid[std::size_t(i)];
            if (thickness <= 0.0) {
                ws.updated[std::size_t(i)] = 0.0;
                continue;
            }
            const bool weakened = (hasDamage && planet.tectonics.damage[std::size_t(i)] > 0.0f)
                || (hasFaultSlip && planet.tectonics.faultPlasticSlipM[std::size_t(i)] > 0.0f);
            if (!weakened) {
                ws.updated[std::size_t(i)] = ws.lengthSquared[std::size_t(i)];
                continue;
            }
            const double craton = tectonics::cratonShareAt(planet, std::size_t(i));
            const double localFriction = effectiveColumnFriction(planet, std::size_t(i), planetHasOcean, hasElevation, hasAltered);
            const double felsicM = planet.crust.felsic[std::size_t(i)] / grid.area[std::size_t(i)];
            const auto intact = prepareLidStrengthProfile(
                ws.surfaceKelvin[std::size_t(i)], thickness, localFriction,
                craton, 0.0, ws.localMantleK[std::size_t(i)], felsicM, minLidMaxVisc, 1.0, 0.0);
            const auto& r = ws.rates[std::size_t(i)];
            const double extShare = extensionShareFor(r);
            const double intactVisc = lidViscosityForStrain(intact.meta, intact.layers,
                                                            r.strain * InvJulianYear, extShare);
            ws.updated[std::size_t(i)] = std::max(ws.lengthSquared[std::size_t(i)], thickness * intactVisc * InvBasalDrag);
        }
    });
    lidContactCompression(grid, ws.updated, planet.lid.velocity, flow.compression, geometry, workers,
                          ws.plasticFrac, flow.localizedClosing, ws.lidWs.get(), reuseCachedState,
                          flow.localizedOpening);
}

} // namespace derivean::rheology
