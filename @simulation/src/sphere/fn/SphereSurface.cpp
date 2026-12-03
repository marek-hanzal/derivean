#include "sphere/fn/SphereSlabPath.hpp"
// Isostatic elevation, Stokes dynamic topography, lithospheric flexure CG and slope projection share one owner (723 lines).
#include "sphere/fn/SphereSurface.hpp"
#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "mantle/constant/Mantle.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "petrology/constant/Crust.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "rheology/fn/LidBlockSchedule.hpp"
#include "sphere/fn/PlanetEvolution.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "mantle/fn/Mantle.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "profile/fn/StepProfile.hpp"
#include "sphere/fn/SphereTectonics.hpp"

#include "ocean/constant/SeaLevel.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <span>

namespace derivean::sim {
namespace {

// Lachenbruch & Morgan (1990) Eq. 12 dry asthenospheric freeboard datum derived from
// Parsons & Sclater (1977) Eq. 11 mid-ocean ridge depth (-2500 m below sea level) and
// White et al. (1992) normal oceanic basalt thickness (7.1 km): a zero-age ridge column
// with 7.1 km basalt floats at exactly -2500 m beneath z_sea = 0 (credits/planet.md).
constexpr double MidOceanRidgeDepthM = -2500.0;
constexpr double NormalOceanicBasaltM = 7'100.0;
constexpr double ReferenceDatum =
    MidOceanRidgeDepthM * (1.0 - physics::SeawaterDensity / petrology::AsthenosphereDensity)
    - NormalOceanicBasaltM * (1.0 - petrology::BasaltDensity / petrology::AsthenosphereDensity);
constexpr double QuartzElasticK = 600.0;  // wet-quartz brittle-ductile isotherm (Burov & Diament 1995)
constexpr double OlivineElasticK = 800.0; // olivine elastic core isotherm (Burov & Diament 1995; Watts 2001)
constexpr double FlexRigidityPerTe3 = petrology::LithosphereYoungsModulusPa / (12.0 * (1.0 - petrology::LithospherePoissonRatio * petrology::LithospherePoissonRatio));

double removeRockStock(double& stock, double volume) {
    const double before = stock;
    const double wanted = std::min(stock, volume);
    stock -= wanted;
    // Return the stock actually debited and never round a cut above the request.
    if (before - stock > wanted) stock = std::nextafter(stock, before);
    return before - stock;
}

double effectiveElasticThicknessAt(const planet::Planet& planet, size_t i, bool includeDamage, double radScale) {
    const double localLid = planet.lid.solidLid.empty() ? planet.state.lithosphereM : double(planet.lid.solidLid[i]);
    if (!(localLid > 0.0)) return 0.0;
    const double solid = std::clamp(1.0 - double(planet.crust.magmaShare[i]), 0.0, 1.0);
    if (!(solid > 0.0)) return 0.0;
    const double mTemp = planet.mantleTemp.size() == size_t(planet.grid->cells) ? double(planet.mantleTemp[i]) : 0.0;
    const double surfaceK = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * mTemp;
    const double ambientK = planet.state.mantlePotentialKelvin + mTemp;
    const double lidBaseK = std::min(mantle::PrimordialSolidusK, std::max(surfaceK + 100.0, ambientK));
    const double spanK = std::max(100.0, lidBaseK - surfaceK);

    const double felsicM = planet.crust.felsic.size() == size_t(planet.grid->cells)
        ? planet.crust.felsic[i] / planet.grid->area[i] : 0.0;
    const double craton = cratonShareAt(planet, i);
    // Smooth two-layer steady conductive + radiogenic geotherm across all felsic thicknesses
    // (no C0 cliff at 4 km; Jaupart & Mareschal 2015; Burov & Diament 1995; Watts 2001).
    const double radProdWm3 = felsicM > 0.0 ? crustalRadiogenicProductionWm3(radScale, craton) : 0.0;
    // 800 K (~525 C) olivine elastic core isotherm (Burov & Diament 1995; Watts 2001).
    // Depleted cratons naturally obtain deeper zOlivine from their 0.42 uW/m³ radiogenic
    // production (Jaupart & Mareschal 2015 Table 4) without any artificial Te multiplier.
    const double zOlivine = felsicM > 0.0
        ? crustalIsothermDepthM(OlivineElasticK, localLid, felsicM, surfaceK, lidBaseK, radProdWm3)
        : localLid * std::clamp((OlivineElasticK - surfaceK) / spanK, 0.0, 1.0);
    double te = std::min(localLid, zOlivine);
    if (felsicM > 0.0) {
        // Burov & Diament (1995) Eqs. 6-8: crust-mantle mechanical decoupling initiates once
        // the Moho exceeds the 600 K wet-quartz ductile threshold and completes across the
        // 600-800 K quartz-to-olivine ductile transition span.
        const double mohoK = conductiveGeothermAt(felsicM, localLid, felsicM, surfaceK, lidBaseK, radProdWm3);
        const double decouple = std::clamp(
            (mohoK - QuartzElasticK) / (OlivineElasticK - QuartzElasticK), 0.0, 1.0);
        if (decouple > 0.0) {
            const double zQuartz = std::min(
                felsicM, crustalIsothermDepthM(QuartzElasticK, localLid, felsicM, surfaceK, lidBaseK, radProdWm3));
            const double hMantle = std::max(0.0, zOlivine - felsicM);
            const double teDecoupled = core::approx::cbrt(zQuartz * zQuartz * zQuartz + hMantle * hMantle * hMantle);
            te = std::fma(decouple, teDecoupled - te, te);
        }
    }
    const double damage = (includeDamage && planet.tectonics.damage.size() == size_t(planet.grid->cells))
        ? std::clamp(double(planet.tectonics.damage[i]), 0.0, 1.0) : 0.0;
    // Burov & Diament (1995) §3: flexural rigidity D ~ Te^3 scales with brittle frictional
    // yield from intact hydrostatic Byerlee friction mu_intact = 0.60 * (1 - rho_w / rho_c)
    // (Byerlee 1978; Brace & Kohlstedt 1980) down to mature fault-gouge MinFaultFriction (0.04;
    // Saffer & Tobin 2011; Gao & Wang 2014), giving Te_damaged / Te_intact = (mu_eff / mu_intact)^(1/3).
    constexpr double ByerleeInternalFriction = 0.60;
    constexpr double HydrostaticIntactFriction =
        ByerleeInternalFriction * (1.0 - physics::LiquidEquivalentDensity / petrology::FelsicDensity);
    constexpr double FrictionRigidityFloor = petrology::MinFaultFriction / HydrostaticIntactFriction;
    const double damageRigidityRatio = std::fma(damage, FrictionRigidityFloor - 1.0, 1.0);
    te *= core::approx::cbrt(damageRigidityRatio) * solid;
    return std::clamp(te, 0.0, localLid);
}

} // namespace

// Effective elastic thickness Te (Burov & Diament 1995; Watts 2001): tracks the ~800 K
// olivine elastic core on oceans and coupled cold cratons (60-100 km), decouples to
// (h_uc^3 + h_ml^3)^(1/3) (12-25 km) across warm radiogenic quartz-feldspar lower crust
// in hot orogens, and weakens smoothly with fault damage and partial melt.
double effectiveElasticThicknessM(const planet::Planet& planet, size_t i, bool includeDamage) {
    return effectiveElasticThicknessAt(planet, i, includeDamage, mantle::radiogenicHeatAt(planet.time));
}

double sphereReferenceDatumM() {
    return ReferenceDatum;
}

double lithosphericFlexuralRigidity(double elasticThicknessM) {
    const double te = std::max(0.0, elasticThicknessM);
    return FlexRigidityPerTe3 * te * te * te;
}

namespace {

struct FlexWorkspace {
    int cachedLevel{-1};
    std::vector<std::array<int32_t, 6>> nbrs;
    std::vector<std::array<double, 6>> baseWeights;
    std::vector<std::array<double, 6>> weights;
    std::vector<double> invArea;
    std::vector<double> invDiag, scratch, applied, residual, precond, direction, partialA, partialB;
    std::vector<std::array<double, 4>> partial4;
    std::vector<double> slabMassKg, externalM, kNorm, rigidityNorm, rhs, flexed, height, dynTopo;
    std::vector<uint8_t> brokenEdge;
};

FlexWorkspace& flexWorkspace() {
    static thread_local FlexWorkspace tlsWs;
    return tlsWs;
}

// Spatially varying elastic plate on a fluid foundation,
//   K_norm(x) w + ∇²(R(x) ∇²w) = rhs,
// where K_norm = (ρ_m - ρ_fill) / ρ_m (submarine seawater vs air restoring buoyancy; Watts 2001)
// and R(x) = D(x) / (ρ_m g). Active subduction megathrust edges zero their stencil coupling
// symmetrically (broken-plate free-edge condition; Zhong & Gurnis 1994; Turcotte & Schubert 2014),
// keeping the area-weighted operator strictly SPD on the closed sphere.
void flexSphereSystem(const grid::IcoGrid& grid, FlexWorkspace& ws,
                      std::vector<double>& solution,
                      std::span<const double> rhsIn,
                      std::span<const double> kNorm,
                      std::span<const double> rigidityNorm,
                      std::span<const uint8_t> brokenEdge,
                      bool anyBroken,
                      core::Workers* workers) {
    const int n = grid.cells;
    if (rigidityNorm.size() != size_t(n) || kNorm.size() != size_t(n) || rhsIn.size() != size_t(n)) return;
    if (ws.cachedLevel != grid.level || ws.baseWeights.size() != size_t(n)) {
        ws.cachedLevel = grid.level;
        ws.nbrs.resize(size_t(n));
        ws.baseWeights.resize(size_t(n));
        ws.weights.resize(size_t(n));
        ws.invArea.resize(size_t(n));
        for (int i = 0; i < n; ++i) {
            ws.invArea[size_t(i)] = 1.0 / grid.area[size_t(i)];
            ws.nbrs[size_t(i)].fill(i);
            ws.baseWeights[size_t(i)].fill(0.0);
            for (int k = 0; k < grid.degree[size_t(i)]; ++k) {
                ws.nbrs[size_t(i)][size_t(k)] = grid.neighbors[size_t(i)][size_t(k)];
                ws.baseWeights[size_t(i)][size_t(k)] = grid.edges[size_t(grid.cellEdges[size_t(i)][size_t(k)])].weight;
            }
        }
    }
    bool anyFlex = false;
    for (int i = 0; i < n; ++i) anyFlex |= rigidityNorm[size_t(i)] > 0.0;
    if (!anyFlex) {
        for (int i = 0; i < n; ++i) solution[size_t(i)] = rhsIn[size_t(i)] / kNorm[size_t(i)];
        return;
    }

    const bool useBroken = anyBroken && brokenEdge.size() == grid.edges.size();
    ws.invDiag.resize(size_t(n));
    ws.scratch.resize(size_t(n));
    ws.applied.resize(size_t(n));
    ws.residual.resize(size_t(n));
    ws.precond.resize(size_t(n));
    ws.direction.resize(size_t(n));
    const int blockSize = rheology::lidBlockSize(n);
    const int blocks = rheology::lidBlockCount(n);
    ws.partialA.resize(size_t(blocks));
    ws.partialB.resize(size_t(blocks));
    ws.partial4.resize(size_t(blocks));

    const auto& activeWeights = useBroken ? ws.weights : ws.baseWeights;
    const double* __restrict invAPtr = ws.invArea.data();
    const double* __restrict rigPtr = rigidityNorm.data();
    const double* __restrict kPtr = kNorm.data();
    const double* __restrict rhsPtr = rhsIn.data();
    const double* __restrict areaPtr = grid.area.data();
    const auto* __restrict nbrPtr = ws.nbrs.data();
    const auto* __restrict wPtr = activeWeights.data();
    double* __restrict invDPtr = ws.invDiag.data();
    double* __restrict solPtr = solution.data();
    double* __restrict scPtr = ws.scratch.data();
    double* __restrict appPtr = ws.applied.data();
    double* __restrict resPtr = ws.residual.data();
    double* __restrict precPtr = ws.precond.data();
    double* __restrict dirPtr = ws.direction.data();
    double* __restrict partAPtr = ws.partialA.data();
    double* __restrict partBPtr = ws.partialB.data();
    auto* __restrict part4Ptr = ws.partial4.data();
    profile::StepProfile* prof = profile::activeProfile();

    // Persistent-team PCG eliminates per-iteration thread-pool wakeups while fixed ascending
    // block reductions keep 1-vs-N thread outputs bit-identical. Cap at 8 threads on L6
    // (10 blocks/thread) and 4 threads on L4 to avoid OS barrier-preemption convoys.
    auto runBody = [&](int tid, int teamSize, core::Workers::TeamBarrier& barrier) noexcept {
        const int bBegin = (blocks * tid) / teamSize;
        const int bEnd = (blocks * (tid + 1)) / teamSize;

        if (useBroken) {
            for (int b = bBegin; b < bEnd; ++b) {
                const int first = b * blockSize;
                const int last = std::min(first + blockSize, n);
                for (int i = first; i < last; ++i) {
                    const uint8_t deg = grid.degree[size_t(i)];
                    auto& w = ws.weights[size_t(i)];
                    w = ws.baseWeights[size_t(i)];
                    for (int k = 0; k < deg; ++k) {
                        if (brokenEdge[size_t(grid.cellEdges[size_t(i)][k])]) w[k] = 0.0;
                    }
                }
            }
            barrier.sync(teamSize);
        }

        // Exact diagonal of A = K_norm + L R L and global buoyancy projection moments.
        for (int b = bBegin; b < bEnd; ++b) {
            const int first = b * blockSize;
            const int last = std::min(first + blockSize, n);
            double rhsInt = 0.0, solInt = 0.0, kInt = 0.0, rhsScale = 0.0;
            for (int i = first; i < last; ++i) {
                const uint8_t deg = grid.degree[size_t(i)];
                const auto& nbrs = grid.neighbors[size_t(i)];
                const auto& w = wPtr[i];
                double sumW = 0.0, nbrDiag = 0.0;
                for (int k = 0; k < deg; ++k) {
                    const double wk = w[k];
                    if (wk == 0.0) continue;
                    sumW += wk;
                    const int j = nbrs[k];
                    const double edgeTerm = wk * invAPtr[j];
                    nbrDiag += rigPtr[j] * edgeTerm * wk;
                }
                const double selfTerm = sumW * invAPtr[i];
                const double diag = kPtr[i] + rigPtr[i] * selfTerm * selfTerm + nbrDiag * invAPtr[i];
                const double invD = 1.0 / std::max(kPtr[i], diag);
                invDPtr[i] = invD;
                const double a = areaPtr[i];
                const double k = kPtr[i];
                const double r = rhsPtr[i];
                rhsInt += a * r;
                solInt += a * k * solPtr[i];
                kInt += a * k;
                rhsScale += a * r * r * invD;
            }
            part4Ptr[b] = {rhsInt, solInt, kInt, rhsScale};
        }
        barrier.sync(teamSize);

        // Project warm-started initial guess onto exact global buoyancy balance
        // sum(area * kNorm * w) == sum(area * rhs) before CG begins.
        double rhsInt = 0.0, solInt = 0.0, kInt = 0.0, rhsScale = 0.0;
        for (int b = 0; b < blocks; ++b) {
            rhsInt += part4Ptr[b][0];
            solInt += part4Ptr[b][1];
            kInt += part4Ptr[b][2];
            rhsScale += part4Ptr[b][3];
        }
        if (kInt > 0.0) {
            const double meanShift = (rhsInt - solInt) / kInt;
            if (std::isfinite(meanShift) && std::abs(meanShift) > 0.0) {
                for (int b = bBegin; b < bEnd; ++b) {
                    const int first = b * blockSize;
                    const int last = std::min(first + blockSize, n);
                    for (int i = first; i < last; ++i) solPtr[i] += meanShift;
                }
                barrier.sync(teamSize);
            }
        }

        auto teamApplyAndDot = [&](const double* __restrict inPtr, bool computeDot) -> double {
            for (int b = bBegin; b < bEnd; ++b) {
                const int first = b * blockSize;
                const int last = std::min(first + blockSize, n);
                for (int i = first; i < last; ++i) {
                    const auto& nb = nbrPtr[i];
                    const auto& w = wPtr[i];
                    const double ci = inPtr[i];
                    const double sum = w[0] * (inPtr[nb[0]] - ci) + w[1] * (inPtr[nb[1]] - ci)
                                     + w[2] * (inPtr[nb[2]] - ci) + w[3] * (inPtr[nb[3]] - ci)
                                     + w[4] * (inPtr[nb[4]] - ci) + w[5] * (inPtr[nb[5]] - ci);
                    scPtr[i] = rigPtr[i] * (sum * invAPtr[i]);
                }
            }
            barrier.sync(teamSize);
            for (int b = bBegin; b < bEnd; ++b) {
                const int first = b * blockSize;
                const int last = std::min(first + blockSize, n);
                double dotSum = 0.0;
                for (int i = first; i < last; ++i) {
                    const auto& nb = nbrPtr[i];
                    const auto& w = wPtr[i];
                    const double si = scPtr[i];
                    const double sum = w[0] * (scPtr[nb[0]] - si) + w[1] * (scPtr[nb[1]] - si)
                                     + w[2] * (scPtr[nb[2]] - si) + w[3] * (scPtr[nb[3]] - si)
                                     + w[4] * (scPtr[nb[4]] - si) + w[5] * (scPtr[nb[5]] - si);
                    const double val = kPtr[i] * inPtr[i] + (sum * invAPtr[i]);
                    appPtr[i] = val;
                    if (computeDot) dotSum += areaPtr[i] * inPtr[i] * val;
                }
                if (computeDot) partAPtr[b] = dotSum;
            }
            if (!computeDot) return 0.0;
            barrier.sync(teamSize);
            double sum = 0.0;
            for (int b = 0; b < blocks; ++b) sum += partAPtr[b];
            return sum;
        };

        teamApplyAndDot(solPtr, false);
        for (int b = bBegin; b < bEnd; ++b) {
            const int first = b * blockSize;
            const int last = std::min(first + blockSize, n);
            double sum = 0.0;
            for (int i = first; i < last; ++i) {
                const double r = rhsPtr[i] - appPtr[i];
                const double z = r * invDPtr[i];
                resPtr[i] = r;
                precPtr[i] = z;
                dirPtr[i] = z;
                sum += areaPtr[i] * r * z;
            }
            partBPtr[b] = sum;
        }
        barrier.sync(teamSize);
        double error = 0.0;
        for (int b = 0; b < blocks; ++b) error += partBPtr[b];
        // 1e-14 squared relative residual (~1e-7 relative L2 error on metres, matching float elevation
        // and preserving < 0.05 m global buoyancy integral across all cells).
        const double target = rhsScale > 0.0 ? rhsScale * 1.0e-14 : error * 1.0e-12;
        constexpr int MaxIterations = 512;
        for (int iteration = 0; iteration < MaxIterations && error > target && std::isfinite(error); ++iteration) {
            if (tid == 0 && prof) prof->flexCgIters.fetch_add(1, std::memory_order_relaxed);
            const double denom = teamApplyAndDot(dirPtr, true);
            if (!(denom > 0.0) || !std::isfinite(denom)) break;
            const double step = error / denom;
            if (!std::isfinite(step)) break;
            for (int b = bBegin; b < bEnd; ++b) {
                const int first = b * blockSize;
                const int last = std::min(first + blockSize, n);
                double sum = 0.0;
                for (int i = first; i < last; ++i) {
                    solPtr[i] += step * dirPtr[i];
                    const double r = resPtr[i] - step * appPtr[i];
                    const double z = r * invDPtr[i];
                    resPtr[i] = r;
                    precPtr[i] = z;
                    sum += areaPtr[i] * r * z;
                }
                partBPtr[b] = sum;
            }
            barrier.sync(teamSize);
            double next = 0.0;
            for (int b = 0; b < blocks; ++b) next += partBPtr[b];
            if (!std::isfinite(next)) break;
            const double ratio = next / error;
            for (int b = bBegin; b < bEnd; ++b) {
                const int first = b * blockSize;
                const int last = std::min(first + blockSize, n);
                for (int i = first; i < last; ++i)
                    dirPtr[i] = precPtr[i] + ratio * dirPtr[i];
            }
            barrier.sync(teamSize);
            error = next;
        }
    };

    if (workers && n >= 2048) {
        const int maxTeam = std::min(n >= 8192 ? 8 : 4, blocks);
        workers->runTeam(maxTeam, runBody);
    } else {
        core::Workers::TeamBarrier dummy;
        runBody(0, 1, dummy);
    }
}

} // namespace

double sedimentVolume(double felsic, double basalt) {
    return (felsic * petrology::FelsicDensity + basalt * petrology::BasaltDensity) / petrology::SedimentDensity;
}

double sedimentVolume(const planet::Planet& planet, size_t cell) {
    return sedimentVolume(planet.crust.sediment[cell], planet.crust.basaltSediment.empty() ? 0.0 : planet.crust.basaltSediment[cell]);
}

double residueVolume(double basaltEquivalentM3) {
    return basaltEquivalentM3 * petrology::BasaltDensity / petrology::ResidualDensity;
}

SurfaceCut cutSphereCover(planet::Planet& planet, size_t cell, double volume) {
    const double cover = sedimentVolume(planet, cell);
    if (cover <= 0.0 || volume <= 0.0) return {};
    const double removed = std::min(cover, volume);
    const double fraction = removed / cover;
    const double felsic = removeRockStock(planet.crust.sediment[cell], planet.crust.sediment[cell] * fraction);
    const double basalt = planet.crust.basaltSediment.empty() ? 0.0
        : removeRockStock(planet.crust.basaltSediment[cell], planet.crust.basaltSediment[cell] * fraction);
    return {felsic, basalt, 0.0, sedimentVolume(felsic, basalt)};
}

SurfaceCut cutSphereBedrock(planet::Planet& planet, size_t cell, double volume) {
    if (volume <= 0.0) return {};
    const double priorBasalt = planet.crust.basalt[cell];
    const double felsic = removeRockStock(planet.crust.felsic[cell], volume);
    const double basalt = removeRockStock(planet.crust.basalt[cell], volume - felsic);
    SurfaceCut cut{felsic, basalt, 0.0, felsic + basalt};
    if (!planet.crust.alteredCrust.empty()) {
        auto& altered = planet.crust.alteredCrust[cell];
        const double remaining = std::max(0.0, volume - cut.volume);
        const double basaltEquivalent = removeRockStock(altered.residue, remaining * petrology::ResidualDensity / petrology::BasaltDensity);
        cut.basalt += basaltEquivalent;
        cut.volume += residueVolume(basaltEquivalent);
        if (basalt > 0.0)
            cut.water = cutCrustWater(altered, planet.grid->area[cell], priorBasalt, basalt, CrustSide::Surface);
    }
    return cut;
}

SurfaceCut cutSphereSurface(planet::Planet& planet, size_t cell, double volume) {
    const double coverVolume = sedimentVolume(planet, cell);
    const auto cover = cutSphereCover(planet, cell, volume);
    const auto rock = cutSphereBedrock(planet, cell, volume - coverVolume);
    return {cover.felsic + rock.felsic, cover.basalt + rock.basalt, rock.water, cover.volume + rock.volume};
}

void updateSphereElevation(planet::Planet& planet, core::Workers* workers) {
    const grid::IcoGrid& grid = *planet.grid;
    const int32_t n = grid.cells;
    const size_t nSize = size_t(n);
    FlexWorkspace& ws = flexWorkspace();

    // Gather signed attached slab mass excess per donor cell (buoyant subducted continent
    // offsets dense slab suction, matching SphereSubduction.cpp) and mark active megathrust
    // edges for broken-plate free-edge flexure (Zhong & Gurnis 1994; Watts 2001).
    auto& slabMassKg = ws.slabMassKg;
    auto& brokenEdge = ws.brokenEdge;
    slabMassKg.assign(nSize, 0.0);
    brokenEdge.assign(grid.edges.size(), 0);
    bool anyBroken = false;
    const auto activeBreakKgFor = [&](int donor) {
        const double lid = planet.lid.solidLid.empty() ? planet.state.lithosphereM : double(planet.lid.solidLid[size_t(donor)]);
        return activeSlabPullThresholdKgPerM(effectiveElasticThicknessM(planet, size_t(donor), false), lid);
    };
    for (const auto& contact : planet.tectonics.underthrust) {
        if (contact.donor < 0 || contact.donor >= n || contact.edge < 0 || size_t(contact.edge) >= grid.edges.size()) continue;
        slabMassKg[size_t(contact.donor)] += contact.path.signedAttachedKg;
        if (contact.path.signedAttachedKg > activeBreakKgFor(contact.donor) * grid.edges[size_t(contact.edge)].length) {
            brokenEdge[size_t(contact.edge)] = 1;
            anyBroken = true;
        }
    }
    if (planet.tectonics.slabPullMass.size() == nSize) {
        for (int i = 0; i < n; ++i) {
            const uint8_t deg = grid.degree[size_t(i)];
            double cellBreakKgPerM = -1.0;
            for (uint8_t k = 0; k < deg; ++k) {
                const double m = planet.tectonics.slabPullMass[size_t(i)][k];
                if (m != 0.0) {
                    slabMassKg[size_t(i)] += m;
                    if (m > 0.0) {
                        const int e = grid.cellEdges[size_t(i)][k];
                        if (cellBreakKgPerM < 0.0) cellBreakKgPerM = activeBreakKgFor(i);
                        if (m > cellBreakKgPerM * grid.edges[size_t(e)].length) {
                            brokenEdge[size_t(e)] = 1;
                            anyBroken = true;
                        }
                    }
                }
            }
        }
    }

    const bool hasOcean = planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel != ocean::DryWaterLevel && planet.ocean.oceanWet.size() == nSize;
    const bool hasMagma = planet.crust.magmaticCrust.size() == nSize;
    const bool canWarmStart = planet.topography.elevation.size() == nSize;

    auto& externalM = ws.externalM;
    auto& kNorm = ws.kNorm;
    auto& rigidityNorm = ws.rigidityNorm;
    auto& rhs = ws.rhs;
    auto& flexed = ws.flexed;
    externalM.resize(nSize);
    kNorm.resize(nSize);
    rigidityNorm.resize(nSize);
    rhs.resize(nSize);
    flexed.resize(nSize);

    const double radScale = mantle::radiogenicHeatAt(planet.time);
    const bool hasBasement = planet.crust.basement.size() == nSize;
    const bool hasDivergence = planet.lid.divergence.size() == nSize;
    // Exact wavelength-dependent spherical-shell Stokes surface dynamic topography (-tau_rr(1)/(rho_asth*g);
    // Hager & Richards 1989; Forte & Peltier 1987; Kramer et al. 2021). Entering `rhs` in air-loaded
    // asthenosphere-compensated metres automatically applies submarine seawater amplification via kNorm
    // and elastic-plate flexural filtering via rigidityNorm. Skip when synthetic fixtures zero mantleTemp.
    const bool hasMantleThermal = planet.mantleTemp.size() == nSize
        && std::any_of(planet.mantleTemp.begin(), planet.mantleTemp.end(), [](float t) { return t != 0.0f; });
    std::span<const double> dynTopoField;
    double northDynTopo = 0.0, southDynTopo = 0.0;
    if (hasMantleThermal && planet.mantle.basis && planet.mantleCellSamples
        && planet.mantleCellSamples->size() == nSize && !planet.mantle.temp.empty()) {
        if (planet.mantle.dynamicTopographyM.size() == planet.mantle.temp.size()) {
            dynTopoField = planet.mantle.dynamicTopographyM;
        } else {
            mantle::computeMantleDynamicTopography(planet.mantle, ws.dynTopo);
            if (ws.dynTopo.size() == planet.mantle.temp.size()) dynTopoField = ws.dynTopo;
        }
        if (!dynTopoField.empty()) {
            const spectral::SpectralBasis& mb = planet.mantle.spectralBasis();
            const double invLon = mb.nLon > 0 ? 1.0 / double(mb.nLon) : 0.0;
            const int southBase = (mb.nLat - 1) * mb.nLon;
            for (int i = 0; i < mb.nLon; ++i) {
                northDynTopo += dynTopoField[size_t(i)];
                southDynTopo += dynTopoField[size_t(southBase + i)];
            }
            northDynTopo *= invLon;
            southDynTopo *= invLon;
        }
    }
    const auto evalElev = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const size_t idx = size_t(i);
            const double area = grid.area[idx];
            const auto load = sphereColumnLoadAt(planet, idx);
            planet.crust.crust[idx] = float(load.crustM);

            const double te = effectiveElasticThicknessAt(planet, idx, true, radScale);
            const double dFlex = FlexRigidityPerTe3 * te * te * te;
            rigidityNorm[idx] = dFlex / (petrology::AsthenosphereDensity * physics::Gravity);

            // Exact 1-shot submarine restoring buoyancy (Watts 2001, Eq. 3.16):
            // submarine cells absorb seawater displacement into kNorm * w on the LHS
            // rather than lagging waterLoad, avoiding kNorm^2 double-counting and 1.45x
            // trench drawdown inflation.
            const bool submarine = hasOcean && planet.ocean.oceanWet[idx] != 0;
            const double fillDensity = submarine ? physics::SeawaterDensity : 0.0;
            const double restoringDensity = petrology::AsthenosphereDensity - fillDensity;
            kNorm[idx] = restoringDensity / petrology::AsthenosphereDensity;

            // Physical trench drawdown from actual attached slab mass excess normalized
            // over local flexural trench half-wavelength pi * alpha (Zhong & Gurnis 1994;
            // Billen & Gurnis 2001). Falls back to eclogite contrast when only slabBasalt exists.
            double attachedExcessKg = slabMassKg[idx];
            if (attachedExcessKg <= 0.0 && planet.tectonics.underthrust.empty() && planet.tectonics.slabPullMass.empty()) {
                const double slabVol = slabVolumeAt(planet, idx);
                if (slabVol > 0.0)
                    attachedExcessKg = slabVol * (petrology::BasaltDensity / petrology::ResidualDensity) * (petrology::ResidualDensity - mantle::MantleDensity);
            }
            double slabStressOverRhoM = 0.0;
            if (attachedExcessKg > 0.0) {
                const double alphaM = dFlex > 0.0
                    ? std::sqrt(std::sqrt(4.0 * dFlex / (restoringDensity * physics::Gravity)))
                    : 0.0;
                const double trenchWidthM = std::numbers::pi * alphaM;
                const double slabFootprint = std::max(area, std::sqrt(area) * trenchWidthM);
                constexpr double MaxTrenchDrawdownM = 6'500.0;
                const double rawSlabNorm = (SlabStressGuideEfficiency * attachedExcessKg / slabFootprint) / petrology::AsthenosphereDensity;
                const double maxSlabNorm = MaxTrenchDrawdownM * kNorm[idx];
                slabStressOverRhoM = maxSlabNorm * core::approx::tanh(rawSlabNorm / maxSlabNorm);
            }

            double thermal = 0.0;
            if (!dynTopoField.empty()) {
                const spectral::SpectralBasis& mb = planet.mantle.spectralBasis();
                thermal = mantle::interpolateMantle((*planet.mantleCellSamples)[idx], dynTopoField);
                const geometry::Vec3 u = grid.centre[idx];
                if (!mb.mu.empty() && (u.z > mb.mu.front() || u.z < mb.mu.back())) {
                    const bool north = u.z > 0.0;
                    const double cosRing = mb.cosLat[size_t(north ? 0 : mb.nLat - 1)];
                    const double cosU = std::sqrt(std::max(0.0, 1.0 - u.z * u.z));
                    const double poleWeight = cosRing > 0.0 ? std::clamp(1.0 - cosU / cosRing, 0.0, 1.0) : 1.0;
                    if (poleWeight > 0.0)
                        thermal = std::lerp(thermal, north ? northDynTopo : southDynTopo, poleWeight);
                }
            }

            // Separate external surface loads resting atop the elastic plate (unconsolidated
            // sediment, extrusive lava, and active orogenic supracrustal thrust wedges above
            // the 41.5 km continental shield/platform thickness, Christensen & Mooney 1995 Table 3;
            // Beaumont 1981; Jordan 1981; Burov & Diament 1995; Watts 2001) from subsurface Moho loads.
            const double sedM = sedimentVolume(planet, idx) / area;
            // Thermally expanded molten lava column thickness (matching SphereColumnLoad.cpp;
            // Stolper et al. 1981; Lange & Carmichael 1987) so load.airyM - lavaM loads 100%
            // of the conserved lava mass onto the elastic plate.
            const double lavaM = hasMagma ? (planet.crust.magmaticCrust[idx].lava.volume / area) / petrology::MoltenDensityFactor : 0.0;
            constexpr double PlatformFelsicM = 41'500.0; // Christensen & Mooney (1995) Table 3 shield/platform
            constexpr double TectonicRefStrainPerYear = 1.0e-15 * astronomy::JulianYear; // Kohlstedt et al. (1995)
            const double felsicM = planet.crust.felsic.size() == nSize ? planet.crust.felsic[idx] / area : 0.0;
            // Smooth convergent strain weight (C0 continuous across divergence == 0; falls
            // back to Basement::Orogen only when divergence is unavailable in synthetic tests).
            double orogenWeight = 0.0;
            if (hasDivergence) {
                if (planet.lid.divergence[idx] < 0.0f)
                    orogenWeight = std::clamp(-double(planet.lid.divergence[idx]) / TectonicRefStrainPerYear, 0.0, 1.0);
            } else if (hasBasement && planet.crust.basement[idx] == petrology::Basement::Orogen) {
                orogenWeight = 1.0;
            }
            double thrustLoadM = 0.0;
            if (orogenWeight > 0.0 && felsicM > PlatformFelsicM && te > 0.0) {
                const double localLid = planet.lid.solidLid.empty() ? planet.state.lithosphereM : double(planet.lid.solidLid[idx]);
                const double mTemp = planet.mantleTemp.size() == nSize ? double(planet.mantleTemp[idx]) : 0.0;
                const double surfaceK = planet.climate.surfaceKelvin + planet.state.surfaceThermalResponse * mTemp;
                const double lidBaseK = std::min(mantle::PrimordialSolidusK, std::max(surfaceK + 100.0,
                                                 planet.state.mantlePotentialKelvin + mTemp));
                const double craton = cratonShareAt(planet, idx);
                const double radProdWm3 = crustalRadiogenicProductionWm3(radScale, craton);
                // Partition excess crustal thickening into supracrustal brittle thrust sheets
                // in exact proportion to the upper-crustal brittle fraction above the 600 K
                // wet-quartz décollement isotherm (Beaumont 1981; Burov & Diament 1995).
                const double upperCrustCapM = std::min(
                    felsicM, crustalIsothermDepthM(QuartzElasticK, localLid, felsicM, surfaceK, lidBaseK, radProdWm3));
                const double brittleCrustShare = upperCrustCapM / felsicM;
                thrustLoadM = orogenWeight * brittleCrustShare * (felsicM - PlatformFelsicM);
            }
            const double hExt = sedM + lavaM + thrustLoadM;
            externalM[idx] = hExt;
            if (submarine) {
                double seaHead = marineLevelAt(planet, idx);
                if (seaHead == ocean::DryWaterLevel) seaHead = planet.ocean.seaLevel;
                rhs[idx] = (load.airyM + thermal) - kNorm[idx] * hExt - slabStressOverRhoM
                    - (physics::SeawaterDensity / petrology::AsthenosphereDensity) * (seaHead - ReferenceDatum);
            } else {
                const double waterDepth = sphereSurfaceWaterDepth(planet, idx);
                const double waterLoad = (physics::LiquidEquivalentDensity / petrology::AsthenosphereDensity) * waterDepth;
                rhs[idx] = (load.airyM - hExt) - slabStressOverRhoM + thermal - waterLoad;
            }
            const double airyGuess = rhs[idx] / kNorm[idx];
            if (canWarmStart && std::isfinite(planet.topography.elevation[idx])) {
                flexed[idx] = double(planet.topography.elevation[idx]) - ReferenceDatum - hExt;
            } else {
                flexed[idx] = airyGuess;
            }
        }
    };
    if (workers && n >= 2048) workers->parallelFor(n, evalElev, 512);
    else evalElev(0, n);

    flexSphereSystem(grid, ws, flexed, rhs, kNorm, rigidityNorm, brokenEdge, anyBroken, workers);
    auto& height = ws.height;
    height.resize(nSize);
    const auto writeHeight = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            height[size_t(i)] = externalM[size_t(i)] + flexed[size_t(i)];
            planet.topography.elevation[size_t(i)] = float(ReferenceDatum + height[size_t(i)]);
        }
    };
    if (workers && n >= 4096) workers->parallelFor(n, writeHeight, 1024);
    else writeHeight(0, n);

    // Gradients use the same rounded vertex elevations as the surface query.
    // The area's normalisation and tangent projection live in the grid weights.
    planet.topography.curvature.resize(size_t(n));
    planet.topography.macroGrad.resize(size_t(n));
    const auto evalRelief = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double elevation = planet.topography.elevation[i];
            double curvature = 0.0;
            geometry::Vec3 slope{};
            for (int k = 0; k < grid.degree[i]; ++k) {
                const int neighbor = grid.neighbors[i][k];
                curvature += grid.edges[grid.cellEdges[i][k]].weight * (height[neighbor] - height[i]);
                const double relief = double(planet.topography.elevation[neighbor]) - elevation;
                slope = slope + grid.slopeWeights[i][k] * relief;
            }
            planet.topography.curvature[i] = float(curvature / grid.area[i]);
            planet.topography.macroGrad[i] = slope;
        }
    };
    if (workers && n >= 2048) workers->parallelFor(n, evalRelief, 512);
    else evalRelief(0, n);
}

double budgetError(const planet::Planet& planet) {
    double felsic = planet.ledger.interiorFelsic + planet.ledger.liveVolcanicFelsic;
    double basalt = planet.ledger.interiorBasalt + planet.ledger.liveVolcanicBasalt;
    for (size_t i = 0; i < planet.crust.felsic.size(); ++i) {
        felsic += planet.crust.felsic[i] + planet.crust.sediment[i];
        basalt += planet.crust.basalt[i] + (planet.crust.basaltSediment.empty() ? 0.0 : planet.crust.basaltSediment[i]);
        if (!planet.crust.primordialMafic.empty()) basalt += planet.crust.primordialMafic[i];
        if (!planet.crust.magmaticCrust.empty()) {
            felsic += planet.crust.magmaticCrust[i].felsic.volume;
            basalt += planet.crust.magmaticCrust[i].intrusion.volume + planet.crust.magmaticCrust[i].lava.volume;
        }
        if (!planet.crust.alteredCrust.empty()) basalt += planet.crust.alteredCrust[i].residue;
        basalt += slabVolumeAt(planet, i);
    }
    for (const auto& contact : planet.tectonics.underthrust) {
        const auto stock = slabPathInventory(contact.path);
        felsic += stock.felsicSediment;
        basalt += stock.basalt + stock.basaltSediment + stock.residue;
    }
    const double gainedFelsic = planet.ledger.felsicFromBasalt;
    const double expectedFelsic = planet.ledger.initialFelsic + gainedFelsic;
    const double expectedBasalt = planet.ledger.initialBasalt - gainedFelsic * petrology::FelsicDensity / petrology::BasaltDensity;
    const double ef = expectedFelsic > 0.0 ? std::abs(felsic - expectedFelsic) / expectedFelsic
        : (planet.ledger.initialBasalt > 0.0 ? std::abs(felsic) / planet.ledger.initialBasalt : std::abs(felsic));
    const double eb = planet.ledger.initialBasalt > 0.0 ? std::abs(basalt - expectedBasalt) / planet.ledger.initialBasalt : 0.0;
    return std::max(ef, eb);
}

} // namespace derivean::sim
