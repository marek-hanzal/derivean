// Isostatic elevation, lithospheric flexure CG and slope projection share one owner (271 lines).
#include "sphere/fn/SphereSurface.hpp"
#include "core/service/Workers.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/IcoGrid.hpp"
#include "sphere/fn/LidBlock.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereCrustWater.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SphereMarine.hpp"
#include "sphere/fn/SphereTectonics.hpp"

#include <algorithm>
#include <cmath>
#include <span>

namespace derivean::sim {
namespace {

constexpr double ReferenceDatum = -5800.0;    // m baseline reference depth

double removeRockStock(double& stock, double volume) {
    const double before = stock;
    const double wanted = std::min(stock, volume);
    stock -= wanted;
    // Return the stock actually debited and never round a cut above the request.
    if (before - stock > wanted) stock = std::nextafter(stock, before);
    return before - stock;
}

// Constant-thickness elastic plate on a fluid foundation, D ∇⁴w + ρgw = load.
// The area-weighted finite-volume Laplacian is symmetric on the closed sphere.
// See Banks et al. (1977), Eqs. 6–9, and Watts (2001), credits/planet.md.
void flexSphereLoad(const IcoGrid& grid, std::vector<double>& displacement, double elasticM, Workers* workers) {
    if (elasticM <= 0.0) return;
    constexpr double YoungModulus = 70.0e9; // Pa
    constexpr double Poisson = 0.25;
    const double rigidity = YoungModulus * elasticM * elasticM * elasticM / (12.0 * (1.0 - Poisson * Poisson));
    const double response = rigidity / (MantleDensity * 9.81);
    const int n = grid.cells;
    struct FlexWorkspace {
        int cachedLevel{-1};
        std::vector<std::array<double, 6>> weights;
        std::vector<double> invArea;
        std::vector<double> rhs, scratch, applied, residual, direction, partial;
    };
    static thread_local FlexWorkspace tlsWs;
    FlexWorkspace& ws = tlsWs;
    if (ws.cachedLevel != grid.level || ws.weights.size() != size_t(n)) {
        ws.cachedLevel = grid.level;
        ws.weights.resize(size_t(n));
        ws.invArea.resize(size_t(n));
        for (int i = 0; i < n; ++i) {
            ws.invArea[size_t(i)] = 1.0 / grid.area[size_t(i)];
            ws.weights[size_t(i)].fill(0.0);
            for (int k = 0; k < grid.degree[size_t(i)]; ++k)
                ws.weights[size_t(i)][k] = grid.edges[size_t(grid.cellEdges[size_t(i)][k])].weight;
        }
    }
    ws.rhs.assign(displacement.begin(), displacement.end());
    ws.scratch.resize(size_t(n));
    ws.applied.resize(size_t(n));
    ws.residual.resize(size_t(n));
    ws.direction.resize(size_t(n));
    const size_t blocks = size_t(lidBlockCount(n));
    ws.partial.resize(blocks);

    Workers* flexWorkers = n >= 8192 ? workers : nullptr;
    const auto reduceSum = [&] {
        double sum = 0.0;
        for (double v : ws.partial) sum += v;
        return sum;
    };
    const auto applyAndDot = [&](std::span<const double> in, bool computeDot) {
        forLidBlocks(n, flexWorkers, [&](int, int first, int last) {
            for (int i = first; i < last; ++i) {
                double sum = 0.0;
                const uint8_t deg = grid.degree[size_t(i)];
                const auto& nbrs = grid.neighbors[size_t(i)];
                const auto& w = ws.weights[size_t(i)];
                const double ci = in[size_t(i)];
                for (int k = 0; k < deg; ++k) sum += w[k] * (in[size_t(nbrs[k])] - ci);
                ws.scratch[size_t(i)] = sum * ws.invArea[size_t(i)];
            }
        });
        forLidBlocks(n, flexWorkers, [&](int block, int first, int last) {
            double dotSum = 0.0;
            for (int i = first; i < last; ++i) {
                double sum = 0.0;
                const uint8_t deg = grid.degree[size_t(i)];
                const auto& nbrs = grid.neighbors[size_t(i)];
                const auto& w = ws.weights[size_t(i)];
                const double si = ws.scratch[size_t(i)];
                for (int k = 0; k < deg; ++k) sum += w[k] * (ws.scratch[size_t(nbrs[k])] - si);
                const double val = in[size_t(i)] + response * (sum * ws.invArea[size_t(i)]);
                ws.applied[size_t(i)] = val;
                if (computeDot) dotSum += grid.area[size_t(i)] * in[size_t(i)] * val;
            }
            if (computeDot) ws.partial[size_t(block)] = dotSum;
        });
        return computeDot ? reduceSum() : 0.0;
    };

    applyAndDot(displacement, false);
    forLidBlocks(n, flexWorkers, [&](int block, int first, int last) {
        double sum = 0.0;
        for (int i = first; i < last; ++i) {
            const double r = ws.rhs[size_t(i)] - ws.applied[size_t(i)];
            ws.direction[size_t(i)] = ws.residual[size_t(i)] = r;
            sum += grid.area[size_t(i)] * r * r;
        }
        ws.partial[size_t(block)] = sum;
    });
    double error = reduceSum();
    // A spatially uniform load passes through unchanged. Its large constant
    // term must not hide residual bending around a smaller local load.
    const double target = error * 1.0e-10;
    for (int iteration = 0; iteration < 24 && error > target; ++iteration) {
        const double denom = applyAndDot(ws.direction, true);
        if (!(denom > 0.0)) break;
        const double step = error / denom;
        forLidBlocks(n, flexWorkers, [&](int block, int first, int last) {
            double sum = 0.0;
            for (int i = first; i < last; ++i) {
                displacement[size_t(i)] += step * ws.direction[size_t(i)];
                const double r = ws.residual[size_t(i)] - step * ws.applied[size_t(i)];
                ws.residual[size_t(i)] = r;
                sum += grid.area[size_t(i)] * r * r;
            }
            ws.partial[size_t(block)] = sum;
        });
        const double next = reduceSum();
        const double ratio = next / error;
        forLidBlocks(n, flexWorkers, [&](int, int first, int last) {
            for (int i = first; i < last; ++i)
                ws.direction[size_t(i)] = ws.residual[size_t(i)] + ratio * ws.direction[size_t(i)];
        });
        error = next;
    }
}

} // namespace

double sedimentVolume(double felsic, double basalt) {
    return (felsic * FelsicDensity + basalt * BasaltDensity) / SedimentDensity;
}

double sedimentVolume(const SpherePlanet& planet, size_t cell) {
    return sedimentVolume(planet.sediment[cell], planet.basaltSediment.empty() ? 0.0 : planet.basaltSediment[cell]);
}

double residueVolume(double basaltEquivalentM3) {
    return basaltEquivalentM3 * BasaltDensity / ResidualDensity;
}

SurfaceCut cutSphereCover(SpherePlanet& planet, size_t cell, double volume) {
    const double cover = sedimentVolume(planet, cell);
    if (cover <= 0.0 || volume <= 0.0) return {};
    const double removed = std::min(cover, volume);
    const double fraction = removed / cover;
    const double felsic = removeRockStock(planet.sediment[cell], planet.sediment[cell] * fraction);
    const double basalt = planet.basaltSediment.empty() ? 0.0
        : removeRockStock(planet.basaltSediment[cell], planet.basaltSediment[cell] * fraction);
    return {felsic, basalt, 0.0, sedimentVolume(felsic, basalt)};
}

SurfaceCut cutSphereBedrock(SpherePlanet& planet, size_t cell, double volume) {
    if (volume <= 0.0) return {};
    const double priorBasalt = planet.basalt[cell];
    const double felsic = removeRockStock(planet.felsic[cell], volume);
    const double basalt = removeRockStock(planet.basalt[cell], volume - felsic);
    SurfaceCut cut{felsic, basalt, 0.0, felsic + basalt};
    if (!planet.alteredCrust.empty()) {
        auto& altered = planet.alteredCrust[cell];
        const double remaining = std::max(0.0, volume - cut.volume);
        const double basaltEquivalent = removeRockStock(altered.residue, remaining * ResidualDensity / BasaltDensity);
        cut.basalt += basaltEquivalent;
        cut.volume += residueVolume(basaltEquivalent);
        if (basalt > 0.0)
            cut.water = cutCrustWater(altered, planet.grid->area[cell], priorBasalt, basalt, CrustSide::Surface);
    }
    return cut;
}

SurfaceCut cutSphereSurface(SpherePlanet& planet, size_t cell, double volume) {
    const double coverVolume = sedimentVolume(planet, cell);
    const auto cover = cutSphereCover(planet, cell, volume);
    const auto rock = cutSphereBedrock(planet, cell, volume - coverVolume);
    return {cover.felsic + rock.felsic, cover.basalt + rock.basalt, rock.water, cover.volume + rock.volume};
}

void updateSphereElevation(SpherePlanet& planet, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const int32_t n = grid.cells;

    std::vector<double> height(n), displacement(n);
    const auto evalElev = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double invA = 1.0 / grid.area[i];
            const auto load = sphereColumnLoadAt(planet, size_t(i));
            planet.crust[i] = float(load.crustM);
            const double slabLoad = 420.0 * (slabVolumeAt(planet, i) * invA) / MantleDensity;
            const double thermal = LithosphereExpansion * MantleAnomalyLayerM * double(planet.mantleTemp[i]);
            const double solid = 1.0 - planet.magmaShare[i];
            height[i] = solid * load.crustM;
            // The Airy surface already includes the thickness of the load.
            // Subtract it to obtain the plate displacement under local compensation.
            // Water contributes hydro-isostatic pressure only (Bills et al. 2007, credits/planet.md).
            const double waterLoad = (LiquidEquivalentDensity / MantleDensity)
                * sphereSurfaceWaterDepth(planet, size_t(i));
            displacement[i] = solid * (load.airyM - load.crustM - slabLoad + thermal) - waterLoad;
        }
    };
    if (workers && n >= 4096) workers->parallelFor(n, evalElev, 4096);
    else evalElev(0, n);
    flexSphereLoad(grid, displacement, std::min(22'000.0, 0.26 * planet.state.lithosphereM), workers);
    for (int i = 0; i < n; ++i) height[i] += displacement[i];
    for (int i = 0; i < n; ++i) planet.elevation[i] = float(ReferenceDatum + height[i]);

    // Gradients use the same rounded vertex elevations as the surface query.
    // The area's normalisation and tangent projection live in the grid weights.
    planet.curvature.resize(size_t(n));
    planet.macroGrad.resize(size_t(n));
    const auto evalRelief = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double elevation = planet.elevation[i];
            double curvature = 0.0;
            Vec3 slope{};
            for (int k = 0; k < grid.degree[i]; ++k) {
                const int neighbor = grid.neighbors[i][k];
                curvature += grid.edges[grid.cellEdges[i][k]].weight * (height[neighbor] - height[i]);
                const double relief = double(planet.elevation[neighbor]) - elevation;
                slope = slope + grid.slopeWeights[i][k] * relief;
            }
            planet.curvature[i] = float(curvature / grid.area[i]);
            planet.macroGrad[i] = slope;
        }
    };
    if (workers && n >= 4096) workers->parallelFor(n, evalRelief, 4096);
    else evalRelief(0, n);
}

double budgetError(const SpherePlanet& planet) {
    double felsic = planet.ledger.interiorFelsic;
    double basalt = planet.ledger.interiorBasalt;
    for (size_t i = 0; i < planet.felsic.size(); ++i) {
        felsic += planet.felsic[i] + planet.sediment[i];
        basalt += planet.basalt[i] + (planet.basaltSediment.empty() ? 0.0 : planet.basaltSediment[i]);
        if (!planet.primordialMafic.empty()) basalt += planet.primordialMafic[i];
        if (!planet.magmaticCrust.empty()) {
            felsic += planet.magmaticCrust[i].felsic.volume;
            basalt += planet.magmaticCrust[i].intrusion.volume + planet.magmaticCrust[i].lava.volume;
        }
        if (!planet.alteredCrust.empty()) basalt += planet.alteredCrust[i].residue;
        basalt += slabVolumeAt(planet, i);
    }
    for (const auto& contact : planet.tectonics.underthrust) {
        const auto stock = slabPathInventory(contact.path);
        felsic += stock.felsicSediment;
        basalt += stock.basalt + stock.basaltSediment + stock.residue;
    }
    const double gainedFelsic = planet.ledger.felsicFromBasalt;
    const double expectedFelsic = planet.ledger.initialFelsic + gainedFelsic;
    const double expectedBasalt = planet.ledger.initialBasalt - gainedFelsic * FelsicDensity / BasaltDensity;
    const double ef = expectedFelsic > 0.0 ? std::abs(felsic - expectedFelsic) / expectedFelsic
        : (planet.ledger.initialBasalt > 0.0 ? std::abs(felsic) / planet.ledger.initialBasalt : std::abs(felsic));
    const double eb = planet.ledger.initialBasalt > 0.0 ? std::abs(basalt - expectedBasalt) / planet.ledger.initialBasalt : 0.0;
    return std::max(ef, eb);
}

} // namespace derivean::sim
