// Viscoplastic sheet rheology, Picard viscosity update and face-flux projection
// share one mechanical step (265 lines).
#include "sphere/fn/SphereRheology.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "hydrology/constant/Water.hpp"
#include "planet/constant/Scale.hpp"
#include "sphere/constant/Crust.hpp"
#include "sphere/fn/LidMomentum.hpp"
#include "sphere/fn/LidStrength.hpp"
#include "sphere/fn/MagmaComposition.hpp"
#include "sphere/fn/PlanetHeat.hpp"
#include "sphere/fn/SphereColumnLoad.hpp"
#include "sphere/fn/SphereLid.hpp"
#include "sphere/fn/SphereMantle.hpp"
#include "sphere/fn/SphereSubduction.hpp"
#include "sphere/type/SpherePlanet.hpp"

#include <algorithm>
#include <limits>

namespace derivean::sim {
namespace {

LidColumnStress columnStressAt(const SpherePlanet& planet, int cell, double years) {
    const double potential = sphereColumnLoadAt(planet, size_t(cell)).potential * JulianYear / BasalDrag;
    // Under in-plane compression the lid and crust thicknesses grow
    // together. G is quadratic in thickness. The positive derivative
    // enters the implicit term as a restoring pressure.
    const double mobile = 1.0 - planet.magmaShare[cell];
    return {potential, years * mobile * std::max(0.0, 2.0 * potential)};
}

Vec3 parallelTransport(Vec3 v, Vec3 from, Vec3 to) {
    return v - (from + to) * (dot(v, to) / (1.0 + dot(from, to)));
}

} // namespace

LidFlow solveSphereRheology(SpherePlanet& planet, double dtYears, LidHeat lidHeat, Workers* workers) {
    const IcoGrid& grid = *planet.grid;
    const int n = grid.cells;
    auto cells = [&](auto&& fn) {
        if (workers && n >= 4096) workers->parallelFor(n, fn, 2048);
        else fn(0, n);
    };

    std::vector<double> surfaceKelvin(n);
    std::vector<LidStrain> rates(n);
    std::vector<Vec3> basalTarget(n);
    std::vector<LidColumnStress> columnStress(n);
    const bool hasUnderthrust = !planet.tectonics.underthrust.empty();
    const bool hasDeepPull = !planet.tectonics.slabPullMass.empty();
    std::vector<Vec3> slabPull(hasDeepPull || hasUnderthrust ? n : 0);
    LidFlow flow;
    if (hasUnderthrust) flow.openedCells.resize(n);
    const double wetness = planet.ledger.waterInventory > 0.0
        ? std::clamp(planet.surfaceWater / (0.40 * planet.ledger.waterInventory), 0.0, 1.0) : 0.0;
    // Effective wet plate-boundary friction (~0.015, pore-fluid weakened megathrusts
    // and hydrated oceanic faults; Gao & Wang 2014; Tackley 2000; Coltice et al. 2019)
    // vs dry stagnant-lid friction (~0.10; Moresi & Solomatov 1998).
    const double friction = std::lerp(0.10, 0.015, wetness);
    const double seconds = dtYears * JulianYear;
    double lidEnergy = 0.0;
    if (lidHeat.meanEnergy != 0.0 && lidHeat.boundaryM > 0.0) {
        // Distribute the bulk conductive energy over the original columns,
        // before the Stefan front changes them. Heat pipes already paid their
        // own local melt and crystallization budgets.
        double conductance = 0.0, area = 0.0;
        for (int i = 0; i < n; ++i) {
            conductance += grid.area[i] / (lidHeat.boundaryM + lithosphereDepthAt(planet, size_t(i)));
            area += grid.area[i];
        }
        lidEnergy = lidHeat.meanEnergy * area / conductance;
    }
    cells([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const MantleSample mantle = sampleMantleAt(planet.mantle, grid.centre[i], (*planet.mantleCellSamples)[i]);
            const double localSurface = planet.surfaceKelvin + planet.state.surfaceThermalResponse * mantle.temp;
            surfaceKelvin[i] = localSurface;
            const double melt = primordialMeltFraction(localSurface);
            const double priorThickness = lithosphereDepthAt(planet, size_t(i));
            const double energy = lidEnergy != 0.0
                ? lidEnergy / (lidHeat.boundaryM + priorThickness) : 0.0;
            stepSphereLid(planet, size_t(i), localSurface, energy, seconds);
            planet.mantleTemp[i] = float(mantle.temp);
            planet.magmaShare[i] = float(melt);
            if (melt > 0.35) planet.meltTime[i] = float(planet.time);

            const double thickness = lithosphereDepthAt(planet, size_t(i));
            basalTarget[i] = mantle.velocity;

            if (!slabPull.empty()) {
                // Crossing an open phase breaks the mechanical connection.
                // A new Stefan lid cannot pick up the descending slab.
                if (priorThickness <= 0.0 || thickness <= 0.0) {
                    if (hasDeepPull) planet.tectonics.slabPullMass[i] = {};
                    if (hasUnderthrust) flow.openedCells[i] = 1;
                }
            }
            // There is no crustal velocity in an open magma column.
            // Its mantle flow only starts driving rock once a lid forms.
            if (thickness <= 0.0) {
                planet.velocity[i] = {};
                planet.divergence[i] = planet.shearRate[i] = planet.strainRate[i] = 0.0f;
                planet.viscosity[i] = 0.0f;
            } else {
                columnStress[i] = columnStressAt(planet, i, dtYears);
                // A freshly frozen column starts its first solve at a finite
                // strain guess. A continuing sheet keeps its solved rates.
                rates[i].strain = priorThickness > 0.0 ? planet.strainRate[i] : 1.0e-15 * JulianYear;
            }
        }
    });
    const auto cellCraton = [&](int i) {
        // Mature dehydrated cratonic shields (>15 km felsic, reaching full strength by 32 km;
        // Jordan 1978; Lenardic et al. 2003) carry high basal drag and rigid strength, while
        // thin juvenile island arcs (<15 km) stay deformable so collision thickens them into
        // 30-40 km continents without locking plate tectonics.
        return std::clamp((planet.felsic[i] / grid.area[i] - 15'000.0) / 17'000.0, 0.0, 1.0);
    };
    // Low-viscosity oceanic asthenosphere (~4.5e19 Pa s, dragScale = 0.45) vs deep
    // cratonic keels projecting into stiffer sub-asthenospheric mantle (~3.3x higher drag;
    // Forsyth & Uyeda 1975; Conrad & Lithgow-Bertelloni 2006; Pollitz 2019).
    std::vector<double> basalDragScale(n, 1.0);
    cells([&](int begin, int end) {
        for (int i = begin; i < end; ++i)
            basalDragScale[i] = std::lerp(0.45, 1.50, cellCraton(i));
    });
    if (!slabPull.empty()) cells([&](int begin, int end) {
        // Upper-mantle Stokes viscous resistance on a sinking slab enters implicitly
        // as F_slab(u) = F_pull - (|F_pull| / v_term) * (u - u_mantle), bounding trench
        // velocity smoothly below the terminal sinking speed (~16 cm/yr; Forsyth & Uyeda
        // 1975; Schellart 2004; Zahirovic et al. 2015) without explicit step-to-step lag.
        constexpr double TerminalSlabSpeedMPerYear = 0.16;
        constexpr double MaxNetSlabPullNPerM = 8.0e12;
        for (int i = begin; i < end; ++i) {
            Vec3 pull = slabPullForceAt(planet, size_t(i), flow.openedCells);
            const double mag = length(pull);
            if (mag > 0.0) {
                const double localPullCap = MaxNetSlabPullNPerM * std::sqrt(grid.area[i]);
                if (mag > localPullCap) pull = pull * (localPullCap / mag);
                const double cappedMag = std::min(mag, localPullCap);
                basalDragScale[i] += (cappedMag * JulianYear)
                    / (grid.area[i] * BasalDrag * TerminalSlabSpeedMPerYear);
            }
            slabPull[i] = pull;
        }
    });

    flow.flux.resize(grid.edges.size());
    double lidIntegral = 0.0, area = 0.0;
    for (int i = 0; i < n; ++i) {
        lidIntegral += lithosphereDepthAt(planet, size_t(i)) * grid.area[i];
        area += grid.area[i];
    }
    planet.state.lithosphereM = lidIntegral / area;
    if (lidIntegral <= 0.0) return flow;

    auto& geometry = planet.tectonics.lidGeometry;
    if (!geometry) geometry = prepareLidMomentumGeometry(grid, workers);
    std::vector<double> lengthSquared(n), updated(n);
    std::vector<Vec3> bestVelocity;
    std::vector<LidStrain> bestRates;
    std::vector<double> bestLengths;
    double bestError = std::numeric_limits<double>::infinity();
    // Damped Picard updates keep the membrane solves symmetric and prevent
    // oscillation near the frictional yield plateau (Rudi et al. 2020).
    // Grain/fault damage weakens both creep viscosity and frictional resistance
    // (Bercovici & Ricard 2014), localizing strain into narrow plate boundaries.
    constexpr int SolveBudget = 4;
    for (int pass = 0; pass <= SolveBudget; ++pass) {
        cells([&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                const double thickness = lithosphereDepthAt(planet, size_t(i));
                const auto strength = conductiveLidStrength(surfaceKelvin[i], thickness, friction,
                                                            rates[i].strain / JulianYear, cellCraton(i),
                                                            double(planet.tectonics.damage[i]));
                updated[i] = thickness * strength.viscosityPaS / BasalDrag;
            }
        });
        if (pass > 0) {
            // Check forces with the constitutive response to the current
            // velocity. A small residual of the previous linear solve alone
            // does not establish balance near the frictional plateau.
            const double error = lidMomentumForceError(grid, updated, basalTarget, planet.velocity, workers,
                                                       columnStress, slabPull, *geometry, basalDragScale);
            if (error <= 1.0) {
                lengthSquared.swap(updated);
                break;
            }
            if (pass == 1 || error < bestError) {
                bestError = error;
                bestVelocity = planet.velocity;
                bestRates = rates;
                bestLengths = updated;
            }
            if (pass == SolveBudget) {
                // Use the closest iterate within the regional step budget.
                // The accepted viscosity and strain must describe that iterate.
                planet.velocity.swap(bestVelocity);
                rates.swap(bestRates);
                lengthSquared.swap(bestLengths);
                break;
            }
            // Log-space damping between previous and evaluated effective viscosity
            // stabilizes shear-band localization without sacrificing symmetry.
            cells([&](int begin, int end) {
                for (int i = begin; i < end; ++i) {
                    if (lengthSquared[i] > 0.0 && updated[i] > 0.0)
                        updated[i] = std::sqrt(lengthSquared[i] * updated[i]);
                }
            });
        }
        lengthSquared.swap(updated);
        solveLidMomentum(grid, lengthSquared, basalTarget, planet.velocity, workers, rates,
                         columnStress, slabPull, geometry.get(), basalDragScale);
    }

    cells([&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double thickness = lithosphereDepthAt(planet, size_t(i));
            if (thickness <= 0.0) continue;
            const auto [strain, shear] = rates[i];
            planet.strainRate[i] = float(strain);
            planet.shearRate[i] = float(shear);
            planet.viscosity[i] = float(lengthSquared[i] * BasalDrag / (thickness * LithosphereViscosity));
            const auto strength = conductiveLidStrength(surfaceKelvin[i], thickness, friction,
                                                        strain / JulianYear, cellCraton(i),
                                                        double(planet.tectonics.damage[i]));
            const double damageRate = strength.plasticStrainPerSecond * JulianYear * (1.0 - planet.magmaShare[i]) / 0.12;
            const double recoveryRate = lidDamageRecoveryPerYear(surfaceKelvin[i]);
            const double rate = damageRate + recoveryRate;
            const double equilibrium = damageRate / rate;
            const double old = planet.tectonics.damage[i];
            planet.tectonics.damage[i] = float(equilibrium + (old - equilibrium) * exact::exp(-rate * dtYears));
        }
    });

    const auto projectFlux = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const IcoEdge& edge = grid.edges[e];
            if (lithosphereDepthAt(planet, size_t(edge.left)) <= 0.0 ||
                lithosphereDepthAt(planet, size_t(edge.right)) <= 0.0) continue;
            const Vec3 mid = normalized(grid.centre[edge.left] + grid.centre[edge.right]);
            const Vec3 left = parallelTransport(planet.velocity[edge.left], grid.centre[edge.left], mid);
            const Vec3 right = parallelTransport(planet.velocity[edge.right], grid.centre[edge.right], mid);
            const double areaFlux = 0.5 * dot(left + right, edge.normal) * edge.length;
            const double solid = 1.0 - std::max(planet.magmaShare[edge.left], planet.magmaShare[edge.right]);
            flow.flux[e] = areaFlux * solid;
        }
    };
    const int edges = int(grid.edges.size());
    if (workers && edges >= 4096) workers->parallelFor(edges, projectFlux, 2048);
    else projectFlux(0, edges);
    if (dtYears > 0.0) {
        flow.compression.resize(grid.edges.size());
        lidContactCompression(grid, lengthSquared, planet.velocity, flow.compression, *geometry, workers);
    }
    return flow;
}

} // namespace derivean::sim
