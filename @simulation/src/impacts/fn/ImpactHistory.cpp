#include "impacts/fn/Impacts.hpp"

#include "chronology/constant/Timeline.hpp"
#include "core/fn/Exact.hpp"
#include "geometry/constant/Sphere.hpp"
#include "grid/fn/IcoGrid.hpp"
#include "mantle/fn/SilicateThermal.hpp"
#include "ocean/fn/Marine.hpp"
#include "tectonics/fn/Tectonics.hpp"
#include "weather/fn/Climate.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::impacts {
namespace {

constexpr size_t MaxPreservedCraters = 96;

geometry::Vec3 velocityAt(const planet::Planet& planet, geometry::Vec3 at) {
    const grid::TriangleSample tri = grid::locateTriangle(*planet.grid, at);
    return planet.lid.velocity[tri.v[0]] * tri.w[0] + planet.lid.velocity[tri.v[1]] * tri.w[1]
         + planet.lid.velocity[tri.v[2]] * tri.w[2];
}

void advanceCrater(const planet::Planet& planet, ImpactCrater& crater, double dt) {
    if (!(dt > 0.0)) return;
    const grid::IcoGrid& grid = *planet.grid;
    const geometry::Vec3 before = crater.unitDir;
    const double distance = dt / geometry::PlanetRadius;
    const geometry::Vec3 midpoint = normalized(before + velocityAt(planet, before) * (0.5 * distance));
    const geometry::Vec3 after = normalized(before + velocityAt(planet, midpoint) * distance);
    crater.unitDir = after;
    crater.impactDirTangent = crater.impactDirTangent - (before + after)
        * (dot(crater.impactDirTangent, after) / (1.0 + dot(before, after)));

    const int cell = grid::locateCell(grid, after);
    const size_t ci = size_t(cell);
    const double melt = planet.crust.magmaShare[ci];
    const double radiusKm = std::max(0.2, crater.radiusM / 1000.0);
    const double depthM = std::max(50.0, crater.depthM);
    // Couple crater erasure to subaerial fluvial runoff (gated by !submerged so abyssal
    // seafloor craters are not eroded by rain, using committed riverDischarge rather than
    // publishSurface-only precipitation for bit-exact seek determinism), tectonic strain
    // rate, subduction recycling, and warm/molten viscous relaxation (W4-C3).
    const bool submerged = ocean::exposedSurfaceAt(planet.ocean, planet.topography.elevation, planet.hydrology.freshwaterLevel, ci) > planet.topography.elevation[ci];
    const double runoffMPerYr = (!submerged && planet.ocean.surfaceWater > 0.0 && planet.hydrology.riverDischarge.size() == size_t(grid.cells))
        ? std::min(5.0, std::max(0.0, double(planet.hydrology.riverDischarge[ci]) / grid.area[ci])) : 0.0;
    const double slope = planet.topography.macroGrad.size() == size_t(grid.cells) ? length(planet.topography.macroGrad[ci]) : 0.0;
    const double erosiveRateMPerYr = 5.0e-6 * runoffMPerYr * (1.0 + 15.0 * slope);
    const double erosion = erosiveRateMPerYr / depthM;
    const double tectonicShear = planet.lid.strainRate.size() == size_t(grid.cells)
        ? 0.25 * std::max(0.0, double(planet.lid.strainRate[ci])) : 0.0;
    const double lidKm = planet.lid.solidLid.size() == size_t(grid.cells) ? double(planet.lid.solidLid[ci]) * 0.001 : 60.0;
    const double thermalRelax = lidKm < 25.0 ? ((25.0 - lidKm) / 25.0) / (45.0 * chronology::Myr) : 0.0;
    const double gardening = 1.0 / (2.5e9 * radiusKm);
    const double viscous = melt * melt / (8.0 * chronology::Myr) + thermalRelax;
    const double erased = tectonics::slabVolumeAt(planet.tectonics, ci) / (grid.area[ci] * 7100.0) / (28.0 * chronology::Myr);
    crater.freshness *= core::exact::exp(-dt * (gardening + erosion + tectonicShear + viscous + erased));
}

} // namespace

bool stepPlanetaryImpacts(planet::Planet& planet, double fromYears, double toYears, core::Workers* workers,
                          std::vector<ImpactShock>* outShocks) {
    if (!planet.grid || toYears <= fromYears) return false;
    const grid::IcoGrid& grid = *planet.grid;
    const double dt = toYears - fromYears;
    for (ImpactCrater& crater : planet.impacts.craters) {
        advanceCrater(planet, crater, dt);
    }
    std::erase_if(planet.impacts.craters, [](const ImpactCrater& crater) { return crater.freshness < 0.06; });

    if (!planet.impacts.impactors) return false;
    const auto& bodies = *planet.impacts.impactors;
    const auto first = std::upper_bound(bodies.begin(), bodies.end(), fromYears,
        [](double time, const PrimordialImpactor& body) { return time < body.arrivalYears; });
    if (first == bodies.end() || first->arrivalYears > toYears) return false;
    bool datumUpdated = false;
    const size_t newStart = planet.impacts.craters.size();
    constexpr double PlanetAreaM2 = 4.0 * std::numbers::pi * geometry::PlanetRadius * geometry::PlanetRadius;
    // Senshu et al. (2002) Eq. 11 / Marchi et al. (2014) shock-heating retention into
    // magma ocean / mantle (~30% of kinetic energy on molten targets; 15% deep mantle
    // share on solid giant impacts where melt sheets & ocean vaporization are separate).
    constexpr double MoltenImpactHeatFraction = 0.30;
    constexpr double SolidGiantMantleHeatFraction = 0.15;
    for (auto it = first; it != bodies.end() && it->arrivalYears <= toYears; ++it) {
        const auto& body = *it;
        const size_t cell = size_t(grid::locateCell(grid, body.direction));
        const double melt = planet.crust.magmaShare[cell];
        if (!datumUpdated) {
            weather::updateAtmosphericDatum(planet, workers);
            datumUpdated = true;
        }
        const auto environment = impactEnvironment(planet, cell);
        const auto sc = computeImpactScaling(body.diameterM, body.velocityKmS, body.angleDeg, body.kind, environment);
        if (sc.airburst) continue;

        // Inject conserved shock-heating enthalpy into mantle/magma ocean even when the
        // target surface is fully molten (Marchi et al. 2014, Nature 511, 578-582).
        const double strikeEnergyJ = 0.5 * sc.impactorMassKg * sc.surfaceVelocityMs * sc.surfaceVelocityMs;
        if (strikeEnergyJ > 0.0 && (melt >= 1.0 || strikeEnergyJ >= 1.0e22)) {
            const double heatShare = (melt >= 1.0) ? MoltenImpactHeatFraction : SolidGiantMantleHeatFraction;
            const double dEnthalpyJm2 = (heatShare * strikeEnergyJ) / PlanetAreaM2;
            const double beforeH = mantle::mantleEnthalpyJm2(planet.state.mantlePotentialKelvin);
            planet.state.mantlePotentialKelvin = mantle::mantlePotentialFromEnthalpy(beforeH + dEnthalpyJm2);
        }
        if (outShocks && (sc.finalDiameterM >= 20'000.0 || sc.energyJoules >= 1.0e20)) {
            outShocks->push_back(ImpactShock{
                .ageYears = body.arrivalYears,
                .unitDir = body.direction,
                .kineticEnergyJ = sc.energyJoules,
                .ejectaMassKg = sc.impactorMassKg + sc.ejectaDustKg,
                .craterDiameterKm = sc.finalDiameterM * 0.001,
            });
        }
        if (melt >= 1.0 || sc.finalDiameterM < 2000.0) continue;
        if (melt > 0.78 && sc.finalDiameterM < 60'000.0) continue;
        planet.impacts.craters.push_back(ImpactCrater{
            .id = body.id,
            .unitDir = body.direction,
            .impactDirTangent = body.downrange,
            .kind = body.kind,
            .formedAtYears = body.arrivalYears,
            .impactAngleDeg = body.angleDeg,
            .ellipticity = sc.ellipticity,
            .radiusM = 0.5 * sc.finalDiameterM,
            .depthM = sc.depthM,
            .rimHeightM = sc.rimHeightM,
            .centralPeakM = sc.centralPeakM,
            .peakRingM = sc.peakRingM,
            .ejectaRadiusM = sc.ejectaRadiusM,
            .meltThicknessM = sc.meltThicknessM,
            .survivingMassKg = sc.survivingMassKg,
            .cosReach = core::exact::cos(std::min(std::numbers::pi, sc.ejectaRadiusM / geometry::PlanetRadius)),
            .energyJoules = sc.energyJoules,
        });
    }

    // Excavate freshly arrived craters at arrival freshness (1.0), then advance them over
    // the exact remaining interval (toYears - formedAtYears) so crater freshness and drift
    // are strictly invariant to geological step batching.
    const bool excavated = applyCratersToPlanet(planet);
    for (size_t i = newStart; i < planet.impacts.craters.size(); ++i) {
        const double elapsed = toYears - planet.impacts.craters[i].formedAtYears;
        if (elapsed > 0.0) advanceCrater(planet, planet.impacts.craters[i], elapsed);
    }
    std::erase_if(planet.impacts.craters, [](const ImpactCrater& crater) { return crater.freshness < 0.06; });
    if (planet.impacts.craters.size() > MaxPreservedCraters) {
        std::sort(planet.impacts.craters.begin(), planet.impacts.craters.end(), [](const auto& a, const auto& b) {
            const double scoreA = a.radiusM * a.freshness;
            const double scoreB = b.radiusM * b.freshness;
            return scoreA != scoreB ? scoreA > scoreB : a.id < b.id;
        });
        planet.impacts.craters.resize(MaxPreservedCraters);
    }
    return excavated;
}

} // namespace derivean::impacts
