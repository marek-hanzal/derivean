#include "isostasy/fn/SurfaceElevation.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Approx.hpp"
#include "core/service/Workers.hpp"
#include "grid/type/IcoGrid.hpp"
#include "isostasy/fn/ElasticThickness.hpp"
#include "isostasy/fn/FlexuralSolver.hpp"
#include "isostasy/fn/SurfaceCut.hpp"
#include "mantle/fn/Mantle.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/constant/Crust.hpp"
#include "petrology/constant/Silicate.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/SlabPath.hpp"
#include "tectonics/fn/Tectonics.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <span>

namespace derivean::isostasy {
namespace {

bool gatherSlabLoads(const planet::Planet& planet, FlexWorkspace& ws) {
    const grid::IcoGrid& grid = *planet.grid;
    const int32_t n = grid.cells;
    ws.slabMassKg.assign(size_t(n), 0.0);
    ws.brokenEdge.assign(grid.edges.size(), 0);
    bool anyBroken = false;
    const auto activeBreakKgFor = [&](int donor) {
        const double lid = planet.lid.solidLid.empty() ? planet.state.lithosphereM : double(planet.lid.solidLid[size_t(donor)]);
        return tectonics::activeSlabPullThresholdKgPerM(effectiveElasticThicknessM(planet, size_t(donor), false), lid);
    };
    for (const auto& contact : planet.tectonics.underthrust) {
        if (contact.donor < 0 || contact.donor >= n || contact.edge < 0 || size_t(contact.edge) >= grid.edges.size()) continue;
        ws.slabMassKg[size_t(contact.donor)] += contact.path.signedAttachedKg;
        if (contact.path.signedAttachedKg > activeBreakKgFor(contact.donor) * grid.edges[size_t(contact.edge)].length) {
            ws.brokenEdge[size_t(contact.edge)] = 1;
            anyBroken = true;
        }
    }
    if (planet.tectonics.slabPullMass.size() == size_t(n)) {
        for (int i = 0; i < n; ++i) {
            const uint8_t deg = grid.degree[size_t(i)];
            double cellBreakKgPerM = -1.0;
            for (uint8_t k = 0; k < deg; ++k) {
                const double m = planet.tectonics.slabPullMass[size_t(i)][k];
                if (m == 0.0) continue;
                ws.slabMassKg[size_t(i)] += m;
                if (m > 0.0) {
                    const int e = grid.cellEdges[size_t(i)][k];
                    if (cellBreakKgPerM < 0.0) cellBreakKgPerM = activeBreakKgFor(i);
                    if (m > cellBreakKgPerM * grid.edges[size_t(e)].length) {
                        ws.brokenEdge[size_t(e)] = 1;
                        anyBroken = true;
                    }
                }
            }
        }
    }
    return anyBroken;
}

} // namespace

void updateElevation(planet::Planet& planet, core::Workers* workers) {
    const grid::IcoGrid& grid = *planet.grid;
    const int32_t n = grid.cells;
    const size_t nSize = size_t(n);
    FlexWorkspace& ws = flexWorkspace();

    // Gather signed attached slab mass excess per donor cell and mark active megathrust
    // edges for broken-plate free-edge flexure (Zhong & Gurnis 1994; Watts 2001).
    const bool anyBroken = gatherSlabLoads(planet, ws);
    const bool hasOcean = planet.ocean.surfaceWater > 0.0 && planet.ocean.seaLevel != ocean::DryWaterLevel && planet.ocean.oceanWet.size() == nSize;
    const bool hasMagma = planet.crust.magmaticCrust.size() == nSize;
    const bool canWarmStart = planet.topography.elevation.size() == nSize;
    const double radScale = mantle::radiogenicHeatAt(planet.time);
    const bool hasBasement = planet.crust.basement.size() == nSize;
    const bool hasDivergence = planet.lid.divergence.size() == nSize;

    ws.externalM.resize(nSize);
    ws.kNorm.resize(nSize);
    ws.rigidityNorm.resize(nSize);
    ws.rhs.resize(nSize);
    ws.flexed.resize(nSize);

    // Exact wavelength-dependent spherical-shell Stokes surface dynamic topography (-tau_rr(1)/(rho_asth*g);
    // Hager & Richards 1989; Forte & Peltier 1987; Kramer et al. 2021). Skip when synthetic fixtures zero mantleTemp.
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
            const auto load = tectonics::columnLoadAt(planet, idx);
            planet.crust.crust[idx] = float(load.crustM);

            const double te = effectiveElasticThicknessAt(planet, idx, true, radScale);
            const double dFlex = FlexRigidityPerTe3 * te * te * te;
            ws.rigidityNorm[idx] = dFlex / (petrology::AsthenosphereDensity * physics::Gravity);

            // Exact 1-shot submarine restoring buoyancy (Watts 2001, Eq. 3.16).
            const bool submarine = hasOcean && planet.ocean.oceanWet[idx] != 0;
            const double restoringDensity = petrology::AsthenosphereDensity - (submarine ? physics::SeawaterDensity : 0.0);
            ws.kNorm[idx] = restoringDensity / petrology::AsthenosphereDensity;

            // Physical trench drawdown from attached slab mass excess normalized over pi * alpha
            // (Zhong & Gurnis 1994; Billen & Gurnis 2001). Falls back to eclogite contrast if needed.
            double attachedExcessKg = ws.slabMassKg[idx];
            if (attachedExcessKg <= 0.0 && planet.tectonics.underthrust.empty() && planet.tectonics.slabPullMass.empty()) {
                const double slabVol = tectonics::slabVolumeAt(planet, idx);
                if (slabVol > 0.0)
                    attachedExcessKg = slabVol * (petrology::BasaltDensity / petrology::ResidualDensity) * (petrology::ResidualDensity - petrology::MantleDensity);
            }
            double slabStressOverRhoM = 0.0;
            if (attachedExcessKg > 0.0) {
                const double alphaM = dFlex > 0.0 ? std::sqrt(std::sqrt(4.0 * dFlex / (restoringDensity * physics::Gravity))) : 0.0;
                const double slabFootprint = std::max(area, std::sqrt(area) * std::numbers::pi * alphaM);
                constexpr double MaxTrenchDrawdownM = 6'500.0;
                const double rawSlabNorm = (tectonics::SlabStressGuideEfficiency * attachedExcessKg / slabFootprint) / petrology::AsthenosphereDensity;
                const double maxSlabNorm = MaxTrenchDrawdownM * ws.kNorm[idx];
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
                    if (poleWeight > 0.0) thermal = std::lerp(thermal, north ? northDynTopo : southDynTopo, poleWeight);
                }
            }

            // Separate external surface loads resting atop the elastic plate (Christensen & Mooney 1995;
            // Beaumont 1981; Burov & Diament 1995; Watts 2001) from subsurface Moho loads.
            const double sedM = sedimentVolume(planet, idx) / area;
            const double lavaM = hasMagma ? (planet.crust.magmaticCrust[idx].lava.volume / area) / petrology::MoltenDensityFactor : 0.0;
            constexpr double PlatformFelsicM = 41'500.0; // Christensen & Mooney (1995) Table 3 shield/platform
            constexpr double TectonicRefStrainPerYear = 1.0e-15 * astronomy::JulianYear; // Kohlstedt et al. (1995)
            const double felsicM = planet.crust.felsic.size() == nSize ? planet.crust.felsic[idx] / area : 0.0;
            double orogenWeight = 0.0;
            if (hasDivergence) {
                if (planet.lid.divergence[idx] < 0.0f)
                    orogenWeight = std::clamp(-double(planet.lid.divergence[idx]) / TectonicRefStrainPerYear, 0.0, 1.0);
            } else if (hasBasement && planet.crust.basement[idx] == petrology::Basement::Orogen) {
                orogenWeight = 1.0;
            }
            const double thrustLoadM = (orogenWeight > 0.0 && felsicM > PlatformFelsicM && te > 0.0)
                ? orogenWeight * brittleCrustShareAt(planet, idx, felsicM, radScale) * (felsicM - PlatformFelsicM) : 0.0;
            const double hExt = sedM + lavaM + thrustLoadM;
            ws.externalM[idx] = hExt;
            if (submarine) {
                double seaHead = ocean::marineLevelAt(planet.ocean, planet.topography.elevation, idx);
                if (seaHead == ocean::DryWaterLevel) seaHead = planet.ocean.seaLevel;
                ws.rhs[idx] = (load.airyM + thermal) - ws.kNorm[idx] * hExt - slabStressOverRhoM
                    - (physics::SeawaterDensity / petrology::AsthenosphereDensity) * (seaHead - ReferenceDatum);
            } else {
                const double waterLoad = (physics::LiquidEquivalentDensity / petrology::AsthenosphereDensity) * ocean::surfaceWaterDepth(planet.ocean, planet.grid->area, planet.topography.elevation, planet.hydrology.freshwaterCellM3, planet.hydrology.freshwaterLevel, idx);
                ws.rhs[idx] = (load.airyM - hExt) - slabStressOverRhoM + thermal - waterLoad;
            }
            ws.flexed[idx] = (canWarmStart && std::isfinite(planet.topography.elevation[idx]))
                ? (double(planet.topography.elevation[idx]) - ReferenceDatum - hExt)
                : (ws.rhs[idx] / ws.kNorm[idx]);
        }
    };
    if (workers && n >= 2048) workers->parallelFor(n, evalElev, 512);
    else evalElev(0, n);

    solveFlexuralPlate(grid, ws, ws.flexed, ws.rhs, ws.kNorm, ws.rigidityNorm, ws.brokenEdge, anyBroken, workers);
    ws.height.resize(nSize);
    const auto writeHeight = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            ws.height[size_t(i)] = ws.externalM[size_t(i)] + ws.flexed[size_t(i)];
            planet.topography.elevation[size_t(i)] = float(ReferenceDatum + ws.height[size_t(i)]);
        }
    };
    if (workers && n >= 4096) workers->parallelFor(n, writeHeight, 1024);
    else writeHeight(0, n);

    // Gradients use the same rounded vertex elevations as the surface query.
    planet.topography.curvature.resize(nSize);
    planet.topography.macroGrad.resize(nSize);
    const auto evalRelief = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            const double elevation = planet.topography.elevation[i];
            double curvature = 0.0;
            geometry::Vec3 slope{};
            for (int k = 0; k < grid.degree[i]; ++k) {
                const int neighbor = grid.neighbors[i][k];
                curvature += grid.edges[grid.cellEdges[i][k]].weight * (ws.height[neighbor] - ws.height[i]);
                slope = slope + grid.slopeWeights[i][k] * (double(planet.topography.elevation[neighbor]) - elevation);
            }
            planet.topography.curvature[i] = float(curvature / grid.area[i]);
            planet.topography.macroGrad[i] = slope;
        }
    };
    if (workers && n >= 2048) workers->parallelFor(n, evalRelief, 512);
    else evalRelief(0, n);
}

} // namespace derivean::isostasy
