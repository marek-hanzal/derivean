#include "tectonics/fn/Tectonics.hpp"
#include "petrology/constant/Silicate.hpp"
#include "tectonics/fn/TectonicsInternal.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "petrology/constant/Crust.hpp"
#include "physics/constant/Earth.hpp"
#include "planet/type/Planet.hpp"
#include "profile/fn/StepProfile.hpp"
#include "rheology/fn/Rheology.hpp"
#include "tectonics/fn/Crust.hpp"
#include "tectonics/fn/CrustTransport.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabGeometry.hpp"
#include "tectonics/fn/Subduction.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace derivean::tectonics {

void stepTectonics(planet::Planet& planet, double dtYears, LidHeat lidHeat, core::Workers* workers,
                   TectonicsScratch* externalScratch, std::vector<MegathrustRupture>* outRuptures) {
    profile::StepProfile* prof = profile::activeProfile();
    TectonicsScratch localScratch;
    TectonicsScratch& sc = externalScratch ? *externalScratch : localScratch;
    if (!sc.rheology) sc.rheology = rheology::makeRheologyWorkspace();
    if (!sc.subduction) sc.subduction = makeSubductionScratch();

    {
        profile::ScopedTimer timer(prof ? &prof->rheologyUs : nullptr);
        rheology::solveRheology(planet, dtYears, lidHeat, workers, sc.flow, sc.rheology.get(), &computeSlabForcing);
    }
    planet.tectonics.nucleated = planet.state.lithosphereM > 0.0;
    if (dtYears <= 0.0) return;
    remeltOpenCrust(planet);
    if (!planet.tectonics.nucleated) {
        planet.tectonics.slabPullMass.clear();
        planet.tectonics.slabThermalDeficitJ.clear();
        if (!planet.tectonics.underthrust.empty()) {
            profile::ScopedTimer timer(prof ? &prof->subductionUs : nullptr);
            subductCrustInto(planet, dtYears, planet.tectonics.arcSupply, workers, {}, sc.flow.openedCells,
                             {}, {}, nullptr, sc.subduction.get(), {}, true, {}, true, false, outRuptures);
        }
        return;
    }

    // Couple subduction withdrawal and finite-volume crust transport in substeps
    // keeping per-substep outflow CFL <= 0.5 so trench donor cells replenish smoothly.
    const grid::IcoGrid& grid = *planet.grid;
    double maxOutflowFrac = 0.0;
    for (int i = 0; i < grid.cells; ++i) {
        double out = 0.0;
        const uint8_t deg = grid.degree[std::size_t(i)];
        for (uint8_t k = 0; k < deg; ++k) {
            const int e = grid.cellEdges[std::size_t(i)][k];
            const double outward = grid.edges[std::size_t(e)].left == i ? sc.flow.flux[std::size_t(e)] : -sc.flow.flux[std::size_t(e)];
            if (outward > 0.0) out += outward;
        }
        maxOutflowFrac = std::max(maxOutflowFrac, out * dtYears / grid.area[std::size_t(i)]);
    }
    const int substeps = std::isfinite(maxOutflowFrac)
        ? std::clamp(int(std::ceil(maxOutflowFrac / 0.5)), 1, 16) : 16;
    const double subDt = dtYears / double(substeps);
    sc.flux.resize(sc.flow.flux.size());
    sc.stepEdgeSlip.assign(grid.edges.size(), 0.0);

    const int edgeCount = int(grid.edges.size());
    sc.edgeClosing.resize(std::size_t(edgeCount));
    const auto computeClosing = [&](int begin, int end) {
        for (int e = begin; e < end; ++e) {
            const auto& edge = grid.edges[std::size_t(e)];
            sc.edgeClosing[std::size_t(e)] = dot(planet.lid.velocity[std::size_t(edge.left)] - planet.lid.velocity[std::size_t(edge.right)], edge.normal);
        }
    };
    if (workers && edgeCount >= 8192) workers->parallelFor(edgeCount, computeClosing, 4096);
    else computeClosing(0, edgeCount);

    const double tp = planet.state.mantlePotentialKelvin;
    const double ts = planet.climate.surfaceKelvin;
    const double lidBottomK = std::min(petrology::PrimordialSolidusK, tp);
    const double deltaTLid = std::max(0.0, tp - 0.5 * (ts + lidBottomK));
    constexpr double StandardOceanBasaltM = 7000.0;
    const double thermalScale = petrology::MantleDensity * petrology::SilicateHeatCapacity * deltaTLid;
    const double subDrained = -core::exact::expm1(-subDt / DeepSlabResidenceYears);
    const std::size_t nCells = std::size_t(grid.cells);
    if (planet.tectonics.slabBasalt.size() == nCells && planet.tectonics.slabThermalDeficitJ.size() != nCells) {
        planet.tectonics.slabThermalDeficitJ.assign(nCells, {});
        for (int i = 0; i < grid.cells; ++i) {
            const uint8_t deg = grid.degree[std::size_t(i)];
            const auto& slabs = planet.tectonics.slabBasalt[std::size_t(i)];
            bool any = false;
            for (uint8_t k = 0; k < deg; ++k) any |= slabs[k] > 0.0;
            if (!any) continue;
            const double lidM = lithosphereDepthAt(planet, std::size_t(i));
            if (!(lidM > 0.0) || !(thermalScale > 0.0)) continue;
            const double area = grid.area[std::size_t(i)];
            const double rawBasaltM = (!planet.crust.basalt.empty() && area > 0.0) ? planet.crust.basalt[std::size_t(i)] / area : 0.0;
            const double hb = std::max(StandardOceanBasaltM, rawBasaltM);
            const double perM3 = thermalScale * (lidM / hb);
            for (uint8_t k = 0; k < deg; ++k) {
                if (slabs[k] > 0.0) planet.tectonics.slabThermalDeficitJ[std::size_t(i)][k] = perM3 * slabs[k];
            }
        }
    }
    struct SlabThermalScratch {
        std::vector<std::array<double, 6>> prevBasalt;
        std::vector<std::array<double, 6>> pathPerM3;
        std::vector<double> cellPerM3;
    };
    static thread_local SlabThermalScratch tlsSlab;
    const bool trackSlabThermal = planet.tectonics.slabBasalt.size() == nCells
        && planet.tectonics.slabThermalDeficitJ.size() == nCells;
    if (trackSlabThermal) {
        tlsSlab.prevBasalt.resize(nCells);
        tlsSlab.pathPerM3.resize(nCells);
        tlsSlab.cellPerM3.resize(nCells);
    }

    for (int s = 0; s < substeps; ++s) {
        std::copy(sc.flow.flux.begin(), sc.flow.flux.end(), sc.flux.begin());
        if (trackSlabThermal) {
            std::copy(planet.tectonics.slabBasalt.begin(), planet.tectonics.slabBasalt.end(), tlsSlab.prevBasalt.begin());
            for (std::size_t i = 0; i < nCells; ++i) {
                tlsSlab.pathPerM3[i] = {};
                const double lidM = lithosphereDepthAt(planet, i);
                const double area = grid.area[i];
                const double rawBasaltM = (!planet.crust.basalt.empty() && area > 0.0) ? planet.crust.basalt[i] / area : 0.0;
                const double hb = std::max(StandardOceanBasaltM, rawBasaltM);
                tlsSlab.cellPerM3[i] = (lidM > 0.0 && thermalScale > 0.0) ? thermalScale * (lidM / hb) : 0.0;
            }
            for (const auto& contact : planet.tectonics.underthrust) {
                if (contact.path.pending.empty() || contact.donor < 0 || contact.donor >= grid.cells) continue;
                const auto& front = contact.path.pending.front().intake;
                if (!(front.thermalThicknessM > 0.0) || !(thermalScale > 0.0)) continue;
                const double pathBasaltM = (front.basaltBasePressurePa > front.basaltTopPressurePa)
                    ? (front.basaltBasePressurePa - front.basaltTopPressurePa) / (petrology::BasaltDensity * physics::Gravity) : 0.0;
                const double hb = std::max(StandardOceanBasaltM, pathBasaltM);
                const double perM3 = thermalScale * (front.thermalThicknessM / hb);
                const uint8_t deg = grid.degree[std::size_t(contact.donor)];
                for (uint8_t k = 0; k < deg; ++k) {
                    if (grid.cellEdges[std::size_t(contact.donor)][k] == contact.edge) {
                        tlsSlab.pathPerM3[std::size_t(contact.donor)][k] = perM3;
                        break;
                    }
                }
            }
        }
        {
            profile::ScopedTimer timer(prof ? &prof->subductionUs : nullptr);
            subductCrustInto(planet, subDt, sc.totalArc, workers, sc.flow.compression, sc.flow.openedCells,
                             sc.flux, sc.flow.localizedClosing, &sc.stepEdgeSlip, sc.subduction.get(),
                             s == 0 ? std::span<const ColumnLoad>(sc.flow.columnLoads) : std::span<const ColumnLoad>{},
                             s + 1 == substeps, sc.edgeClosing, s == 0, s > 0, outRuptures);
        }
        if (trackSlabThermal) {
            const double keep = 1.0 - subDrained;
            for (std::size_t i = 0; i < nCells; ++i) {
                const uint8_t deg = grid.degree[i];
                const auto& oldSlabs = tlsSlab.prevBasalt[i];
                const auto& newSlabs = planet.tectonics.slabBasalt[i];
                auto& deficits = planet.tectonics.slabThermalDeficitJ[i];
                const auto& pathRate = tlsSlab.pathPerM3[i];
                const double cellRate = tlsSlab.cellPerM3[i];
                for (uint8_t k = 0; k < deg; ++k) {
                    const double newVol = newSlabs[k];
                    if (!(newVol > 0.0)) { deficits[k] = 0.0; continue; }
                    const double deliveredVol = std::max(0.0, newVol - oldSlabs[k] * keep);
                    const double perM3 = pathRate[k] > 0.0 ? pathRate[k] : cellRate;
                    deficits[k] = deficits[k] * keep + deliveredVol * perM3;
                }
            }
        }
        {
            profile::ScopedTimer timer(prof ? &prof->crustTransportUs : nullptr);
            moveCrust(planet, sc.flux, subDt, workers, false);
        }
    }

    // Restore true kinematic surface divergence from the undeducted plate flux.
    if (planet.lid.divergence.size() == std::size_t(grid.cells) && sc.flow.flux.size() == grid.edges.size()) {
        const auto restoreDiv = [&](int begin, int end) {
            for (int i = begin; i < end; ++i) {
                double net = 0.0;
                const uint8_t deg = grid.degree[std::size_t(i)];
                const auto& cEdges = grid.cellEdges[std::size_t(i)];
                for (uint8_t k = 0; k < deg; ++k) {
                    const int e = cEdges[k];
                    net += grid.edges[std::size_t(e)].left == i ? sc.flow.flux[std::size_t(e)] : -sc.flow.flux[std::size_t(e)];
                }
                planet.lid.divergence[std::size_t(i)] = float(net / grid.area[std::size_t(i)]);
            }
        };
        if (workers && grid.cells >= 4096) workers->parallelFor(grid.cells, restoreDiv, 512);
        else restoreDiv(0, grid.cells);
    }
    recordStepMegathrustQuake(planet, sc.stepEdgeSlip, workers, outRuptures);
    updateFaultPlasticSlip(planet, dtYears, sc.flow, sc.edgeClosing, workers);
    planet.tectonics.arcSupply.swap(sc.totalArc);
    {
        profile::ScopedTimer timer(prof ? &prof->crustExchangeUs : nullptr);
        exchangeCrust(planet, dtYears, workers);
    }
}

} // namespace derivean::tectonics
