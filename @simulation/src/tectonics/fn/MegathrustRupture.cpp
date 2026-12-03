#include "tectonics/fn/Subduction.hpp"

#include "core/fn/Exact.hpp"
#include "core/service/Workers.hpp"
#include "petrology/constant/Crust.hpp"
#include "planet/type/Planet.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/fn/SlabGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::tectonics {
namespace {

struct MegathrustPeak {
    double moment{};
    double massKg{};
    int32_t cell{-1};
};

} // namespace

std::optional<MegathrustRupture> detectStepMegathrustRupture(const planet::Planet& planet,
                                                             std::span<const double> edgeSlipM,
                                                             core::Workers* workers) {
    if (!planet.state.magmaOceanClosed || !planet.grid || edgeSlipM.size() != planet.grid->edges.size())
        return std::nullopt;
    const grid::IcoGrid& grid = *planet.grid;
    const int edgeCount = int(edgeSlipM.size());
    // Crustal/megathrust shear rigidity (40 GPa; Hanks & Kanamori 1979; Heuret et al. 2011),
    // characteristic great-megathrust rupture length (200 km; Heuret et al. 2011; Wells & Coppersmith
    // 1994 Table 2B), interseismic recurrence interval (100 yr; Ruff & Kanamori 1980; Heuret et al.
    // 2011), and radiated seismic energy ratio E_s / M_0 = 5e-5 (Kanamori 1977).
    constexpr double RigidityPa = 4.0e10;
    constexpr double RefRuptureLengthM = 200'000.0;
    constexpr double InterseismicRecurrenceYears = 100.0;
    constexpr double RadiatedEnergyToMomentRatio = 5.0e-5;
    static const double MaxWellsCoppersmithSlipM = core::exact::exp10(
        -1.38 + 1.02 * core::exact::log10(RefRuptureLengthM * 1.0e-3));
    const bool hasVel = planet.lid.velocity.size() == std::size_t(grid.cells);
    constexpr int EdgeBlock = 4096;
    const int blocks = (edgeCount + EdgeBlock - 1) / EdgeBlock;
    std::vector<MegathrustPeak> blockBest(static_cast<std::size_t>(blocks));
    const auto scan = [&](int bBegin, int bEnd) {
        for (int b = bBegin; b < bEnd; ++b) {
            MegathrustPeak best{};
            const int first = b * EdgeBlock;
            const int last = std::min(first + EdgeBlock, edgeCount);
            for (int e = first; e < last; ++e) {
                if (!(edgeSlipM[std::size_t(e)] > 0.0)) continue;
                const auto& edge = grid.edges[std::size_t(e)];
                const int32_t cell = edge.left;
                const double lidM = lithosphereDepthAt(planet, std::size_t(cell));
                const double lockWidth = 0.5 * std::min(std::max(0.0, lidM), petrology::ArcDecouplingDepthM) / petrology::SlabDescent;
                if (!(lockWidth > 0.0)) continue;
                const double closingMYr = hasVel
                    ? std::abs(dot(planet.lid.velocity[std::size_t(edge.left)] - planet.lid.velocity[std::size_t(edge.right)], edge.normal))
                    : 0.0;
                const double slipM = std::min(MaxWellsCoppersmithSlipM, closingMYr * InterseismicRecurrenceYears);
                const double moment = RigidityPa * RefRuptureLengthM * lockWidth * slipM;
                if (moment > best.moment) {
                    best.moment = moment;
                    best.cell = cell;
                    best.massKg = RefRuptureLengthM * lockWidth * slipM * petrology::BasaltDensity;
                }
            }
            blockBest[std::size_t(b)] = best;
        }
    };
    if (workers && edgeCount >= 12288 && blocks > 1) workers->parallelFor(blocks, scan);
    else scan(0, blocks);
    double bestMoment = 0.0, bestMass = 0.0;
    int32_t bestCell = -1;
    for (const auto& peak : blockBest) {
        if (peak.moment > bestMoment) { bestMoment = peak.moment; bestCell = peak.cell; bestMass = peak.massKg; }
    }
    if (bestCell < 0 || !(bestMoment > 0.0)) return std::nullopt;
    const double mw = (2.0 / 3.0) * core::exact::log10(bestMoment) - 6.07;
    if (mw < 8.3) return std::nullopt;
    return MegathrustRupture{
        .ageYears = planet.time,
        .unitDir = grid.centre[std::size_t(bestCell)],
        .energyJoules = RadiatedEnergyToMomentRatio * bestMoment,
        .rupturedMassKg = bestMass,
        .momentMagnitude = mw,
    };
}

void recordMegathrustRupture(planet::Planet& planet, const MegathrustRupture& rupture) {
    double lastQuakeAge = -1e30;
    for (auto it = planet.events.events.rbegin(); it != planet.events.events.rend(); ++it) {
        if (it->kind == planet::PlanetaryEventKind::MegathrustQuake) {
            lastQuakeAge = it->ageYears;
            break;
        }
    }
    // Record at most one great megathrust event per upper-mantle slab residence cycle
    // (DeepSlabResidenceYears = 24 Myr; Syracuse et al. 2010; Stein & Stein 1996).
    if (rupture.ageYears - lastQuakeAge >= DeepSlabResidenceYears) {
        planet.events.record(planet::PlanetaryEventKind::MegathrustQuake, rupture.ageYears,
                             rupture.unitDir, rupture.energyJoules, rupture.rupturedMassKg,
                             rupture.momentMagnitude);
    }
}

void recordStepMegathrustQuake(planet::Planet& planet, std::span<const double> edgeSlipM,
                               core::Workers* workers, std::vector<MegathrustRupture>* outRuptures) {
    const auto rupture = detectStepMegathrustRupture(planet, edgeSlipM, workers);
    if (!rupture) return;
    if (outRuptures) outRuptures->push_back(*rupture);
    else recordMegathrustRupture(planet, *rupture);
}

} // namespace derivean::tectonics
