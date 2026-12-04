#include "tectonics/fn/StructuralFabric.hpp"

#include "astronomy/constant/Sky.hpp"
#include "core/fn/Exact.hpp"
#include "grid/type/IcoGrid.hpp"
#include "mantle/constant/Mantle.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "ocean/fn/Marine.hpp"
#include "petrology/constant/Crust.hpp"
#include "rheology/type/LidState.hpp"
#include "tectonics/fn/ColumnLoad.hpp"
#include "tectonics/fn/GeologicalMemory.hpp"
#include "tectonics/fn/LidCooling.hpp"
#include "tectonics/type/CrustState.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::tectonics {
namespace {

constexpr double TectonicRefStrainPerYear = 1.0e-15 * astronomy::JulianYear;
// Photic-zone carbonate production depth (~200 m; Bosscher & Schlager 1992).
constexpr double PhoticCarbonateDepthM = 200.0;
// Characteristic stratigraphic facies turnover timescale (20 Myr).
constexpr double FaciesTurnoverYears = 20.0e6;

FaciesShare normalizeFacies(FaciesShare f) {
    f.marineCarbonate = std::max(0.0f, f.marineCarbonate);
    f.marineClastic = std::max(0.0f, f.marineClastic);
    f.forelandFlyschMolasse = std::max(0.0f, f.forelandFlyschMolasse);
    f.riftLacustrineEvaporite = std::max(0.0f, f.riftLacustrineEvaporite);
    f.volcanicEdifice = std::max(0.0f, f.volcanicEdifice);
    const double sum = double(f.marineCarbonate) + double(f.marineClastic)
        + double(f.forelandFlyschMolasse) + double(f.riftLacustrineEvaporite)
        + double(f.volcanicEdifice);
    if (!(sum > 0.0)) return {0.0f, 1.0f, 0.0f, 0.0f, 0.0f};
    const double inv = 1.0 / sum;
    return {
        float(double(f.marineCarbonate) * inv),
        float(double(f.marineClastic) * inv),
        float(double(f.forelandFlyschMolasse) * inv),
        float(double(f.riftLacustrineEvaporite) * inv),
        float(double(f.volcanicEdifice) * inv),
    };
}

FaciesShare computeTargetFacies(const TectonicsContext& ctx, std::size_t idx,
                                TectonicRegime regime, BoundaryClass edgeBoundary,
                                double volcanicEdificeM) {
    FaciesShare target{};
    const bool hasOcean = ctx.ocean.surfaceWater > 0.0 && ctx.elevation.size() == std::size_t(ctx.grid->cells);
    const double head = hasOcean ? ocean::marineLevelAt(ctx.ocean, ctx.elevation, idx) : ocean::DryWaterLevel;
    const double elev = ctx.elevation.size() == std::size_t(ctx.grid->cells) ? double(ctx.elevation[idx]) : 0.0;
    const bool submerged = head != ocean::DryWaterLevel && head > elev;
    const double waterDepthM = submerged ? (head - elev) : 0.0;
    const double latAbs = std::abs(ctx.grid->centre[idx].z);

    if (submerged) {
        // Warm low-to-mid latitude shallow shelves favor marine carbonate factories;
        // deeper basins and clastic-fed margins accumulate marine clastics.
        const double shallowFactor = std::clamp(1.0 - waterDepthM / PhoticCarbonateDepthM, 0.0, 1.0);
        const double tropicalFactor = std::clamp(1.0 - (latAbs - 0.35) / 0.45, 0.0, 1.0);
        const double carbW = shallowFactor * tropicalFactor;
        target.marineCarbonate = float(0.75 * carbW);
        target.marineClastic = float(1.0 - 0.60 * carbW);
    } else {
        target.marineClastic = 0.10f;
    }

    if (regime == TectonicRegime::CollisionalOrogen
        || edgeBoundary == BoundaryClass::Suture
        || edgeBoundary == BoundaryClass::ActiveTrench) {
        target.forelandFlyschMolasse += submerged ? 0.55f : 0.90f;
    }
    if (regime == TectonicRegime::ActiveRift || edgeBoundary == BoundaryClass::Rift
        || edgeBoundary == BoundaryClass::PullApart) {
        target.riftLacustrineEvaporite += submerged ? 0.35f : 0.85f;
    } else if (!submerged && regime == TectonicRegime::StableInterior) {
        target.riftLacustrineEvaporite += 0.30f;
        target.forelandFlyschMolasse += 0.30f;
    }
    if (regime == TectonicRegime::VolcanicArc || volcanicEdificeM > 200.0) {
        const double volcW = regime == TectonicRegime::VolcanicArc
            ? 0.85 : std::clamp(volcanicEdificeM / 2'000.0, 0.0, 0.75);
        target.volcanicEdifice += float(volcW);
    }
    return normalizeFacies(target);
}

} // namespace

void classifyCellRegimeBasementAndFacies(const TectonicsContext& ctx, std::size_t idx,
                                         double dtYears, double jamThicknessM,
                                         double /*vThreshEdge*/, bool hasActiveClosing,
                                         bool hasActiveOpening, bool hasActiveTransform,
                                         bool hasPassiveOceanNeighbor,
                                         BoundaryClass dominantEdgeBoundary,
                                         CellFabric& cell) {
    const double area = ctx.grid->area[idx];
    const double felsicM = (ctx.crust.felsic.size() == std::size_t(ctx.grid->cells) && area > 0.0)
        ? ctx.crust.felsic[idx] / area : 0.0;
    const double cratonKeel = cratonShareAt(ctx.crust, idx);
    const bool isMatureCraton = cratonKeel > CratonStabilityKeelThreshold;
    const bool isContinental = felsicM >= jamThicknessM || isMatureCraton;
    const double magmaShare = ctx.crust.magmaShare.size() == std::size_t(ctx.grid->cells)
        ? double(ctx.crust.magmaShare[idx]) : 0.0;
    constexpr double MinArcBasaltFluxM = 1.0e-3; // 1 mm basalt equivalent prevents underflow dust from tagging arcs
    const bool hasArcSupply = idx < ctx.tectonics.arcSupply.size()
        && area > 0.0 && ctx.tectonics.arcSupply[idx].basalt >= MinArcBasaltFluxM * area;
    const bool activeArc = (ctx.crust.basement.size() == std::size_t(ctx.grid->cells)
                            && ctx.crust.basement[idx] == petrology::Basement::Arc
                            && ctx.crust.meltTime.size() == std::size_t(ctx.grid->cells)
                            && ctx.crust.meltTime[idx] == float(ctx.ageYears))
                        || hasArcSupply;
    const double div = ctx.lid.divergence.size() == std::size_t(ctx.grid->cells)
        ? double(ctx.lid.divergence[idx]) : 0.0;
    const double shear = ctx.lid.shearRate.size() == std::size_t(ctx.grid->cells)
        ? double(ctx.lid.shearRate[idx]) : 0.0;

    // 1. Active tectonic regime (independent of cratonic root maturity).
    if (magmaShare > mantle::CriticalMeltFraction) {
        cell.regime = TectonicRegime::Oceanic;
    } else if (activeArc) {
        cell.regime = TectonicRegime::VolcanicArc;
    } else if (!isContinental) {
        cell.regime = hasActiveTransform ? TectonicRegime::TransformBelt : TectonicRegime::Oceanic;
    } else if (hasActiveClosing || div < -TectonicRefStrainPerYear) {
        cell.regime = TectonicRegime::CollisionalOrogen;
    } else if (hasActiveOpening || div > TectonicRefStrainPerYear) {
        cell.regime = TectonicRegime::ActiveRift;
    } else if (hasActiveTransform || shear > 1.5 * TectonicRefStrainPerYear) {
        cell.regime = TectonicRegime::TransformBelt;
    } else if (hasPassiveOceanNeighbor || dominantEdgeBoundary == BoundaryClass::PassiveMargin) {
        cell.regime = TectonicRegime::PassiveMargin;
    } else {
        cell.regime = TectonicRegime::StableInterior;
    }

    // 2. Decouple Basement::Craton strictly from raw felsic thickness:
    //    only mature depleted cratonic lithosphere (cratonKeel > 0.25) is Basement::Craton;
    //    young thick non-cratonic felsic crust is classified as mobile continental Basement::Orogen.
    if (ctx.crust.basement.size() == std::size_t(ctx.grid->cells)) {
        if (magmaShare > mantle::CriticalMeltFraction) {
            ctx.crust.basement[idx] = petrology::Basement::Primordial;
        } else if (activeArc) {
            ctx.crust.basement[idx] = petrology::Basement::Arc;
        } else if (cell.regime == TectonicRegime::CollisionalOrogen) {
            ctx.crust.basement[idx] = petrology::Basement::Orogen;
        } else if (isMatureCraton) {
            ctx.crust.basement[idx] = petrology::Basement::Craton;
        } else if (felsicM >= jamThicknessM) {
            ctx.crust.basement[idx] = petrology::Basement::Orogen;
        } else {
            ctx.crust.basement[idx] = petrology::Basement::Oceanic;
        }
    }

    // 3. Coarse depositional facies share: derive directly from persistent stratigraphic units
    //    when deposited units exist (zero 20 Myr exponential amnesia); fall back to instantaneous
    //    depositional environment only on bare unstratified crust.
    if (cell.strataCount > 0) {
        syncFaciesFromStrata(cell);
    } else {
        const FaciesShare target = computeTargetFacies(ctx, idx, cell.regime, dominantEdgeBoundary,
                                                       double(cell.volcanicEdificeM));
        const double curSum = double(cell.facies.marineCarbonate) + double(cell.facies.marineClastic)
            + double(cell.facies.forelandFlyschMolasse) + double(cell.facies.riftLacustrineEvaporite)
            + double(cell.facies.volcanicEdifice);
        if (!(curSum > 0.0)) {
            cell.facies = target;
        } else {
            const double alpha = dtYears > 0.0 ? -core::exact::expm1(-dtYears / FaciesTurnoverYears) : 0.0;
            const auto blend = [&](float a, float b) { return float(double(a) + alpha * (double(b) - double(a))); };
            cell.facies = normalizeFacies({
                blend(cell.facies.marineCarbonate, target.marineCarbonate),
                blend(cell.facies.marineClastic, target.marineClastic),
                blend(cell.facies.forelandFlyschMolasse, target.forelandFlyschMolasse),
                blend(cell.facies.riftLacustrineEvaporite, target.riftLacustrineEvaporite),
                blend(cell.facies.volcanicEdifice, target.volcanicEdifice),
            });
        }
    }
}

} // namespace derivean::tectonics
