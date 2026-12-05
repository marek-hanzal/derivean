#pragma once

#include "grid/type/GridTags.hpp"
#include "tectonics/type/SurfaceExchange.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::hydrology {

// Sediment composition x grain-size classes preserving the ~84x settling-velocity
// separation (coarse sand-gravel vs fine silt-clay) across rivers, deltas, beaches, and dunes.
enum class SedimentGrainClass : uint8_t {
    FelsicCoarse = 0, // quartz/feldspar sand & gravel
    FelsicFine = 1,   // felsic silt & clay
    BasaltCoarse = 2, // mafic sand & gravel
    BasaltFine = 3,   // mafic silt & clay
};

struct SedimentClassBudget {
    std::array<double, 4> volumeM3{}; // indexed by SedimentGrainClass

    [[nodiscard]] double totalFelsicM3() const noexcept { return volumeM3[0] + volumeM3[1]; }
    [[nodiscard]] double totalBasaltM3() const noexcept { return volumeM3[2] + volumeM3[3]; }
    [[nodiscard]] double totalM3() const noexcept { return volumeM3[0] + volumeM3[1] + volumeM3[2] + volumeM3[3]; }
    bool operator==(const SedimentClassBudget&) const = default;
};

// Remaining annual runoff funding and TectonicGrid-owned channel budget after the standing-water solve.
struct RiverFunding {
    std::vector<double> marineAllowanceM3;
    double availableM3{};
    double reservedBudgetM3{}; // TectonicGrid-only channel water budget (independent of CatchmentGrid resolution)
};

// Authoritative TectonicTag hydrology & erosion budgets owned upstream before CatchmentGrid runs.
struct HydrologyBudgetState {
    double freshwaterVolume{};                // m³ of surface water inventory reserved in standing freshwater
    std::vector<double> freshwaterCellM3;     // m³ of standing freshwater carried between geological steps
    std::vector<double> freshwaterLevel;      // m above PlanetRadius, derived standing freshwater head
    std::vector<float> riverDischarge;        // m³/yr persisted Priority-Flood river discharge (DREV-014)
    std::vector<float> riverLevel;            // m above PlanetRadius, channel stage only
    std::vector<tectonics::SurfaceExchange> landformExchange; // accepted fluvial exchange since the last refinement step

    // Pre-allocated one-way budgets for downstream CatchmentGrid (MR-1): CatchmentGrid may allocate
    // these budgets into fine reaches/deltas but must never withdraw extra ocean water upstream.
    double riverWaterBudgetM3{};                       // m³ authoritative total channel water budget
    std::vector<double> riverWaterAllowanceM3;         // m³ per-TectonicGrid-cell water allowance
    std::vector<double> mouthDischargeM3Yr;            // m³/yr per-TectonicGrid-cell marine mouth discharge
    std::vector<SedimentClassBudget> sedimentBudgetM3; // m³ per-TectonicGrid-cell deposited sediment by (composition x grain size)
    std::vector<int32_t> downstreamCell;               // authoritative Priority-Flood downstream neighbor (-1 for terminal/marine/endorheic sinks)
    std::vector<SedimentClassBudget> transportedSedimentM3; // m³ per-cell transported sediment flux along i -> downstreamCell[i] (or marine mouth load)

    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const double> freshwaterSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const double>{freshwaterCellM3};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const double> riverAllowanceSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const double>{riverWaterAllowanceM3};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const SedimentClassBudget> sedimentBudgetSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const SedimentClassBudget>{sedimentBudgetM3};
    }
    [[nodiscard]] grid::GridSpan<grid::TectonicTag, const SedimentClassBudget> transportedSedimentSpan() const noexcept {
        return grid::GridSpan<grid::TectonicTag, const SedimentClassBudget>{transportedSedimentM3};
    }
    bool operator==(const HydrologyBudgetState& o) const noexcept {
        // Compare downstreamCell & transportedSedimentM3 bit-for-bit whenever both sides are populated;
        // tolerate one empty side until post-merge checkpoint serialization wires these fields in planet/.
        return freshwaterVolume == o.freshwaterVolume
            && freshwaterCellM3 == o.freshwaterCellM3
            && freshwaterLevel == o.freshwaterLevel
            && riverDischarge == o.riverDischarge
            && riverLevel == o.riverLevel
            && landformExchange == o.landformExchange
            && riverWaterBudgetM3 == o.riverWaterBudgetM3
            && riverWaterAllowanceM3 == o.riverWaterAllowanceM3
            && mouthDischargeM3Yr == o.mouthDischargeM3Yr
            && sedimentBudgetM3 == o.sedimentBudgetM3
            && (downstreamCell.empty() || o.downstreamCell.empty() || downstreamCell == o.downstreamCell)
            && (transportedSedimentM3.empty() || o.transportedSedimentM3.empty()
                || transportedSedimentM3 == o.transportedSedimentM3);
    }
};

// Continental standing freshwater, Priority-Flood fluvial discharge, and landform erosion exchange.
struct HydrologyState : HydrologyBudgetState {
    bool operator==(const HydrologyState&) const = default;
};

} // namespace derivean::hydrology
