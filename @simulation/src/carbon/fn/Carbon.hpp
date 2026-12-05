#pragma once

#include "carbon/type/CarbonContext.hpp"
#include "tectonics/type/SurfaceExchange.hpp"
#include "tectonics/type/TectonicsContext.hpp"

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::carbon {

struct MagmaCarbonPartition {
    double mobileKgM2{};      // carbon as CO₂ equivalent in gas and exchanging melt
    double solubilityPerPa{}; // kg/m² CO₂ equivalent in melt and newly formed crystals per Pa
    double liquidShare{};     // fraction of solubilized carbon still connected after crystallization
};

void seedCarbon(CarbonContext& ctx);
MagmaCarbonPartition magmaCarbonAt(const CarbonView& view, double meltKgM2);
void commitMagmaCarbon(CarbonContext& ctx, double gasKgM2, double dissolvedKgM2);
double atmosphericCarbonMol(const CarbonView& view);
double carbonBudgetError(const CarbonView& view);
double calciumBudgetError(const CarbonView& view);

void emitMantleCarbon(CarbonContext& ctx, double emittedMol);
// Debits subducted reactive seafloor basalt Ca strictly by each cell's own local subducted
// basalt fraction in [0, 1] when `localSubductedFraction` is supplied (independent of remote
// cells' stocks and global carbonate sinking fraction), returning the exact new sum.
double debitSubductedReactiveCa(std::vector<double>& cellStocks, double sinkFrac,
                                std::span<const double> localSubductedFraction = {});
void stepSlabCarbon(CarbonContext& ctx, double sinkingFraction, double drainedFraction,
                    double arcDissolvedMol = 0.0, bool useFallbackReturn = true);
void applySubductionCarbon(const tectonics::SlabCarbonLedger& ledger, const tectonics::SubductionCarbonStep& step);
void applySubductionCarbon(const tectonics::SlabCarbonLedger& ledger, const tectonics::SubductionCarbonStep& step,
                           std::span<const double> localSubductedFraction);
void stepCarbon(CarbonContext& ctx, double dtYears, core::Workers* workers,
                std::span<const tectonics::SurfaceExchange> stepExchange = {},
                double outgassedMol = 0.0,
                std::span<const float> iceThicknessM = {},
                bool snowballDeglaciation = false,
                double* precipitatedCarbonateMolOut = nullptr);

} // namespace derivean::carbon
