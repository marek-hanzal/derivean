#pragma once

#include "tectonics/type/TectonicsContext.hpp"
#include "tectonics/type/TectonicsState.hpp"

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

struct CrustAlteration;

// Bind water from the solved marine inventory into reachable solid basalt.
// Returns true if any per-cell pore expulsion or crust/sediment water uptake occurred (including net-zero exchanges).
bool stepCrustWater(const CrustWaterStepContext& ctx, double dtYears, core::Workers* workers = nullptr);

enum class CrustWaterDestination { Surface, Vapor, Mantle, MantleMelt, Slab, Magma };

// Commit a withdrawal already made from the columns, in m³ of liquid equivalent.
void releaseBoundWater(std::span<const CrustAlteration> alteredCrust, const WaterLedgerView& ledger,
                       double released, CrustWaterDestination destination);
void releaseBoundWaterToSurface(std::span<const CrustAlteration> alteredCrust, double& boundWater,
                                double& surfaceWater, double released);
// Reconcile the updated contacts after the new slab load has been credited.
void releaseSlabWater(const TectonicsState& tectonics, const WaterLedgerView& ledger,
                      double remaining, double returned, double retained,
                      double reattached = 0.0, double magmatic = 0.0);
double boundCrustWaterVolume(const CrustState& crust);
double slabWaterVolume(const TectonicsState& tectonics);

// Place erupted basalt above the hydrated layer, displacing its water below circulation.
void buryCrustWater(CrustAlteration& crust, double areaM2, double placedBasaltM3, double totalBasaltM3 = -1.0);

// Withdraw both hydrated layers with a subducted fraction of the host column.
SlabWater takeCrustWater(CrustAlteration& crust, double fraction);

enum class CrustSide { Surface, Base };

// Withdraw only the water in the part cut from a specified side of the column.
double cutCrustWater(CrustAlteration& crust, double areaM2, double basaltM3, double removedM3, CrustSide side);

} // namespace derivean::tectonics
