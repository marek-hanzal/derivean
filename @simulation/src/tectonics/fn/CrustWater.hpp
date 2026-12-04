#pragma once

#include "tectonics/type/TectonicsState.hpp"

#include <span>

namespace derivean::tectonics {
struct CrustAlteration;
} // namespace derivean::tectonics

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::tectonics {

// Bind water from the solved marine inventory into reachable solid basalt.
void stepCrustWater(planet::Planet& planet, double dtYears, core::Workers* workers = nullptr);

enum class CrustWaterDestination { Surface, Vapor, Mantle, MantleMelt, Slab, Magma };

// Commit a withdrawal already made from the columns, in m³ of liquid equivalent.
void releaseBoundWater(planet::Planet& planet, double released, CrustWaterDestination destination);
void releaseBoundWaterToSurface(std::span<const CrustAlteration> alteredCrust, double& boundWater,
                                double& surfaceWater, double released);
// Reconcile the updated contacts after the new slab load has been credited.
void releaseSlabWater(planet::Planet& planet, double remaining, double returned, double retained,
                      double reattached = 0.0, double magmatic = 0.0);
double boundCrustWaterVolume(const planet::Planet& planet);
double slabWaterVolume(const planet::Planet& planet);

// Place erupted basalt above the hydrated layer, displacing its water below circulation.
void buryCrustWater(CrustAlteration& crust, double areaM2, double placedBasaltM3, double totalBasaltM3 = -1.0);

// Withdraw both hydrated layers with a subducted fraction of the host column.
SlabWater takeCrustWater(CrustAlteration& crust, double fraction);

enum class CrustSide { Surface, Base };

// Withdraw only the water in the part cut from a specified side of the column.
double cutCrustWater(CrustAlteration& crust, double areaM2, double basaltM3, double removedM3, CrustSide side);

} // namespace derivean::tectonics
